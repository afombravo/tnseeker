import os
import sys
import zlib
import itertools
import collections
import multiprocessing
from gzip import BadGzipFile
import numpy as np
from isal import igzip, isal_zlib
from fast2q.fast2q import border_finder,seq2bin,sequence_tinder
from tnseeker.extras.helper_functions import colourful_errors,file_finder,variables_parser

""" Trims the sequencing reads at the transposon sequence and, optionally,
    extracts the barcode linked to each insertion. All .gz files in the
    read folder (-r) are processed together, in parallel blocks of reads,
    into processed_reads_1.fastq (and processed_reads_2.fastq with the mates
    of paired-end reads). The trimming itself is trim_reads, which other
    packages call too."""

BLOCK_BYTES = 16 * 1024 * 1024  # decompressed data handed to a worker at a time
# trimmed reads are written under this suffix and renamed when complete, so that a
# run stopped half way never leaves a file that a later run would take as finished
PARTIAL = ".part"
# what reading a damaged or truncated .gz file raises (isal errors are not zlib errors)
DAMAGED_GZ_ERRORS = (EOFError, BadGzipFile, zlib.error, isal_zlib.error)


def processed_path(directory, number):
    ''' processed_reads_1.fastq (or _2, the mates of paired-end reads) in the output folder. '''
    return os.path.join(directory, f"processed_reads_{number}.fastq")


def open_gz(path):
    return igzip.open(path, "rb")


def _open_reads(path):
    ''' A read file, .gz or plain (recognised from its first bytes, whatever its name). '''
    with open(path, "rb") as current:
        compressed = current.read(2) == b"\x1f\x8b"
    return open_gz(path) if compressed else open(path, "rb")


def phred_below(threshold):
    ''' Quality characters (Phred+33) of scores below `threshold`. '''
    return set(chr(33 + score) for score in range(max(0, threshold)))


def trimming_settings(transposon, transposon_mismatches, min_phred, trim_to, barcode_up, barcode_down,
                      barcode_up_mismatches, barcode_down_mismatches, barcode_up_phred, barcode_down_phred):
    ''' Everything the workers need, sent to each of them once (the arguments
    are those of trim_reads; no barcode without barcode_up and barcode_down). '''
    settings = {"transposon": seq2bin(transposon),
                "mismatches": transposon_mismatches,
                "keep_length": trim_to,
                "min_quality": 33 + min_phred,
                "barcode": None}
    if barcode_up is not None and barcode_down is not None:
        settings["barcode"] = {'upstream': barcode_up,
                               'downstream': barcode_down,
                               'upstream_bin': [seq2bin(barcode_up)],
                               'downstream_bin': [seq2bin(barcode_down)],
                               'miss_search_up': barcode_up_mismatches,
                               'miss_search_down': barcode_down_mismatches,
                               'quality_set_up': phred_below(barcode_up_phred),
                               'quality_set_down': phred_below(barcode_down_phred)}
    return settings


_settings = None


def _initialise_worker(settings):
    global _settings
    _settings = settings


def trim_block(block, suffix=b""):
    ''' Trims a block of fastq records. A read is kept when the transposon
    sequence is found; what follows it (up to --trim-to bp) is kept, provided
    that none of its bases has a quality below --min-phred. The read name is cut at its
    first space, `suffix` is appended to it and, when the barcode flanks are found with
    at least one base between them, ":BC:<barcode>" after that. Returns (fastq text, reads
    kept, reads in block). Reads stay bytes throughout; characters other than
    A, C, G, T and N count as mismatches (seq2bin strict=False). '''

    transposon, mismatches = _settings["transposon"], _settings["mismatches"]
    keep_length, min_quality, barcode = _settings["keep_length"], _settings["min_quality"], _settings["barcode"]
    lines = block.splitlines()
    out, kept = [], 0
    for i in range(0, len(lines) - 3, 4):
        read = lines[i + 1].upper()
        read_bin = seq2bin(read, strict=False)

        found = border_finder(transposon, read_bin, mismatches)
        if found is None:
            continue
        start = found + transposon.size
        end = len(read) if keep_length is None else start + keep_length
        quality = lines[i + 3]
        kept_quality = quality[start:end]
        if kept_quality and min(kept_quality) < min_quality:
            continue

        name = lines[i].split(b" ", 1)[0] + suffix
        if barcode is not None:
            barcode_start, barcode_end = sequence_tinder(read_bin, quality, barcode)
            # flanks found next to each other enclose no barcode: the read counts as without barcode
            if (barcode_start is not None) and (barcode_end is not None) and barcode_end > barcode_start:
                name += b":BC:" + read[barcode_start:barcode_end]

        out.append(b"%s\n%s\n%s\n%s\n" % (name, read[start:end], lines[i + 2], kept_quality))
        kept += 1
    return b"".join(out), kept, len(lines) // 4


def read_blocks(handle):
    ''' Blocks of whole fastq records (4 lines each) of about BLOCK_BYTES, cut
    from the decompressed data at a record boundary without splitting it into
    lines in Python (the main process only decompresses and cuts). '''
    rest = b""
    while True:
        data = handle.read(BLOCK_BYTES)
        if not data:
            if rest:
                yield rest
            return
        data = rest + data
        newlines = np.flatnonzero(np.frombuffer(data, dtype=np.uint8) == ord("\n"))
        complete = len(newlines) - len(newlines) % 4  # lines belonging to whole records
        if complete == 0:
            rest = data
            continue
        cut = newlines[complete - 1] + 1
        yield data[:cut]
        rest = data[cut:]


def extractor(files, output, settings, suffixes, threads):
    ''' Trims the read files, in this order, into `output` (written as .part
    until the reads are complete, see trim_reads). The main process only
    decompresses and writes; the workers trim blocks of reads, a few blocks
    ahead of the writing so that both overlap. Returns (reads, reads kept,
    reads kept per file). A read file that cannot be read (damaged or
    truncated) raises ValueError, without leaving the trimmed reads. '''

    total, kept, kept_per_file, failed = 0, 0, [], None
    with multiprocessing.Pool(processes=threads, initializer=_initialise_worker,
                              initargs=(settings,)) as pool, \
         open(output + PARTIAL, "wb") as trimmed:

        def write(result):
            nonlocal total, kept
            text, block_kept, block_total = result.get()
            trimmed.write(text)
            kept += block_kept
            total += block_total

        for file_counter, (file, suffix) in enumerate(zip(files, suffixes), start=1):
            colourful_errors("INFO",
                f"Processing {file_counter} out of {len(files)} fastq files.")
            pending, kept_before = collections.deque(), kept
            try:
                with _open_reads(file) as current:
                    for block in read_blocks(current):
                        pending.append(pool.apply_async(trim_block, (block, suffix.encode())))
                        if len(pending) >= threads + 2:  # bounds memory
                            write(pending.popleft())
            except DAMAGED_GZ_ERRORS as error:
                failed = (file, error)
                break
            while pending:
                write(pending.popleft())
            kept_per_file.append(kept - kept_before)

    if failed:
        os.remove(output + PARTIAL)
        raise ValueError(f"Could not read {failed[0]} ({type(failed[1]).__name__}: {failed[1]}): the file may be "
                         f"damaged or truncated") from failed[1]
    return total, kept, kept_per_file


def read_title(header, suffix=""):
    ''' Identifier shared by both reads of a pair, from the read name (up to its
    first space, without the ":BC:<barcode>" and the `suffix` added when trimming): lane, tile, x
    and y of an Illumina name (instrument:run:flowcell:lane:tile:x:y), kept
    apart by ":" so that two reads can never share it (joined without a
    separator, tile 1120 x 21998 y 998 and x 2199 y 8998 both read
    112021998998); other names whole, without a "/1" or "/2" mate suffix. '''
    name = header.split(" ")[0].split(":BC:")[0].removesuffix(suffix)
    fields = name.split(":")
    if len(fields) >= 7:
        return ":".join(fields[3:7])
    return name[:-2] if name.endswith(("/1", "/2")) else name


def paired_ended_rearrange(output, kept_by_suffix, reads_2, output_2):
    ''' Writes `output_2` (as .part, see trim_reads) with the mates, from the
    files `reads_2`, of the reads kept in `output`. kept_by_suffix: (name
    suffix, reads kept) of each read file, in the order of their reads in
    `output`. '''

    names, duplicated = set(), set()
    with open(output + PARTIAL) as current:
        headers = itertools.islice(current, 0, None, 4)
        for suffix, kept in kept_by_suffix:
            for line in itertools.islice(headers, kept):
                title = read_title(line.rstrip("\n"), suffix)
                if title in names:
                    duplicated.add(title)
                names.add(title)

    with open(output_2 + PARTIAL, "w") as mates:
        for file in reads_2:
            with _open_reads(file) as current:
                for record in zip(*[current] * 4):
                    header = record[0].decode().rstrip("\r\n")
                    title = read_title(header)
                    if header.startswith("@") and title in names:
                        if title in duplicated:
                            duplicated.remove(title)
                        else:
                            names.remove(title)
                        mates.write("\n".join([header] + [line.decode().rstrip("\r\n") for line in record[1:]]) + "\n")


# Other packages trim their reads with trim_reads: keep its arguments and the read-name format
# (<name><suffix>:BC:<barcode>, see the docstring) stable; changing them breaks those packages, possibly without an error
def trim_reads(reads, output, transposon, *, transposon_mismatches=0, min_phred=1, trim_to=None,
               barcode_up=None, barcode_down=None, barcode_up_mismatches=0, barcode_down_mismatches=0,
               barcode_up_phred=1, barcode_down_phred=1,
               reads_2=None, output_2=None, name_suffixes=None, threads=1):
    """
    Trim reads at the transposon sequence and write what follows it to `output` (FASTQ).

    A read is kept when `transposon` is found in it (with up to `transposon_mismatches`
    mismatches; characters other than A, C, G, T and N count as mismatches). What follows
    the transposon, up to `trim_to` bp (default: the rest of the read), is written,
    uppercased, provided that none of its bases has a Phred score below `min_phred`.

    Parameters
    ----------
    reads : list of str
        FASTQ files (.gz or plain, recognised from their content), processed in this order.
    output : str
        FASTQ file receiving the kept reads.
    transposon : str
        Transposon end sequence, directly before the genomic DNA.
    barcode_up, barcode_down : str, optional
        Sequences just before and just after the barcode (both, or neither), with the
        mismatches and minimal Phred score allowed in each.
    reads_2 : list of str, optional
        The files holding the mates, for paired-end reads; the mates of the kept reads go to
        `output_2`, as they are. Mates are matched by read name, across all files, and written
        in the order of these files: give them in the same order as `reads`.
    name_suffixes : list of str, optional
        One str per file of `reads`, appended to the name of every read kept from it.
    threads : int
        Worker processes.

    A kept read is named <original name, cut at its first space><suffix>, followed by
    :BC:<barcode> when both barcode flanks are found with at least one base between them.
    Each output is written as <output>.part and renamed when complete (`output_2` first).

    Returns
    -------
    dict
        {"reads": total, "kept": kept}

    Raises
    ------
    ValueError
        A read file cannot be read (damaged or truncated; no output is left), or the
        arguments do not fit together.
    """
    def files(paths):
        return [paths] if isinstance(paths, (str, os.PathLike)) else list(paths)

    reads = files(reads)
    if (barcode_up is None) != (barcode_down is None):
        raise ValueError("barcode_up and barcode_down go together: give both or neither.")
    if (reads_2 is None) != (output_2 is None):
        raise ValueError("reads_2 and output_2 go together: give both or neither.")
    suffixes = [""] * len(reads) if name_suffixes is None else list(name_suffixes)
    if len(suffixes) != len(reads):
        raise ValueError(f"name_suffixes needs one suffix per read file ({len(reads)}), not {len(suffixes)}.")
    if any(":BC:" in suffix or any(character.isspace() for character in suffix) for suffix in suffixes):
        raise ValueError("A name suffix cannot hold ':BC:' or spaces (the barcode and the end of the name follow).")

    output = os.fspath(output)
    settings = trimming_settings(transposon, transposon_mismatches, min_phred, trim_to, barcode_up, barcode_down,
                                 barcode_up_mismatches, barcode_down_mismatches, barcode_up_phred, barcode_down_phred)
    total, kept, kept_per_file = extractor(reads, output, settings, suffixes, threads)
    outputs = [output]
    if reads_2 is not None:
        output_2 = os.fspath(output_2)
        paired_ended_rearrange(output, zip(suffixes, kept_per_file), files(reads_2), output_2)
        outputs = [output_2, output]  # read 1 last: its file tells a later run that trimming is complete
    for path in outputs:
        os.replace(path + PARTIAL, path)
    return {"reads": total, "kept": kept}


def main(argv):
    ''' The trimming step of a run: trim_reads with the run's settings (its
    cmd_input.txt, argv) on all .gz files of the read folder(s), into
    processed_reads_1.fastq (and _2) in the output folder, then trimming_log.log. '''

    variables = variables_parser(argv)
    barcodes = variables["barcodes"] == "True"
    paired_end = variables["paired_end"] == "True"
    try:
        stats = trim_reads(file_finder(variables['reads'], ['*.gz']), processed_path(variables['directory'], 1),
                           variables["transposon"],
                           transposon_mismatches=int(variables['transposon_mismatches']),
                           min_phred=int(variables['min_phred']),
                           trim_to=None if variables['trim_to'] in ("None", "") else int(variables['trim_to']),
                           barcode_up=variables["barcode_up"] if barcodes else None,
                           barcode_down=variables["barcode_down"] if barcodes else None,
                           barcode_up_mismatches=int(variables["barcode_up_mismatches"]),
                           barcode_down_mismatches=int(variables["barcode_down_mismatches"]),
                           barcode_up_phred=int(variables["barcode_up_phred"]),
                           barcode_down_phred=int(variables["barcode_down_phred"]),
                           reads_2=file_finder(variables['reads_2'], ['*.gz']) if paired_end else None,
                           output_2=processed_path(variables['directory'], 2) if paired_end else None,
                           threads=int(variables['threads']))
    except ValueError as error:
        if not isinstance(error.__cause__, DAMAGED_GZ_ERRORS):
            raise
        colourful_errors("FATAL", f"{error}. Check it (e.g. with gzip -t) or remove it from the read folder.")
        sys.exit(1)

    kept, total = stats["kept"], stats["reads"]
    with open(os.path.join(variables['directory'], "trimming_log.log"), "w+") as text_file:
        text_file.write(f"""    ####\nTN TRIMMING INFO\n    ####\n\nTotal reads trimmed: {kept}\nTotal reads in file: {total}\nPassing reads: {round(kept/total*100,2) if total else 0}%\n\n    ####\nBOWTIE2 INFO\n    ####\n\n""")


if __name__ == "__main__":
    main(sys.argv[1])

import os
import sys
import zlib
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
    of paired-end reads)."""

BLOCK_BYTES = 16 * 1024 * 1024  # decompressed data handed to a worker at a time
# trimmed reads are written under this suffix and renamed when complete, so that a
# run stopped half way never leaves a file that a later run would take as finished
PARTIAL = ".part"
# what reading a damaged or truncated .gz file raises (isal errors are not zlib errors)
DAMAGED_GZ_ERRORS = (EOFError, BadGzipFile, zlib.error, isal_zlib.error)


def processed_path(number):
    ''' processed_reads_1.fastq (or _2, the mates of paired-end reads) in the output folder. '''
    return os.path.join(variables['directory'], f"processed_reads_{number}.fastq")


def open_gz(path):
    return igzip.open(path, "rb")


def phred_below(threshold):
    ''' Quality characters (Phred+33) of scores below `threshold`. '''
    return set(chr(33 + score) for score in range(max(0, threshold)))


def trimming_settings():
    ''' Everything the workers need, sent to each of them once. '''
    settings = {"transposon": seq2bin(variables["transposon"]),
                "mismatches": variables["transposon_mismatches"],
                "keep_length": variables["trim_to"],
                "min_quality": 33 + variables["min_phred"],
                "barcode": None}
    if variables["barcodes"]:
        settings["barcode"] = {'upstream': variables["barcode_up"],
                               'downstream': variables["barcode_down"],
                               'upstream_bin': [seq2bin(variables["barcode_up"])],
                               'downstream_bin': [seq2bin(variables["barcode_down"])],
                               'miss_search_up': variables['barcode_up_mismatches'],
                               'miss_search_down': variables['barcode_down_mismatches'],
                               'quality_set_up': phred_below(variables["barcode_up_phred"]),
                               'quality_set_down': phred_below(variables["barcode_down_phred"])}
    return settings


_settings = None


def _initialise_worker(settings):
    global _settings
    _settings = settings


def trim_block(block):
    ''' Trims a block of fastq records. A read is kept when the transposon
    sequence is found; what follows it (up to --trim-to bp) is kept, provided
    that none of its bases has a quality below --min-phred. The read name is cut at its
    first space and, when the barcode flanks are found with at least one base
    between them, ":BC:<barcode>" is appended to it. Returns (fastq text, reads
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

        name = lines[i].split(b" ", 1)[0]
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


def extractor():
    ''' Trims all .gz files of the read folder into processed_reads_1.fastq
    (written as .part until the reads are complete, see main). The main process
    only decompresses and writes; the workers trim blocks of reads, a few blocks
    ahead of the writing so that both overlap. A read file that cannot be read
    (damaged or truncated) stops the run. '''

    total, kept, failed = 0, 0, None
    files = variables['fastq_file']
    with multiprocessing.Pool(processes=variables['threads'], initializer=_initialise_worker,
                              initargs=(trimming_settings(),)) as pool, \
         open(processed_path(1) + PARTIAL, "wb") as output:

        def write(result):
            nonlocal total, kept
            text, block_kept, block_total = result.get()
            output.write(text)
            kept += block_kept
            total += block_total

        for file_counter, file in enumerate(files, start=1):
            colourful_errors("INFO",
                f"Processing {file_counter} out of {len(files)} fastq files.")
            pending = collections.deque()
            try:
                with open_gz(file) as current:
                    for block in read_blocks(current):
                        pending.append(pool.apply_async(trim_block, (block,)))
                        if len(pending) >= variables['threads'] + 2:  # bounds memory
                            write(pending.popleft())
            except DAMAGED_GZ_ERRORS as error:
                failed = (file, error)
                break
            while pending:
                write(pending.popleft())

    if failed:
        os.remove(processed_path(1) + PARTIAL)
        colourful_errors("FATAL",
            f"Could not read {failed[0]} ({type(failed[1]).__name__}: {failed[1]}): the file may be damaged or "
            f"truncated. Check it (e.g. with gzip -t) or remove it from the read folder.")
        sys.exit(1)

    with open(os.path.join(variables['directory'], "trimming_log.log"), "w+") as text_file:
        text_file.write(f"""    ####\nTN TRIMMING INFO\n    ####\n\nTotal reads trimmed: {kept}\nTotal reads in file: {total}\nPassing reads: {round(kept/total*100,2) if total else 0}%\n\n    ####\nBOWTIE2 INFO\n    ####\n\n""")


def read_title(header):
    ''' Identifier shared by both reads of a pair, from the read name (up to its
    first space, without the ":BC:<barcode>" added when trimming): lane, tile, x
    and y of an Illumina name (instrument:run:flowcell:lane:tile:x:y), kept
    apart by ":" so that two reads can never share it (joined without a
    separator, tile 1120 x 21998 y 998 and x 2199 y 8998 both read
    112021998998); other names whole, without a "/1" or "/2" mate suffix. '''
    name = header.split(" ")[0].split(":BC:")[0]
    fields = name.split(":")
    if len(fields) >= 7:
        return ":".join(fields[3:7])
    return name[:-2] if name.endswith(("/1", "/2")) else name


def paired_ended_rearrange():
    ''' Writes processed_reads_2.fastq (as .part, see main) with the mates
    (from the -2 folder) of the reads kept in processed_reads_1.fastq. '''

    names, duplicated = set(), set()
    with open(processed_path(1) + PARTIAL) as current:
        for i, line in enumerate(current):
            if i % 4 == 0:
                title = read_title(line.rstrip("\n"))
                if title in names:
                    duplicated.add(title)
                names.add(title)

    with open(processed_path(2) + PARTIAL, "w") as output:
        for file in file_finder(variables['reads_2'], ['*.gz']):
            with open_gz(file) as current:
                for record in zip(*[current] * 4):
                    header = record[0].decode().rstrip("\r\n")
                    title = read_title(header)
                    if header.startswith("@") and title in names:
                        if title in duplicated:
                            duplicated.remove(title)
                        else:
                            names.remove(title)
                        output.write("\n".join([header] + [line.decode().rstrip("\r\n") for line in record[1:]]) + "\n")


def main(argv):

    global variables
    variables = variables_parser(argv)
    variables['fastq_file'] = file_finder(variables['reads'], ['*.gz'])
    variables['min_phred'] = int(variables['min_phred'])
    variables['transposon_mismatches'] = int(variables['transposon_mismatches'])
    variables['trim_to'] = None if variables['trim_to'] in ("None", "") else int(variables['trim_to'])
    variables["barcodes"] = variables["barcodes"] == "True"
    for flank in ("barcode_up", "barcode_down"):
        variables[flank] = None if variables[flank] == "None" else variables[flank]
        variables[f"{flank}_mismatches"] = int(variables[f"{flank}_mismatches"])
        variables[f"{flank}_phred"] = int(variables[f"{flank}_phred"])
    variables['threads'] = int(variables['threads'])

    extractor()
    numbers = (1,)
    if variables['paired_end'] == "True":
        paired_ended_rearrange()
        numbers = (2, 1)  # read 1 last: its file tells a later run that trimming is complete
    for number in numbers:
        os.replace(processed_path(number) + PARTIAL, processed_path(number))


if __name__ == "__main__":
    main(sys.argv[1])

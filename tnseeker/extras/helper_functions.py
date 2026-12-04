import collections
import multiprocessing
from datetime import datetime
from colorama import Fore
import csv
import subprocess
import os
import sys
import glob
import re
import numpy as np
from Bio import SeqIO

def cpu():
    """
    Determine the number of available CPU cores, leaving one free.

    Parameters
    ----------
    None

    Returns
    -------
    int
        Number of CPU cores available for processing.
    """
    c = multiprocessing.cpu_count()
    if c >= 2:
        c -= 1
    return c


def colourful_errors(warning_type, error):
    """
    Print a color-coded error message with a timestamp.

    Parameters
    ----------
    warning_type : str
        Type of warning (e.g., "FATAL", "WARNING").
    error : str
        Error message to be displayed.

    Returns
    -------
    None
    """
    warning_colour = Fore.GREEN
    if warning_type == "FATAL":
        warning_colour = Fore.RED
    elif warning_type == "WARNING":
        warning_colour = Fore.YELLOW

    print(f"{Fore.BLUE} {datetime.now().strftime('%c')}{Fore.RESET} [{warning_colour}{warning_type}{Fore.RESET}] {error}")

def csv_writer(output_file_path,output_file):
    """
    Write a list of rows to a CSV file. It is written under another name and
    renamed when complete, so that a run stopped half way never leaves a file
    that a later run would take as finished (e.g. all_insertions_NAME.csv).

    Parameters
    ----------
    output_file_path : str
        Path to the output CSV file.
    output_file : list
        List of rows (each row as a list) to be written.

    Returns
    -------
    None
    """
    with open(output_file_path + ".part", "w", newline='') as output:
        csv.writer(output).writerows(output_file)
    os.replace(output_file_path + ".part", output_file_path)

def subprocess_cmd(command, log_path=None):
    """
    Run an external program (bowtie2, BLAST); stop the run with an explanation
    when it is missing or fails, instead of failing later on its missing output.

    Parameters
    ----------
    command : list
        Program and its arguments.
    log_path : str, optional
        File receiving the program's messages (stderr), e.g. bowtie2's
        alignment summary; by default they are shown on screen.

    Returns
    -------
    bytes
        What the program wrote to stdout.
    """
    try:
        if log_path is None:
            return subprocess.run(command, stdout=subprocess.PIPE, check=True).stdout
        with open(log_path, "w") as log:
            return subprocess.run(command, stdout=subprocess.PIPE, stderr=log, check=True).stdout
    except FileNotFoundError:
        colourful_errors("FATAL", f"{command[0]} was not found. Check that it is installed and on the PATH.")
    except subprocess.CalledProcessError as error:
        where = f" (see {log_path})" if log_path else " (see the messages above)"
        colourful_errors("FATAL", f"{command[0]} failed with exit status {error.returncode}{where}.")
    sys.exit(1)
    
def file_finder(folder, patterns):
    """
    Files of a folder matching any of the glob patterns (e.g. ["*.gz"]),
    sorted by name, so that they are always processed in the same order.

    Parameters
    ----------
    folder : str
        Path to the folder to search.
    patterns : list
        Glob patterns of the file names.

    Returns
    -------
    list
        Matching file paths.
    """
    return sorted({path for pattern in patterns for path in glob.glob(os.path.join(folder, pattern))})

def variables_parser(var_file):
    """
    Parse a file of "key : value" entries and return a dictionary of key-value pairs.

    Parameters
    ----------
    var_file : str
        Path to the variable file.

    Returns
    -------
    dict
        Dictionary containing parsed key-value pairs.
    """
    variables = {}
    with open(var_file) as current:
        for line in current:
            key, value = line.rstrip("\r\n").split(" : ", 1)
            variables[setting_name(key)] = value
    return variables


def setting_name(key):
    """
    Name of a setting as written in cmd_input.txt, without anything written
    after it in brackets (older versions added the command-line switch there).
    """
    return key.split(" (")[0].strip()

def adjust_spines(ax, spines,x,y):
    """
    Adjust the spines of a matplotlib axis for better visibility.

    Parameters
    ----------
    ax : matplotlib axis
        The axis to modify.
    spines : list
        List of spines to adjust (e.g., ["left", "bottom"]).
    x : tuple
        Bounds for the x-axis spine.
    y : tuple
        Bounds for the y-axis spine.

    Returns
    -------
    None
    """
    for loc, spine in ax.spines.items():
        if loc in spines:
            spine.set_position(('outward', 2.5))  
            if (loc == 'left') or (loc == 'right'):
                spine.set_bounds(y)
            else:
                spine.set_bounds(x)
        else:
            spine.set_color('none') 

# ------------------------------------------------------------------------------
# Genome annotation loading
# ------------------------------------------------------------------------------

# feature types that describe a whole gene / transcription unit (ncRNA_gene: Ensembl)
GENE_TYPES = {"gene", "pseudogene", "ncRNA_gene"}
PRODUCT_TYPES = {"CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "RNase_P_RNA",
                 "RNase_MRP_RNA", "SRP_RNA", "antisense_RNA", "snRNA", "snoRNA",
                 "lnc_RNA", "mRNA", "transcript", "pseudogenic_transcript",
                 "pseudogenic_tRNA", "pseudogenic_rRNA"}
# feature types that are never units of their own (sub-parts or whole-sequence descriptors)
IGNORED_TYPES = {"region", "source", "chromosome", "contig", "plasmid", "exon", "intron",
                 "five_prime_UTR", "three_prime_UTR", "sig_peptide", "mat_peptide",
                 "transit_peptide", "propeptide"}

# annotation files whose parsing messages were already shown (see load_features)
_REPORTED_ANNOTATIONS = set()


def _qualifier(feature, key):
    value = feature.qualifiers.get(key)
    return value[0] if value else None


def _resolve_origin_span(start, end, parts, contig_length):
    """Return (start, end, dropped_piece) in 0-based half-open coordinates.

    Features crossing the origin of a circular contig are written either as
    end > contig length (GFF3) or as a join() of a piece at the contig end and
    a piece at the contig start (GenBank). Downstream code needs start < end,
    so the longer of the two pieces is kept and the other one is returned
    (None when the feature does not cross the origin)."""
    if not contig_length:
        return start, end, None
    if end > contig_length:  # GFF3 convention
        pieces = [(start, contig_length), (0, end - contig_length)]
    elif len(parts) > 1 and (end - start) > contig_length / 2 and \
            any(p.start == 0 for p in parts) and any(p.end == contig_length for p in parts):
        tail = [p for p in parts if p.start > contig_length / 2]
        head = [p for p in parts if p.start <= contig_length / 2]
        pieces = [(min(int(p.start) for p in tail), contig_length),
                  (0, max(int(p.end) for p in head))]
    else:
        return start, end, None
    pieces.sort(key=lambda p: p[1] - p[0], reverse=True)
    return pieces[0][0], pieces[0][1], pieces[1]


def annotation_format(path):
    """
    "GenBank" or "GFF" (GFF3), recognised from the start of the file whatever
    its extension: a GenBank file starts with a LOCUS line, a GFF3 file with
    "##gff-version" or, without that header, with lines of 9 tab-separated
    columns. None for any other file.
    """
    with open(path, errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("LOCUS"):
                return "GenBank"
            if line.startswith("##gff-version"):
                return "GFF"
            if line.startswith("#"):
                continue
            return "GFF" if len(line.split("\t")) == 9 else None
    return None


def is_fasta(path):
    """ Whether the file starts (after blank lines) with a FASTA header line. """
    with open(path, errors="replace") as handle:
        for line in handle:
            if line.strip():
                return line.startswith(">")
    return False


def _read_annotation_records(annotation_file):
    kind = annotation_format(annotation_file)
    if kind == "GenBank":
        return list(SeqIO.parse(annotation_file, "genbank"))
    if kind == "GFF":
        from BCBio import GFF
        with open(annotation_file) as handle:
            return list(GFF.parse(handle))
    raise ValueError(f"{annotation_file} is neither a GenBank nor a GFF3 file")


def _record_length(record):
    """ Contig length of an annotation record: its sequence, or the
    ##sequence-region header of a GFF without sequence (None when unknown). """
    if record.seq.defined and len(record.seq) > 0:
        return len(record.seq)
    regions = [int(r[2]) for r in record.annotations.get("sequence-region", []) if r[0] == record.id]
    return max(regions) if regions else None


def write_annotation_genome(annotation_file, fasta_file):
    """
    Writes the genome sequence held by an annotation file (a GenBank file, or a
    GFF3 file with a ##FASTA section) to fasta_file. Returns the number of
    contigs written; nothing is written when the annotation has no sequence.
    """
    records = [record for record in _read_annotation_records(annotation_file)
               if record.seq.defined and len(record.seq) > 0]
    if records:
        with open(fasta_file, "w") as handle:
            SeqIO.write([record.upper() for record in records], handle, "fasta")
    return len(records)


def genome_mismatches(annotation_file, fasta_file):
    """
    Differences between an annotation and a genome FASTA that would put the
    annotated features at the wrong positions: annotated contigs missing from
    the FASTA, and contigs of different lengths. Returns a list of descriptions
    (empty when they match).
    """
    genome = {record.id: len(record.seq) for record in SeqIO.parse(fasta_file, "fasta")}
    problems = []
    for record in _read_annotation_records(annotation_file):
        length = _record_length(record)
        if record.id not in genome:
            if record.features:
                problems.append(f"contig {record.id} of the annotation is not in the genome FASTA")
        elif length is not None and length != genome[record.id]:
            problems.append(f"contig {record.id} is {length:,} bp in the annotation but {genome[record.id]:,} bp in the genome FASTA")
    return problems


def load_features(annotation_file, fasta_file=None):
    """
    Load a GenBank or GFF3 annotation into one feature per gene.

    GenBank files are read with Biopython and GFF3 files with BCBio-GFF, which
    handles embedded ##FASTA sections (Prokka), escaped attributes and
    gene -> CDS/RNA hierarchies. Features sharing a locus_tag (or a parent
    feature) are merged, so a gene and its CDS give a single entry.
    Whole-sequence descriptors (region/source) and annotation without a
    locus_tag that is not a gene/RNA/CDS (e.g. repeat_region, misc_feature)
    are ignored; the types of the latter are listed on screen, so that a kind
    of feature left out is noticed. Messages about a file are shown the first
    time it is read only (a run reads the annotation in several steps).

    Parameters
    ----------
    annotation_file : str
        Path to a GenBank or GFF3 file (recognised from its content, see
        annotation_format).
    fasta_file : str, optional
        Genome FASTA. When given, its sequences take precedence (it is the
        reference the reads were aligned to) and define the contig lengths.

    Returns
    -------
    features : list of dict
        Keys: ID, gene, product, type, contig, start, end (1-based, inclusive),
        orientation ("+"/"-") and domain_size (end - start). File order.
    contig_lengths : dict
        Contig id -> length.
    sequences : dict
        Contig id -> upper-case sequence, for every contig whose sequence is known.
    """
    records = _read_annotation_records(annotation_file)
    first_reading = str(annotation_file) not in _REPORTED_ANNOTATIONS
    _REPORTED_ANNOTATIONS.add(str(annotation_file))

    def report(kind, message):
        if first_reading:
            colourful_errors(kind, message)

    sequences, contig_lengths = {}, {}
    for rec in records:
        # without a sequence, BCBio sizes the record to the last feature; the
        # real length is in the ##sequence-region header (see _record_length)
        contig_lengths[rec.id] = _record_length(rec) or len(rec.seq)
        if rec.seq.defined and len(rec.seq) > 0:
            sequences[rec.id] = str(rec.seq).upper()

    if fasta_file:
        for rec in SeqIO.parse(fasta_file, "fasta"):
            if contig_lengths.get(rec.id) and contig_lengths[rec.id] != len(rec.seq):
                report("WARNING",
                    f"Contig {rec.id} is {contig_lengths[rec.id]} bp in the annotation but {len(rec.seq)} bp in the fasta. Using the fasta.")
            sequences[rec.id] = str(rec.seq).upper()
            contig_lengths[rec.id] = len(rec.seq)

    units = {}  # (contig, unit id) -> list of (feature, start, end)
    left_out = collections.Counter()  # type -> features without a locus_tag that are not a gene/RNA/CDS

    def walk(feature, contig, parent_key):
        locus_tag = _qualifier(feature, "locus_tag")
        key = (contig, locus_tag) if locus_tag else parent_key
        start, end = int(feature.location.start), int(feature.location.end)
        if key is None and feature.type in GENE_TYPES | PRODUCT_TYPES:
            own_id = feature.id if feature.id and feature.id != "<unknown id>" else None
            key = (contig, own_id or f"{feature.type}_{start + 1}_{end}")
        if feature.type not in IGNORED_TYPES:
            if key is not None:
                units.setdefault(key, []).append((feature, start, end))
            else:
                left_out[feature.type] += 1
        for sub in getattr(feature, "sub_features", []) or []:
            walk(sub, contig, key)

    for rec in records:
        for feature in rec.features:
            walk(feature, rec.id, None)
    if left_out:
        report("INFO",
            "Annotation features left out of the analysis (no locus_tag, and not a gene, RNA or CDS): "
            + ", ".join(f"{kind} ({n})" for kind, n in left_out.most_common()))

    features, wrapped, seen_ids = [], [], {}
    for (contig, unit_id), members in units.items():
        gene_level = [m for m in members if m[0].type in GENE_TYPES]
        products = [m for m in members if m[0].type not in GENE_TYPES]
        feature, start, end = gene_level[0] if gene_level else members[0]
        start, end, dropped = _resolve_origin_span(start, end, feature.location.parts,
                                                   contig_lengths.get(contig))
        if dropped:
            wrapped.append(unit_id)

        name = next((_qualifier(m[0], "gene") for m in gene_level + products
                     if _qualifier(m[0], "gene")), None)
        if name is None:
            name = next((_qualifier(m[0], "Name") for m in gene_level
                         if _qualifier(m[0], "Name")), None)
        product = next((_qualifier(m[0], "product") for m in products + gene_level
                        if _qualifier(m[0], "product")), None)
        if product is None:
            product = next((_qualifier(m[0], "note") for m in products + gene_level
                            if _qualifier(m[0], "note")), None)
        if product is None:  # Ensembl: "description" attribute, without its " [Source:...]" suffix
            product = next((re.sub(r"\s*\[Source:[^\]]*\]$", "", _qualifier(m[0], "description"))
                            for m in gene_level + products if _qualifier(m[0], "description")), None)

        # IDs have to be unique downstream; disambiguate repeated locus tags across contigs
        seen_ids[unit_id] = seen_ids.get(unit_id, 0) + 1
        feature_id = unit_id if seen_ids[unit_id] == 1 else f"{unit_id}_{contig}"

        features.append({"ID": feature_id,
                         "gene": name or unit_id,
                         "product": product,
                         "type": products[0][0].type if products else feature.type,
                         "contig": contig,
                         "start": start + 1,
                         "end": end,
                         "orientation": "-" if feature.location.strand == -1 else "+",
                         "domain_size": end - (start + 1),
                         # other half of an origin-spanning feature (1-based), kept out of intergenic regions
                         "dropped_piece": (dropped[0] + 1, dropped[1]) if dropped else None})

    for contig in contig_lengths:
        if not contig_lengths[contig]:
            ends = [f["end"] for f in features if f["contig"] == contig]
            contig_lengths[contig] = max(ends) if ends else 0
            report("WARNING",
                f"No length found for contig {contig} (no sequence-region header, sequence or fasta); using the last annotated position.")

    if wrapped:
        report("WARNING",
            f"{len(wrapped)} feature(s) span the contig origin; only their longer part is analysed: {', '.join(wrapped)}")

    return features, contig_lengths, sequences


def inter_gene_annotater(features, contig_lengths, intergenic_size_cutoff):
    """
    Annotate intergenic regions between the features of each contig.

    A region starts intergenic_size_cutoff bp after the furthest feature end
    seen so far (so features nested inside longer ones never open a gap) and
    ends intergenic_size_cutoff bp before the next feature start. Regions are
    also added before the first and after the last feature of each contig,
    and contigs without any feature become a single region.

    Parameters
    ----------
    features : list of dict
        Output of load_features (1-based, inclusive coordinates). The dropped
        piece of origin-spanning features also blocks intergenic regions.
    contig_lengths : dict
        Contig id -> length.
    intergenic_size_cutoff : int
        bp next to each feature excluded from the intergenic regions.

    Returns
    -------
    dict
        Region name -> (start, end, domain_size, contig), 1-based inclusive.
    """
    by_contig = {contig: [] for contig in contig_lengths}
    for feature in features:
        by_contig.setdefault(feature["contig"], []).append(feature)
        if feature.get("dropped_piece"):  # occupies sequence even though it is not analysed
            start, end = feature["dropped_piece"]
            by_contig[feature["contig"]].append({**feature, "start": start, "end": end})

    ir_annotation = {}
    count = 0

    def add(label, start, end, contig):
        nonlocal count
        if end - start >= 1:
            count += 1
            ir_annotation[f"IR_{count}_{label}"] = (start, end, end - start, contig)

    for contig, contig_features in by_contig.items():
        contig_length = contig_lengths.get(contig, 0)
        if not contig_features:
            add(f"contig_{contig}_-whole", 1, contig_length, contig)
            continue

        contig_features = sorted(contig_features, key=lambda f: (f["start"], f["end"]))
        first = contig_features[0]
        add(f"contig_{contig}_-start_{first['gene']}_{first['orientation']}",
            1, first["start"] - intergenic_size_cutoff - 1, contig)

        upstream = first  # feature reaching furthest downstream so far
        for feature in contig_features[1:]:
            add(f"{upstream['gene']}_{upstream['orientation']}_UNTIL_{feature['gene']}_{feature['orientation']}",
                upstream["end"] + intergenic_size_cutoff + 1,
                feature["start"] - intergenic_size_cutoff - 1, contig)
            if feature["end"] > upstream["end"]:
                upstream = feature

        add(f"{upstream['gene']}_{upstream['orientation']}_contig_{contig}_-end",
            upstream["end"] + intergenic_size_cutoff + 1, contig_length, contig)

    return ir_annotation

# header of all_insertions_<name>.csv (one row per insertion per feature containing it; intergenic rows have an
# empty "Gene Orientation"; the relative position is measured from the gene's 5' end). Other packages read "Read Counts",
# "Gene Name" and "Relative Position in Gene (0-1)" by name: renaming one breaks them.
INSERTION_COLUMNS = ["#Contig", "position", "Orientation", "Read Counts", "Average mapQ across reads",
                     "Gene Name", "Gene Product", "Gene Orientation", "Relative Position in Gene (0-1)"]

CIGAR_PATTERN = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_CONSUMING = set("MDN=X")

# SAM flag bits
FLAG_PAIRED, FLAG_UNMAPPED, FLAG_REVERSE, FLAG_READ1 = 0x1, 0x4, 0x10, 0x40
FLAG_SECONDARY, FLAG_SUPPLEMENTARY = 0x100, 0x800


def transposon_read(flag, paired_end):
    """
    Whether a SAM alignment (flag) is the primary alignment of the read that
    starts in the transposon: the read of single-end data, or read 1 of
    paired-end data, however its mate aligned (properly paired, discordant,
    or not at all). The insertion site is read 1's 5' end, so it does not
    depend on the mate.
    """
    if flag & (FLAG_UNMAPPED | FLAG_SECONDARY | FLAG_SUPPLEMENTARY):
        return False
    return bool(flag & FLAG_READ1) if paired_end else not flag & FLAG_PAIRED


# Other packages parse their alignments with bowtie2parser: keep the import path (tnseeker.extras.helper_functions), the
# three arguments and the keys "aligned_valid_reads", "aligned_reads", "local", "orientation" and "contig" stable;
# changing them breaks those packages, possibly without an error
def bowtie2parser(sam, mapq, paired_end):
    """
    Parse one SAM alignment line and locate the transposon junction.

    The read starts at the transposon end, so the junction is the read's 5'
    end: the leftmost aligned base (POS) for forward reads and the rightmost
    aligned base (POS + reference length from the CIGAR - 1) for reverse reads.
    Reads soft/hard-clipped at the junction end are rejected, since the true
    insertion site is then uncertain.

    Parameters
    ----------
    sam : list
        A line from a SAM file split into fields.
    mapq : int
        Minimum mapping quality threshold.
    paired_end : bool
        Paired-end data: the transposon read is read 1 (see transposon_read).

    Returns
    -------
    dict
        Empty for headers/unaligned lines. "aligned_reads" is set for every
        aligned line. For transposon reads (see transposon_read), "aligned_length"
        is the reference length of the alignment, and:
        - "aligned_valid_reads", "local" (1-based junction position, str) and
          "orientation" for reads passing all filters;
        - "ambiguous" plus "local"/"orientation" for reads rejected as
          multi-mapping (XS tag) or below the MAPQ threshold, so that
          ambiguous reads can be counted per position;
        - "junction_clipped" for reads rejected because of clipping.
    """
    output = {}
    if sam[0].startswith("@") or len(sam) < 11 or sam[2] == "*":  # headers and unaligned reads
        return output
    flag = int(sam[1])
    if flag & FLAG_UNMAPPED:  # an unaligned mate is listed at its partner's position
        return output

    output["aligned_reads"] = 1
    output["contig"] = sam[2]
    output["flag"] = flag
    output["map_quality"] = float(sam[4])
    output["orientation"] = ""

    if not transposon_read(flag, paired_end):
        return output

    operations = [(int(length), op) for length, op in CIGAR_PATTERN.findall(sam[5])]
    if not operations:
        return output

    position = int(sam[3])
    reference_length = sum(length for length, op in operations if op in REFERENCE_CONSUMING)
    output["aligned_length"] = reference_length
    if not flag & FLAG_REVERSE:  # transposon read on the forward strand: junction at the leftmost base
        clipped = operations[0][1] in "SH"
        orientation, local = "+", str(position)
    else:  # reverse strand: junction at the rightmost aligned base
        clipped = operations[-1][1] in "SH"
        orientation, local = "-", str(position + reference_length - 1)

    multi = any(field.startswith("XS:i:") for field in sam[11:])  # multiple alignments
    if multi or (output["map_quality"] < mapq):
        if not clipped:
            output["ambiguous"] = 1
            output["orientation"], output["local"] = orientation, local
        return output

    if clipped:
        output["junction_clipped"] = 1
        return output

    output["orientation"], output["local"] = orientation, local
    output["aligned_valid_reads"] = 1
    return output


# read length (bp) used to find the genome positions where reads can be placed
# uniquely (see unique_read_windows) when neither --min-mappable nor a measurement is known
MIN_MAP_DEFAULT = 50

# largest gap (bp between them) for a gene and the next gene on the same strand to be
# treated as one operon, when noting possible polar effects in the final table (--operon-gap)
OPERON_GAP_DEFAULT = 50


def min_map_length(settings):
    """
    Read length used to find the uniquely mappable positions, from the run
    settings (cmd_input.txt, as read by variables_parser): --min-mappable when
    the user gave it ("min_mappable"), otherwise the length measured from the
    reads by a full run ("min_mappable_measured", see sam2insertions),
    otherwise MIN_MAP_DEFAULT. Returns (length, where it comes from).
    """
    for key, source in (("min_mappable", "--min-mappable"), ("min_mappable_measured", "measured from the reads")):
        value = settings.get(key)
        if value not in (None, "None", ""):
            return int(value), source
    return MIN_MAP_DEFAULT, "default"


def record_setting(settings_path, key, value):
    """
    Sets `key : value` in a run settings file (cmd_input.txt), replacing the
    line of that key if there is one.
    """
    with open(settings_path) as handle:
        lines = [line for line in handle if setting_name(line.split(" : ")[0]) != key]
    lines.append(f"{key} : {value}\n")
    with open(settings_path, "w") as handle:
        handle.writelines(lines)


def unique_read_windows(sequences, k):
    """
    Which k-bp reads can be placed uniquely on the genome.

    Parameters
    ----------
    sequences : dict
        Contig id -> sequence.
    k : int
        Read length.

    Returns
    -------
    dict
        Contig id -> boolean array U, where U[i] is True when the k-mer starting
        at 0-based position i (forward strand; contigs treated as circular)
        occurs exactly once in the genome, counting both strands of every contig.
        A '+' insertion at 1-based position p yields the read of window p-1; a
        '-' insertion at p yields the reverse complement of window p-k.
        k-mers containing non-ACGT bases count as not unique. Matching is exact:
        copies differing by a few mismatches count as unique here, although an
        aligner may still give their reads a low MAPQ.
    """
    lookup = np.full(256, 4, dtype=np.uint64)
    for code, base in enumerate("ACGT"):
        lookup[ord(base)] = code
    multiplier = np.uint64(0x9E3779B97F4A7C15)  # odd 64-bit constant; hashes wrap modulo 2**64

    def window_hashes(codes):
        length = len(codes)
        extended = np.concatenate([codes, codes[:k - 1]])
        hashes = np.zeros(length, dtype=np.uint64)
        for j in range(k):
            hashes = hashes * multiplier + (extended[j:j + length] + np.uint64(1))
        ambiguous_base = np.concatenate([[0], np.cumsum(extended == 4)])
        has_n = (ambiguous_base[k:k + length] - ambiguous_base[:length]) > 0
        return hashes, has_n

    forward, pooled = {}, []
    for contig, sequence in sequences.items():
        codes = lookup[np.frombuffer(sequence.upper().encode("ascii", "replace"), dtype=np.uint8)]
        if len(codes) < k:
            forward[contig] = None
            continue
        reverse_complement = np.where(codes < 4, np.uint64(3) - codes, np.uint64(4))[::-1]
        fwd_hashes, fwd_n = window_hashes(codes)
        rc_hashes, rc_n = window_hashes(reverse_complement)
        forward[contig] = (fwd_hashes, fwd_n)
        pooled += [fwd_hashes[~fwd_n], rc_hashes[~rc_n]]

    values, counts = np.unique(np.concatenate(pooled), return_counts=True) if pooled else (np.zeros(0, np.uint64), np.zeros(0))
    unique = {}
    for contig, sequence in sequences.items():
        if forward[contig] is None:
            unique[contig] = np.zeros(len(sequence), dtype=bool)
            continue
        hashes, has_n = forward[contig]
        index = np.clip(np.searchsorted(values, hashes), 0, len(values) - 1)
        unique[contig] = (~has_n) & (values[index] == hashes) & (counts[index] == 1)
    return unique

import multiprocessing
from datetime import datetime
from colorama import Fore
import csv
import subprocess
import os
import glob
import re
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
    Write a list of rows to a CSV file.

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
    with open(output_file_path, "w", newline='') as output:
        writer = csv.writer(output)
        writer.writerows(output_file)

def subprocess_cmd(command):
    """
    Run a command using subprocess and return the output.

    Parameters
    ----------
    command : list
        List of command-line arguments.

    Returns
    -------
    str
        Output of the command if successful, or error message if failed.
    """
    try:
        return subprocess.check_output(command)
    except subprocess.CalledProcessError as e:
        return e.output.decode()
    
def file_finder(folder, ext, search_term = None):
    """
    Find files in a given folder with specific extensions and an optional search term.

    Parameters
    ----------
    folder : str
        Path to the folder to search.
    ext : list
        List of file extensions to look for.
    search_term : str, optional
        Substring to filter filenames (default is None).

    Returns
    -------
    list or str
        List of matching file paths or a single file path if search_term is specified.
    """
    pathing = []
    for exten in ext:
        for filename in glob.glob(os.path.join(folder, exten)):
            if search_term is None:
                pathing.append(filename) 
            else:
                find = filename.find(search_term) 
                if find != -1: 
                    return filename
    return pathing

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
            key,value = line[:-1].split(" : ")
            variables[key] = value
    return variables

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

# feature types that describe a whole gene / transcription unit
GENE_TYPES = {"gene", "pseudogene"}
PRODUCT_TYPES = {"CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "RNase_P_RNA",
                 "RNase_MRP_RNA", "SRP_RNA", "antisense_RNA", "snRNA", "snoRNA",
                 "lnc_RNA", "mRNA", "transcript", "pseudogenic_transcript",
                 "pseudogenic_tRNA", "pseudogenic_rRNA"}
# feature types that are never units of their own (sub-parts or whole-sequence descriptors)
IGNORED_TYPES = {"region", "source", "chromosome", "contig", "plasmid", "exon", "intron",
                 "five_prime_UTR", "three_prime_UTR", "sig_peptide", "mat_peptide",
                 "transit_peptide", "propeptide"}

GENBANK_EXTENSIONS = (".gb", ".gbk", ".gbff", ".genbank")
GFF_EXTENSIONS = (".gff", ".gff3")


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


def _read_annotation_records(annotation_file):
    lowered = str(annotation_file).lower()
    if lowered.endswith(GENBANK_EXTENSIONS):
        return list(SeqIO.parse(annotation_file, "genbank"))
    if lowered.endswith(GFF_EXTENSIONS):
        from BCBio import GFF
        with open(annotation_file) as handle:
            return list(GFF.parse(handle))
    raise ValueError(f"Unrecognised annotation file extension: {annotation_file}")


def load_features(annotation_file, fasta_file=None):
    """
    Load a GenBank or GFF3 annotation into one feature per gene.

    GenBank files are read with Biopython and GFF3 files with BCBio-GFF, which
    handles embedded ##FASTA sections (Prokka), escaped attributes and
    gene -> CDS/RNA hierarchies. Features sharing a locus_tag (or a parent
    feature) are merged, so a gene and its CDS give a single entry.
    Whole-sequence descriptors (region/source) and annotation without a
    locus_tag that is not a gene/RNA/CDS (e.g. repeat_region, misc_feature)
    are ignored.

    Parameters
    ----------
    annotation_file : str
        Path to a .gb/.gbk/.gbff or .gff/.gff3 file.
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

    sequences, contig_lengths = {}, {}
    for rec in records:
        contig_lengths[rec.id] = len(rec.seq)
        if rec.seq.defined and len(rec.seq) > 0:
            sequences[rec.id] = str(rec.seq).upper()

    if fasta_file:
        for rec in SeqIO.parse(fasta_file, "fasta"):
            if contig_lengths.get(rec.id) and contig_lengths[rec.id] != len(rec.seq):
                colourful_errors("WARNING",
                    f"Contig {rec.id} is {contig_lengths[rec.id]} bp in the annotation but {len(rec.seq)} bp in the fasta. Using the fasta.")
            sequences[rec.id] = str(rec.seq).upper()
            contig_lengths[rec.id] = len(rec.seq)

    units = {}  # (contig, unit id) -> list of (feature, start, end)

    def walk(feature, contig, parent_key):
        locus_tag = _qualifier(feature, "locus_tag")
        key = (contig, locus_tag) if locus_tag else parent_key
        start, end = int(feature.location.start), int(feature.location.end)
        if key is None and feature.type in GENE_TYPES | PRODUCT_TYPES:
            own_id = feature.id if feature.id and feature.id != "<unknown id>" else None
            key = (contig, own_id or f"{feature.type}_{start + 1}_{end}")
        if key is not None and feature.type not in IGNORED_TYPES:
            units.setdefault(key, []).append((feature, start, end))
        for sub in getattr(feature, "sub_features", []) or []:
            walk(sub, contig, key)

    for rec in records:
        for feature in rec.features:
            walk(feature, rec.id, None)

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
            colourful_errors("WARNING",
                f"No length found for contig {contig} (no sequence-region header, sequence or fasta); using the last annotated position.")

    if wrapped:
        colourful_errors("WARNING",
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

CIGAR_PATTERN = re.compile(r"(\d+)([MIDNSHP=X])")
REFERENCE_CONSUMING = set("MDN=X")


def bowtie2parser(sam, mapq, flag_list):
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
    flag_list : list
        [forward flag, reverse flag] of the transposon read
        ([0, 16] single-end, [99, 83] paired-end read 1).

    Returns
    -------
    dict
        Empty for headers/unaligned lines. "aligned_reads" is set for every
        aligned line; "aligned_valid_reads", "local" (1-based junction
        position, str) and "orientation" for reads passing all filters;
        "junction_clipped" for reads rejected because of clipping.
    """
    output = {}
    if sam[0].startswith("@") or len(sam) < 11 or sam[2] == "*":  # headers and unaligned reads
        return output

    flag = int(sam[1])
    output["aligned_reads"] = 1
    output["contig"] = sam[2]
    output["flag"] = flag
    output["cigar"] = sam[5]
    output["sequence"] = sam[9]
    output["map_quality"] = float(sam[4])
    output["orientation"] = ""
    multi = any(field.startswith("XS:i:") for field in sam[11:])  # multiple alignments

    if (flag not in flag_list) or multi or (output["map_quality"] < mapq):
        return output

    operations = [(int(length), op) for length, op in CIGAR_PATTERN.findall(sam[5])]
    if not operations:
        return output

    position = int(sam[3])
    if flag == flag_list[0]:  # transposon read on the forward strand: junction at the leftmost base
        if operations[0][1] in "SH":
            output["junction_clipped"] = 1
            return output
        output["orientation"] = "+"
        output["local"] = str(position)
    else:  # reverse strand: junction at the rightmost aligned base
        if operations[-1][1] in "SH":
            output["junction_clipped"] = 1
            return output
        reference_length = sum(length for length, op in operations if op in REFERENCE_CONSUMING)
        output["orientation"] = "-"
        output["local"] = str(position + reference_length - 1)

    output["aligned_valid_reads"] = 1
    return output


def reference_border(sequence, position, orientation):
    """
    Genome dinucleotide at a transposon junction.

    Taken from the reference rather than the read, so sequencing errors in the
    first read bases cannot change it. The format is the one the read-based
    border used: "+" gives the forward-strand bases at position and position+1;
    "-" gives the forward-strand bases at position and position-1 (reversed,
    not complemented - Essential_Finder complements "-" borders, yielding the
    dinucleotide at the read's 5' end). Contigs are treated as circular.

    Parameters
    ----------
    sequence : str
        Contig sequence.
    position : int
        1-based junction position.
    orientation : str
        "+" or "-".
    """
    i = position - 1
    if orientation == "+":
        return sequence[i] + sequence[(i + 1) % len(sequence)]
    return sequence[i] + sequence[(i - 1) % len(sequence)]

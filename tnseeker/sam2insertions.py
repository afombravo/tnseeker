import collections
import numpy as np
import os
from tnseeker.extras.helper_functions import colourful_errors,csv_writer,variables_parser,load_features,inter_gene_annotater,bowtie2parser,transposon_read,unique_read_windows,min_map_length,record_setting,INSERTION_COLUMNS
from matplotlib import pyplot as plt
from colorama import Fore
import sys

""" This script processes and analyzes sequencing data from a SAM (Sequence Alignment/Map) file. 
    The main purpose is to extract information about transposon insertions in a given genome 
    and generate statistics, including the read histogram, for further analysis.
"""

# joins the annotations of the features containing one insertion in the barcode tables
# (never found in gene products, which can contain ';' or ',')
FEATURE_SEPARATOR = " | "

def main(argv):
    global variables
    variables = variables_parser(argv)
    variables["sam_file"] = os.path.join(variables["directory"], "alignment.sam")
    variables["read_threshold"] = int(variables["read_threshold"])
    variables["barcodes"] = variables["barcodes"] == "True"
    variables["min_quality"] = int(variables["min_quality"])
    variables["settings_path"] = argv  # the measured read length is recorded there (min_mappable_measured)
    variables["intergenic_margin"] = int(variables["intergenic_margin"])
    variables["paired_end"] = variables["paired_end"] == "True"

    extractor()

def plotter(insertion_count, naming, output_folder):
    
    reads = []
    for key in insertion_count:
        reads.append(insertion_count[key].count)

    if not reads:
        return f"Read distribution for {naming}: no insertions\n"
    reads = np.asarray(reads, dtype=float)

    median = np.median(reads)
    average = int(np.average(reads))
    std = int(np.std(reads))

    statistics = f"Read distribution for {naming}:\n  Median: {median}\n  Average: {average}\n  Std: {std}\n"

    fig, ax = plt.subplots(figsize=(6, 3.6))
    # read counts are whole numbers: bin edges halfway between them, about evenly spaced on the log axis
    edges = np.unique(np.round(np.logspace(0, np.log10(reads.max() + 1), 40))) - 0.5
    edges = np.append(edges, reads.max() + 0.5)
    ax.hist(reads, bins=edges, weights=np.full(len(reads), 100 / len(reads)), color="#0072B2", edgecolor="none")
    ax.set_xscale("log")
    ax.set_xlim(0.5, edges[-1] * 1.2)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda value, _: f"{value:,.0f}"))
    ax.axvline(median, color="0.35", linestyle="--", linewidth=1, label=f"Median ({median:g} reads)")
    ax.set_title(f"Reads per insertion site ({len(reads):,} insertion sites)", size=10)
    ax.set_xlabel("Reads per insertion site")
    ax.set_ylabel("Insertion sites (%)")
    ax.legend(frameon=False, fontsize=8)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    fig.tight_layout()
    fig.savefig(output_folder + f"/read_distribution_{naming}.png", dpi=300)
    plt.close(fig)

    return statistics

class Insertion():
    ''' One unique insertion (contig, 1-based junction position, orientation):
    its reads, their summed (then average) MAPQ, reads per barcode and the
    features containing it. '''

    def __init__(self, contig=None, local=None, orientation=None, count=None, mapQ=0):

        self.contig = contig
        self.local = local
        self.orientation = orientation
        self.count = count
        self.mapQ = mapQ
        self.barcode = {}
        # one (name, product, gene orientation, relative position) per feature containing the insertion
        self.annotations = []

    def annotation_rows(self):
        ''' Annotation columns for the output tables: one entry per feature
        containing the insertion (an insertion in overlapping genes is listed
        once per gene), or a single empty entry when it is in none. '''
        return self.annotations or [(None, None, None, None)]

    def joined_annotation(self):
        ''' Annotation columns for the barcode tables, which list an insertion
        once: the features containing it joined with FEATURE_SEPARATOR, in the
        same order in every column (e.g. "geneA | geneB" and "+ | -"). An
        insertion in a single feature (or in none) keeps its plain values. '''
        rows = self.annotation_rows()
        if len(rows) == 1:
            return rows[0]
        return tuple(FEATURE_SEPARATOR.join("" if value is None else str(value) for value in column)
                     for column in zip(*rows))

def extractor():

    aligned_reads, aligned_valid_reads, junction_clipped_reads = 0, 0, 0
    flag_counts = {}  # SAM flag -> aligned reads (to explain a run without insertions)
    insertion_count = {}
    ambiguous_count = {}  # (contig, position, orientation) -> reads rejected as multi-mapping / low MAPQ
    aligned_lengths = {}  # aligned read length -> number of transposon reads (see measured_read_length)

    paired_end = variables["paired_end"]  # the transposon read is then read 1 (see transposon_read)
    sam_file = variables["sam_file"]

    colourful_errors("INFO",
        "Parsing Bowtie alignments into an insertion matrix.")

    with open(sam_file) as current:
        for line in current:
            sam = line.split('\t')
            sam_output = bowtie2parser(sam, variables["min_quality"], paired_end)
            
            if "aligned_reads" in sam_output:
                aligned_reads += 1
                flag_counts[sam_output["flag"]] = flag_counts.get(sam_output["flag"], 0) + 1

            if "junction_clipped" in sam_output:
                junction_clipped_reads += 1

            if "aligned_length" in sam_output:
                aligned_lengths[sam_output["aligned_length"]] = aligned_lengths.get(sam_output["aligned_length"], 0) + 1

            if "ambiguous" in sam_output:
                key = (sam_output["contig"], sam_output["local"], sam_output["orientation"])
                ambiguous_count[key] = ambiguous_count.get(key, 0) + 1

            if "aligned_valid_reads" in sam_output:
                aligned_valid_reads += 1
                key = (sam_output["contig"], sam_output["local"], sam_output["orientation"])
                if key not in insertion_count: 
                    insertion_count[key] = Insertion(contig=sam_output["contig"], 
                                                        local=sam_output["local"], 
                                                        orientation=sam_output["orientation"], 
                                                        count=1,
                                                        mapQ=sam_output["map_quality"])
                else: 
                    insertion_count[key].count += 1
                    insertion_count[key].mapQ += sam_output["map_quality"]
                
                # barcode added to the read name when trimming (none when empty: reads trimmed by earlier versions)
                bar = sam[0].split(":BC:")[1] if variables["barcodes"] and ":BC:" in sam[0] else ""
                if bar:
                    insertion_count[key].barcode[bar] = insertion_count[key].barcode.get(bar, 0) + 1

    if not insertion_count:
        no_insertions_error(aligned_reads, flag_counts, paired_end, sum(ambiguous_count.values()), junction_clipped_reads)

    for key in insertion_count:
        insertion_count[key].mapQ = insertion_count[key].mapQ / insertion_count[key].count

    ambiguous_reads_writer(ambiguous_count)
    measured = measured_read_length(aligned_lengths)
    if measured:
        variables["min_mappable_measured"] = measured
        record_setting(variables["settings_path"], "min_mappable_measured", measured)

    annotations,contigs,sequences = annotation_ETL()

    colourful_errors("INFO","Annotating insertions.")

    if not annotations:
        colourful_errors("WARNING","Watch out, no genomic features were found. The annotation file is not being parsed correctly, or was not loaded - check paths.")

    final_compiled_insertions = dict(insertion_count)
    if variables["read_threshold"] > 0:
        final_compiled_insertions = dict_filter(final_compiled_insertions, variables["read_threshold"])

    intergenic_regions = inter_gene_annotater(annotations, contigs, variables["intergenic_margin"])
    final_compiled_insertions = insertion_annotator(annotations, intergenic_regions, final_compiled_insertions)

    if variables["barcodes"]:
        barcoded_insertions_final, insertions_barcoded_final = barcode_demultiplexer(final_compiled_insertions)

        barcoded_insertions_final.insert(0,["#Barcode"] + ["Barcode Reads"] +\
                                            ["Contig"] + ["position"] + ["Orientation"] + ["Total Reads in position"] + \
                                            ["Average MapQ"] + ["Gene Name"] + ["Gene Product"] + ["Gene Orientation"] + \
                                            ["Relative Position in Gene (0-1)"] + ["Sites with this barcode"])

        name = f"annotated_barcodes_{variables['name']}.csv"
        output_file_path = os.path.join(variables['directory'], name)
        csv_writer(output_file_path,barcoded_insertions_final)

        insertions_barcoded_final.insert(0,["#Contig"] + ["position"] + ["Orientation"] + ["Total Reads"] + \
                                            ["Average MapQ"] + ["Gene Name"] + ["Gene Product"] + ["Gene Orientation"] + \
                                            ["Relative Position in Gene (0-1)"] + ["Number of different barcodes in coordinate"] + \
                                            ["Total barcode Reads"] + ["Reads without barcode"] + ["Barcodes (barcode:read)"])
        name = f"barcoded_insertions_{variables['name']}.csv"
        output_file_path = os.path.join(variables['directory'], name)
        csv_writer(output_file_path,insertions_barcoded_final)

    q = plotter(insertion_count, f"Unique insertions_{variables['name']}", variables['directory'])
    reads = f"""\n    ####  \nALIGNMENT INFO\n    ####  \n\nTotal detected aligned reads: {aligned_reads}\nTotal quality passed reads: {aligned_valid_reads}\nQuality passing Vs. total aligned reads % ratio: {round(aligned_valid_reads/aligned_reads*100,2)}%\nReads rejected for clipping at the transposon junction: {junction_clipped_reads}\n"""
    total_insertions_count = f"Number of unique insertions in the library: {len(insertion_count)}\n"
    min_map, min_map_source = min_map_length(variables)
    mappable = uniquely_mappable_share(sequences, min_map)
    mappability = (f"Read length used to find uniquely mappable positions: {min_map}bp ({min_map_source})\n"
                   f"Genome that can be mapped uniquely with {min_map}bp reads: {mappable:.2%}\n")

    print(f"\n{Fore.YELLOW} -- Library statistics -- {Fore.RESET}\n")
    print(f"{Fore.GREEN} Total aligned reads: {Fore.RESET}{aligned_reads}")
    print(f"{Fore.GREEN} Total quality passed reads: {Fore.RESET}{aligned_valid_reads}")
    print(f"{Fore.GREEN} Quality passing Vs. total aligned reads % ratio: {Fore.RESET}{round(aligned_valid_reads/aligned_reads*100,2)}%")
    print(f"{Fore.GREEN} Reads rejected for clipping at the transposon junction: {Fore.RESET}{junction_clipped_reads}")
    print(f"{Fore.GREEN} Number of total unique insertions: {Fore.RESET}{len(insertion_count)}")
    print(f"{Fore.GREEN} Read length used to find uniquely mappable positions: {Fore.RESET}{min_map}bp ({min_map_source})")
    print(f"{Fore.GREEN} Genome % that can be mapped uniquely with {min_map}bp reads: {Fore.RESET}{mappable:.2%}")
    print(f"\n{Fore.YELLOW} ---- {Fore.RESET}\n")

    with open("{}/library_stats_{}.log".format(variables['directory'],variables['name']), "w+") as current:
        current.write(reads+q+total_insertions_count+mappability)

    # written last: all_insertions_NAME.csv marks this step as finished (a later run skips it and deletes
    # alignment.sam), so every other output of the step must already be there
    insertion_demultiplexer(final_compiled_insertions)

def no_insertions_error(aligned_reads, flag_counts, paired_end, rejected_quality, rejected_clipping):
    ''' Stops the run with an explanation when no read gave an insertion. '''
    if aligned_reads == 0:
        reason = (f"no read aligned to the genome (see {variables['directory']}/bowtie_align_log.log): check the "
                  f"transposon sequence (-T/--transposon), the read files and that the genome matches the reads.")
    else:
        common = sorted(flag_counts.items(), key=lambda item: -item[1])[:5]
        accepted = sum(n for flag, n in flag_counts.items() if transposon_read(flag, paired_end))
        reason = (f"{aligned_reads} reads aligned, but {accepted} of them are transposon reads "
                  f"({'primary alignments of read 1' if paired_end else 'primary alignments of single-end reads'}). "
                  f"Most common flags: {', '.join(f'{flag} ({n} reads)' for flag, n in common)}. "
                  f"Of the transposon reads, {rejected_quality} were rejected as multi-mapping or below --min-quality "
                  f"and {rejected_clipping} for clipping at the junction.")
    colourful_errors("FATAL", f"No insertions found: {reason}")
    sys.exit(1)


def uniquely_mappable_share(sequences, read_length):
    ''' Fraction of the genome positions where a read of read_length bp can be
    placed uniquely (see unique_read_windows). '''
    unique = unique_read_windows(sequences, read_length)
    return sum(int(u.sum()) for u in unique.values()) / max(1, sum(len(s) for s in sequences.values()))

def ambiguous_reads_writer(ambiguous_count):
    ''' Writes ambiguous_insertions_NAME.csv: reads rejected due to either
    multi-mapping or low MAPQ threshold, per junction position and orientation. '''
    rows = sorted(([contig, int(local), orientation, reads] for (contig, local, orientation), reads in ambiguous_count.items()),
                  key=lambda x: (x[0], x[1], x[2]))
    csv_writer(os.path.join(variables['directory'], f"ambiguous_insertions_{variables['name']}.csv"),
               [["#Contig", "position", "Orientation", "Reads"]] + rows)
    colourful_errors("INFO", f"Reads rejected as multi-mapping or low quality: {sum(ambiguous_count.values())}.")


def measured_read_length(aligned_lengths):
    ''' Read length for finding the uniquely mappable positions, measured from
    the reads: the 5th percentile of the aligned length (on the genome) of all
    transposon reads, so that 95% of the reads are at least that long and a
    position unique for this length is unique for them too.
    aligned_lengths: aligned length -> number of reads. None without reads. '''
    if not aligned_lengths:
        return None
    lengths = np.array(sorted(aligned_lengths))
    cumulative = np.cumsum([aligned_lengths[length] for length in lengths])
    return int(lengths[np.searchsorted(cumulative, 0.05 * cumulative[-1])])

def annotation_ETL():
    ''' Returns the annotated features, the contig lengths and the contig
    sequences, from the annotation and the genome FASTA (the alignment reference). '''

    features, contig_lengths, sequences = load_features(variables["annotation"], variables["genome"])

    if not contig_lengths:
        colourful_errors("FATAL","No contig names and sizes were found in the annotation or fasta files. Please check the files.")
        sys.exit(1)

    return features, contig_lengths, sequences

def dict_filter(dictionary,read_cut):
    for key in list(dictionary):
        if dictionary[key].count <= read_cut:
            del dictionary[key]
    return dictionary

def barcode_demultiplexer(insertion_count):
    ''' Rows of annotated_barcodes (one per barcode and insertion, sorted by
    barcode, then by reads from most to fewest, so that all the insertions of a
    barcode are next to each other; barcodes of the usual length - the one with
    most reads - come first, those of other lengths after them, by length) and
    of barcoded_insertions (one per
    insertion, by contig and position; its barcodes listed from most to fewest
    reads). An insertion inside overlapping features is listed once, with the
    annotations of all of them joined (see Insertion.joined_annotation), so
    that every barcode read appears once. The last column of annotated_barcodes
    is the number of insertions (contig, position, orientation) where exactly
    the same barcode sequence was found, this one included. '''
    insertions2barcode,barcoded2insertions = [],[]
    sites_per_barcode = collections.Counter(bar for insertion in insertion_count.values() for bar in insertion.barcode)

    for key in insertion_count:
        insertion = insertion_count[key]
        by_reads = sorted(insertion.barcode.items(), key=lambda item: (-item[1], item[0]))
        barcodes = ''.join(f'{bar}:{read};' for bar,read in by_reads)
        reads = sum(insertion.barcode.values())
        name, product, gene_orient, relative_gene_pos = insertion.joined_annotation()
        for bar,read in insertion.barcode.items():
            barcoded2insertions.append([bar] + \
                                       [read] + \
                                       [insertion.contig] + \
                                       [insertion.local] + \
                                       [insertion.orientation] + \
                                       [insertion.count] + \
                                       [insertion.mapQ] + \
                                       [name] + \
                                       [product] + \
                                       [gene_orient] + \
                                       [relative_gene_pos] + \
                                       [sites_per_barcode[bar]])

        insertions2barcode.append([insertion.contig] + \
                          [insertion.local] + \
                          [insertion.orientation] + \
                          [insertion.count] + \
                          [insertion.mapQ] + \
                          [name] + \
                          [product] + \
                          [gene_orient] + \
                          [relative_gene_pos] + \
                          [len(insertion.barcode)] + \
                          [reads] + \
                          [insertion.count - reads] + \
                          [barcodes])

    reads_by_length = collections.Counter()
    for insertion in insertion_count.values():
        for bar, read in insertion.barcode.items():
            reads_by_length[len(bar)] += read
    usual = reads_by_length.most_common(1)[0][0] if reads_by_length else 0
    barcoded2insertions.sort(key=lambda x: (len(x[0]) != usual, len(x[0]), x[0], -x[1], x[2], int(x[3]), x[4]))
    insertions2barcode.sort(key=lambda x: (x[0], int(x[1]), x[2]))
    return barcoded2insertions,insertions2barcode

def insertion_annotator(annotations, intergenic_regions, insertion_count):
    ''' Tags each insertion with every annotated feature containing it, so an
    insertion inside overlapping genes counts for each of them. Insertions in no
    gene are tagged with the intergenic region containing them, if any. Uses
    sorted positions per contig, so the cost scales with genes + insertions. '''

    by_contig = {}
    for insertion in insertion_count.values():
        by_contig.setdefault(insertion.contig, []).append(insertion)
    position_index = {}
    for contig, contig_insertions in by_contig.items():
        contig_insertions.sort(key=lambda i: int(i.local))
        position_index[contig] = (np.array([int(i.local) for i in contig_insertions]), contig_insertions)

    def insertions_within(contig, start, end):
        if contig not in position_index:
            return []
        positions, contig_insertions = position_index[contig]
        return contig_insertions[np.searchsorted(positions, start, "left"):np.searchsorted(positions, end, "right")]

    for gene_info in annotations:
        start, end, orientation = gene_info["start"], gene_info["end"], gene_info["orientation"]
        size = gene_info["domain_size"] or 1

        for insertion in insertions_within(gene_info["contig"], start, end):
            relative_pos = (int(insertion.local) - start) / size
            insertion.annotations.append((gene_info["gene"], gene_info["product"], orientation,
                                          1 - relative_pos if orientation == "-" else relative_pos))

    # intergenic regions never overlap genes; insertions in a gene keep only their gene(s)
    for ir, (start, end, size, contig) in intergenic_regions.items():
        for insertion in insertions_within(contig, start, end):
            if not insertion.annotations:
                insertion.annotations.append((ir, None, None, (int(insertion.local) - start) / size))

    return insertion_count

def insertion_demultiplexer(dictionary):

    # sorted on the whole key, orientation included, so that the rows come out in the same order on every run
    # (bowtie2's threads write the alignments, and so fill the dictionary, in no fixed order)
    unique_insertions = sorted(dictionary.values(), key=lambda i: (i.contig, int(i.local), i.orientation))

    insertions = []
    for insertion in unique_insertions:
        # one row per feature containing the insertion (overlapping genes each get it)
        for name, product, gene_orient, relative_gene_pos in insertion.annotation_rows():
            insertions.append([insertion.contig] + \
                              [insertion.local] + \
                              [insertion.orientation] + \
                              [insertion.count] + \
                              [insertion.mapQ] + \
                              [name] + \
                              [product] + \
                              [gene_orient] + \
                              [relative_gene_pos])

    # bedgraph is 0-based, half-open: the 1-based position p spans [p-1, p)
    bedgraph = {"+": [], "-": []}
    for insertion in unique_insertions:
        bedgraph["+" if insertion.orientation == "+" else "-"].append(
            f"{insertion.contig}\t{int(insertion.local)-1}\t{insertion.local}\t{insertion.count}\n")

    insertions.insert(0, INSERTION_COLUMNS)

    output_file_path = os.path.join(variables['directory'], f"all_insertions_{variables['name']}.csv") #all the unique insertions
    csv_writer(output_file_path,insertions)

    for strand, name in (("+", "plus"), ("-", "minus")):
        with open(os.path.join(variables['directory'], f"all_insertions_{variables['name']}_bedgraph_{name}.bedgraph"), "w+") as current:
            current.writelines(bedgraph[strand])

if __name__ == "__main__":
    main(sys.argv[1])

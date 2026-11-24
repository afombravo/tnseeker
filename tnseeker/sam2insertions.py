import numpy as np
import os
from tnseeker.extras.helper_functions import colourful_errors,csv_writer,file_finder,variables_parser,load_features,inter_gene_annotater,bowtie2parser,reference_border
from matplotlib import pyplot as plt
from colorama import Fore
import sys

""" This script processes and analyzes sequencing data from a SAM (Sequence Alignment/Map) file. 
    The main purpose is to extract information about transposon insertions in a given genome 
    and generate statistics, including the read histogram, for further analysis.
"""

def main(argv):
    global variables
    variables = variables_parser(argv)
    variables['files'] = file_finder(variables['directory'], ['*.sam'])
    variables["read_threshold"] = variables["read_threshold"] == "True"
    variables["read_value"] = int(variables["read_value"]) if variables["read_threshold"] else 0
    variables["barcode"] = variables["barcode"] == "True"
    variables["MAPQ"] = int(variables["MAPQ"])
    variables['intergenic_size_cutoff'] = int(variables['intergenic_size_cutoff'])
    variables['cpus'] = int(variables['cpus'])

    extractor()

def plotter(insertion_count, naming, output_folder):
    
    reads = []
    for key in insertion_count:
        reads.append(insertion_count[key].count)

    log_reads = np.log10(reads)
    
    median = np.median(reads)
    average = int(np.average(reads))
    std = int(np.std(reads))
    
    statstics = f"Read distribution for {naming}:\n  Median: {median}\n  Average: {average}\n  Std: {std}\n"
    
    fig, ax1 = plt.subplots()  

    plt.hist(log_reads, weights=np.ones(len(log_reads)) / len(log_reads), bins = 30, color = "orange")

    plt.title('Read Histogram')
    plt.xlabel("Reads per insertion (log10)")
    plt.ylabel("Tn5 Insertion Frequency")

    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['bottom'].set_visible(True)
    ax1.spines['left'].set_visible(True)
    
    ax1.legend([naming], loc="upper right",prop={'size': 6.5})
    
    plt.savefig(output_folder + f"/read_distribution_{naming}.png", dpi=300)
    plt.close()
    
    return statstics

class Insertion():
    
    def __init__(self, contig=None, local=None, border=None, orientation=None,\
                 count=None,barcode=None,mapQ=0,read_id=None):

        self.contig = contig
        self.local = local
        self.orientation = orientation
        self.seq = border
        self.count = count
        self.mapQ = mapQ
        self.barcode = barcode or {}
        self.read_id = read_id
        # one (name, product, gene orientation, relative position) per feature containing the insertion
        self.annotations = []

    def annotation_rows(self):
        ''' Annotation columns for the output tables: one entry per feature
        containing the insertion (an insertion in overlapping genes is listed
        once per gene), or a single empty entry when it is in none. '''
        return self.annotations or [(None, None, None, None)]

def extractor():

    aligned_reads, aligned_valid_reads, junction_clipped_reads = 0, 0, 0
    insertion_count = {}

    # [forward, reverse] flags of the transposon read (read 1 in paired-end runs)
    flag_list = [0, 16]
    if variables['seq_type']=="PE":
        flag_list = [99, 83]
        
    sam_file = variables['files'][0]

    colourful_errors("INFO",
        "Parsing Bowtie alignments into an insertion matrix.")
    
    with open(sam_file) as current:
        for line in current:
            sam = line.split('\t')
            sam_output = bowtie2parser(sam,variables["MAPQ"],flag_list)
            
            if "aligned_reads" in sam_output:
                aligned_reads += 1

            if "junction_clipped" in sam_output:
                junction_clipped_reads += 1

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
                
                if variables['barcode']:
                    bar = None
                    if ":BC:" in sam[0]:
                        bar = sam[0].split(":BC:" )[1]
                    if bar != None:
                        if bar in insertion_count[key].barcode:
                            insertion_count[key].barcode[bar] += 1
                        else:
                            insertion_count[key].barcode[bar] = 1

    for key in insertion_count:
        insertion_count[key].mapQ = insertion_count[key].mapQ / insertion_count[key].count

    annotations,contigs,sequences = annotation_ETL()

    # junction dinucleotide from the reference (not the read), see reference_border
    missing_contigs = set()
    for insertion in insertion_count.values():
        if insertion.contig in sequences:
            insertion.seq = reference_border(sequences[insertion.contig], int(insertion.local), insertion.orientation)
        else:
            insertion.seq = ""
            missing_contigs.add(insertion.contig)
    if missing_contigs:
        colourful_errors("WARNING",
            f"No reference sequence for contig(s) {', '.join(sorted(missing_contigs))}; their insertions have no border sequence.")

    colourful_errors("INFO","Annotating insertions.")

    if not annotations:
        colourful_errors("WARNING","Watch out, no genomic features were found. The annotation file is not being parsed correctly, or was not loaded - check paths.")

    final_compiled_insertions = dict(insertion_count)
    if variables['read_threshold']:
        final_compiled_insertions = dict_filter(final_compiled_insertions, variables['read_value'])

    intergenic_regions = inter_gene_annotater(annotations, contigs, variables['intergenic_size_cutoff'])
    final_compiled_insertions = insertion_annotator(annotations, intergenic_regions, final_compiled_insertions)

    if variables['barcode']:
        barcoded_insertions_final = []
        insertions_barcoded_final = []
        barcoded2insertions,insertions2barcode = barcode_demultiplexer(final_compiled_insertions)

        for barcode in barcoded2insertions:
            barcoded_insertions_final.append(barcode)
        
        for insertion in insertions2barcode:
            insertions_barcoded_final.append(insertion)

        barcoded_insertions_final.sort(key=lambda x: (x[2], int(x[3])))
        barcoded_insertions_final.insert(0,["#Barcode"] + ["Barcode Reads"] +\
                                            ["Contig"] + ["position"] + ["Orientation"] + ["Total Reads in position"] + \
                                            ["Average MapQ"] + ["Gene Name"] + ["Gene Product"] + ["Gene Orientation"] + \
                                            ["Relative Position in Gene (0-1)"])
        
        name = f"annotated_barcodes_{variables['strain']}.csv"
        output_file_path = os.path.join(variables['directory'], name)
        csv_writer(output_file_path,barcoded_insertions_final)

        insertions_barcoded_final.sort(key=lambda x: (x[0], int(x[1])))
        insertions_barcoded_final.insert(0,["#Contig"] + ["position"] + ["Orientation"] + ["Total Reads"] + \
                                            ["Average MapQ"] + ["Gene Name"] + ["Gene Product"] + ["Gene Orientation"] + \
                                            ["Relative Position in Gene (0-1)"] + ["Number of different barcodes in coordinate"] + \
                                            ["Total barcode Reads"] + ["Barcodes (barcode:read)"])
        name = f"barcoded_insertions_{variables['strain']}.csv"
        output_file_path = os.path.join(variables['directory'], name)
        csv_writer(output_file_path,insertions_barcoded_final)

    insertion_demultiplexer(final_compiled_insertions)
        
    q = plotter(insertion_count, f"Unique insertions_{variables['strain']}", variables['directory'])
    reads = f"""\n    ####  \nALIGNMENT INFO\n    ####  \n\nTotal detected aligned reads: {aligned_reads}\nTotal quality passed reads: {aligned_valid_reads}\nQuality passing Vs. total aligned reads % ratio: {round(aligned_valid_reads/aligned_reads*100,2)}%\nReads rejected for clipping at the transposon junction: {junction_clipped_reads}\n"""
    total_insertions_count = f"Number of unique insertions in the library: {len(insertion_count)}\n"
    
    print(f"\n{Fore.YELLOW} -- Library statistics -- {Fore.RESET}\n")
    print(f"{Fore.GREEN} Total aligned reads: {Fore.RESET}{aligned_reads}")
    print(f"{Fore.GREEN} Total quality passed reads: {Fore.RESET}{aligned_valid_reads}")
    print(f"{Fore.GREEN} Quality passing Vs. total aligned reads % ratio: {Fore.RESET}{round(aligned_valid_reads/aligned_reads*100,2)}%")
    print(f"{Fore.GREEN} Reads rejected for clipping at the transposon junction: {Fore.RESET}{junction_clipped_reads}")
    print(f"{Fore.GREEN} Number of total unique insertions: {Fore.RESET}{len(insertion_count)}")
    print(f"\n{Fore.YELLOW} ---- {Fore.RESET}\n")
    
    with open("{}/library_stats_{}.log".format(variables['directory'],variables['strain']), "w+") as current:
        current.write(reads+q+total_insertions_count)

def annotation_ETL():
    ''' Returns the annotated features, the contig lengths and the contig sequences.
    The genome fasta (the alignment reference) takes precedence when available. '''

    fasta = variables.get('fasta')
    fasta = fasta if fasta and os.path.isfile(fasta) else None
    features, contig_lengths, sequences = load_features(variables['annotation_file'], fasta)

    if not contig_lengths:
        colourful_errors("FATAL","No contig names and sizes were found in the annotation or fasta files. Please check the files.")
        exit()

    return features, contig_lengths, sequences

def dict_filter(dictionary,read_cut):
    for key in list(dictionary):
        if dictionary[key].count <= read_cut:
            del dictionary[key]
    return dictionary

def barcode_demultiplexer(insertion_count):    
    insertions2barcode,barcoded2insertions = [],[]

    for key in insertion_count:
        insertion = insertion_count[key]
        barcodes = ''.join(f'{bar}:{read};' for bar,read in insertion.barcode.items())
        reads = sum(insertion.barcode.values())
        # one row per feature containing the insertion (overlapping genes each get it)
        for name, product, gene_orient, relative_gene_pos in insertion.annotation_rows():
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
                                           [relative_gene_pos])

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
                              [barcodes])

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

    unique_insertions = sorted(dictionary.values(), key=lambda i: (i.contig, int(i.local)))

    insertions = []
    for insertion in unique_insertions:
        # one row per feature containing the insertion (overlapping genes each get it)
        for name, product, gene_orient, relative_gene_pos in insertion.annotation_rows():
            insertions.append([insertion.contig] + \
                              [insertion.local] + \
                              [insertion.orientation] + \
                              [insertion.seq] + \
                              [insertion.count] + \
                              [insertion.mapQ] + \
                              [name] + \
                              [product] + \
                              [gene_orient] + \
                              [relative_gene_pos])

    # bedgraph is 0-based, half-open: the 1-based position p spans [p-1, p)
    bedgraph_plus,bedgraph_minus = "",""
    for insertion in unique_insertions:
        line = f"{insertion.contig}\t{int(insertion.local)-1}\t{insertion.local}\t{insertion.count}\n"
        if insertion.orientation == "+":
            bedgraph_plus += line
        else:
            bedgraph_minus += line

    insertions.insert(0,["#Contig"] + ["position"] + ["Orientation"] + \
                        ["Transposon chromosome Border Sequence"] + ["Read Counts"] + \
                        ["Average mapQ across reads"] + ["Gene Name"] + ["Gene Product"] + \
                        ["Gene Orientation"] + ["Relative Position in Gene (0-1)"])
    
    output_file_path = os.path.join(variables['directory'], f"all_insertions_{variables['strain']}.csv") #all the unique insertions
    csv_writer(output_file_path,insertions)

    #write the bedgraph file
    with open(os.path.join(variables['directory'], f"all_insertions_{variables['strain']}_bedgraph_plus.bedgraph"), "w+") as current:
        current.write(bedgraph_plus)
    with open(os.path.join(variables['directory'], f"all_insertions_{variables['strain']}_bedgraph_minus.bedgraph"), "w+") as current:
        current.write(bedgraph_minus)

if __name__ == "__main__":
    main(sys.argv[0])

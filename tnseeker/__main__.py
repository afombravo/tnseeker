import os
import sys
import shlex
import shutil
import subprocess
import time
from tnseeker import Essential_Finder,insertions2plots,outputs2html,reads_trimmer,sam2insertions
from tnseeker.extras.helper_functions import (cpu, colourful_errors, subprocess_cmd, file_finder, variables_parser,
                                              annotation_format, is_fasta, write_annotation_genome, genome_mismatches,
                                              MIN_MAP_DEFAULT, OPERON_GAP_DEFAULT)
import argparse
from colorama import Fore
import importlib.resources as resources
from importlib.metadata import version, PackageNotFoundError

''' Tnseeker is a pipeline for transposon insertion sequencing (Tn-Seq) analysis.
    It performs various operations such as read trimming, read
    alignment to a reference genome, random barcode extraction,
    essential gene extraction, and providing several library quality
    metrics and plots.

    AI (claude Opus 5.5) was brought in to the pipeline on November 2026.
    '''


def stop(message):
    ''' Stops the run with an explanation. '''
    colourful_errors("FATAL", message)
    sys.exit(1)


def output_folder():
    ''' The run's output folder: ./NAME (-n). A run never reuses an existing
    folder unless asked to: when ./NAME already holds files, a new run writes to
    ./NAME_<UNIX time> instead (with a warning), so that results made with other
    settings or versions are never mixed. --resume continues the run in ./NAME
    (its finished steps are skipped, see mapping_steps), and --essentiality-only
    analyses the insertions in ./NAME. '''
    folder = os.path.join(os.getcwd(), variables["name"])
    used = os.path.isdir(folder) and bool(os.listdir(folder))
    if variables["essentiality_only"]:
        insertions = os.path.join(folder, f"all_insertions_{variables['name']}.csv")
        if not os.path.isfile(insertions):
            stop(f"--essentiality-only analyses the insertions of an earlier run: {insertions} not found.")
    elif variables["resume"]:
        if not used:
            colourful_errors("INFO", f"Nothing to resume in {folder}: starting a new run there.")
    elif used:
        stamp = int(time.time())
        while os.path.exists(f"{folder}_{stamp}"):
            stamp += 1
        colourful_errors("WARNING",
            f"{folder} already exists: this run writes to a new folder, {folder}_{stamp}. "
            f"To continue a stopped run in {folder} instead, add --resume.")
        folder = f"{folder}_{stamp}"
    variables["directory"] = folder
    os.makedirs(folder, exist_ok=True)


def genome_files():
    ''' Checks the annotation (-a, GenBank or GFF3, recognised from the file)
    and the genome sequence. Without -g the sequence is taken from the
    annotation itself (GenBank, or GFF3 with a ##FASTA section) and written to
    indexes/NAME.fasta in the output folder, again only when the annotation is
    newer (so the bowtie2 index stays valid). A genome FASTA given with -g must
    match the annotation: same contig names and lengths. '''
    annotation = variables["annotation"]
    if not os.path.isfile(annotation):
        stop(f"Annotation file not found: {annotation}")
    variables["annotation_format"] = annotation_format(annotation)
    if variables["annotation_format"] is None:
        stop(f"{annotation} is neither a GenBank nor a GFF3 file (a GenBank file starts with a LOCUS line, "
             f"a GFF3 file with ##gff-version 3).")

    genome = variables["genome"]
    if genome is None:
        genome = os.path.join(variables["directory"], "indexes", f"{variables['name']}.fasta")
        if not os.path.isfile(genome) or os.path.getmtime(genome) < os.path.getmtime(annotation):
            os.makedirs(os.path.dirname(genome), exist_ok=True)
            if not write_annotation_genome(annotation, genome):
                stop(f"{annotation} holds no genome sequence: give the genome FASTA with -g/--genome.")
        variables["genome"] = genome
        return

    if not os.path.isfile(genome):
        stop(f"Genome file not found: {genome}")
    if not is_fasta(genome):
        stop(f"{genome} is not a FASTA file (it should start with a '>' header line).")
    problems = genome_mismatches(annotation, genome)
    if problems:
        stop(f"The annotation and the genome FASTA do not match: {'; '.join(problems[:5])}"
             f"{f' (and {len(problems) - 5} more)' if len(problems) > 5 else ''}.")


def sequencing_files_check():
    ''' Stops the run when a read folder (-r, and -2 for paired-end reads) has
    no .gz read file. Only needed when the reads are processed. '''
    folders = {"-r/--reads": variables["reads"]}
    if variables["paired_end"]:
        folders["-2/--reads-2"] = variables["reads_2"]
    for switch, folder in folders.items():
        if not file_finder(folder, ['*.gz']):
            stop(f"No .gz read files found in the {switch} folder ({folder}).")

# files written by bowtie2-build ("bt2l" instead of "bt2" for genomes over 4 Gbp)
BOWTIE2_INDEX_PARTS = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")


def bowtie_index_ready(prefix, fasta):
    ''' Whether a complete bowtie2 index of `fasta` exists at `prefix`: all its
    files are there and none is older than the genome fasta (otherwise it may
    belong to an earlier, different genome). '''
    for extension in ("bt2", "bt2l"):
        files = [f"{prefix}{part}.{extension}" for part in BOWTIE2_INDEX_PARTS]
        if all(os.path.isfile(file) for file in files):
            return min(os.path.getmtime(file) for file in files) >= os.path.getmtime(fasta)
    return False


def bowtie_index_maker():
    ''' Builds the bowtie2 index of the genome in <output folder>/indexes/,
    unless a complete, up-to-date one is there (see bowtie_index_ready): an
    interrupted or failed earlier build is built again. '''
    variables["index_dir"] = f"{variables['directory']}/indexes/"
    prefix = f"{variables['index_dir']}{variables['name']}"

    if bowtie_index_ready(prefix, variables['genome']):
        colourful_errors("INFO",
            f"Found the bowtie2 index in {variables['index_dir']}, skipping index building.")
        return
    os.makedirs(variables["index_dir"], exist_ok=True)
    subprocess_cmd(["bowtie2-build", variables['genome'], prefix])

def alignment_path():
    return os.path.join(variables["directory"], "alignment.sam")


def insertions_path():
    return os.path.join(variables["directory"], f"all_insertions_{variables['name']}.csv")


def bowtie_aligner_maker():
    ''' Aligns the processed reads into alignment.sam, then deletes the reads
    (unless --keep). '''
    sam = alignment_path()
    reads = variables["processed_reads"]
    inputs = ["-1", reads[0], "-2", reads[1]] if variables["paired_end"] else ["-U", reads[0]]
    # written under another name until complete: a stopped run never leaves an alignment taken as finished
    subprocess_cmd(["bowtie2", "--end-to-end",
                    "-x", f"{variables['index_dir']}{variables['name']}",
                    *inputs,
                    "-S", sam + ".part",
                    "--no-unal",
                    "--threads", str(variables['threads'])],
                   log_path=f"{variables['directory']}/bowtie_align_log.log")
    os.replace(sam + ".part", sam)

    if not variables["keep"]:
        for file in reads:
            os.remove(file)


def mapping_steps():
    ''' From the reads to the insertion table - genome index, read trimming,
    alignment, insertion mapping - then the overview plots. A step is skipped
    when its output, or the output of a later step, is in the output folder:
    outputs only get their final names once complete, and the intermediate files
    (trimmed reads, alignment.sam) are deleted as soon as the next step has used
    them (unless --keep). A run that stopped part-way so restarts after its last
    finished step, even when the files of the earlier steps are gone. '''
    insertions, sam = insertions_path(), alignment_path()
    if os.path.isfile(insertions):
        colourful_errors("INFO",
            f"Found {os.path.basename(insertions)}, skipping read trimming, alignment and insertion mapping.")
    else:
        if os.path.isfile(sam):
            colourful_errors("INFO", f"Found {sam}, skipping read trimming and alignment.")
        else:
            bowtie_index_maker()
            if variables["transposon"]:
                colourful_errors("INFO", "Getting that .fastq ready.")
                tn_trimmer()
            else:
                colourful_errors("INFO", "Compiling those .fastq files.")
                tn_compiler()  # single-end only: paired-end runs without -T stop in checked_arguments
            colourful_errors("INFO", "Aligning reads to the reference genome.")
            bowtie_aligner_maker()
        sam2insertions.main(variables["all_variables_path"])

    if not variables["keep"] and os.path.isfile(sam):
        os.remove(sam)
    insertions2plots.main(variables["all_variables_path"])


def processed_reads():
    ''' The read files given to the aligner: processed_reads_1.fastq, and
    processed_reads_2.fastq (the mates) for paired-end reads. '''
    numbers = (1, 2) if variables["paired_end"] else (1,)
    return [f'{variables["directory"]}/processed_reads_{number}.fastq' for number in numbers]


def tn_compiler():
    ''' Without -T (no trimming, single-end only): combines all .gz files of the
    read folder, as they are, into processed_reads_1.fastq. '''
    variables["processed_reads"] = processed_reads()

    combined_reads = variables["processed_reads"][0]
    if not os.path.isfile(combined_reads):
        sequencing_files_check()
        with open(combined_reads + ".part", "wb") as combined:  # renamed when complete, see bowtie_aligner_maker
            for file in file_finder(variables['reads'], ['*.gz']):
                with reads_trimmer.open_gz(file) as current:
                    shutil.copyfileobj(current, combined)
        os.replace(combined_reads + ".part", combined_reads)

def tn_trimmer():
    variables["processed_reads"] = processed_reads()
    if all(os.path.isfile(file) for file in variables["processed_reads"]):
        colourful_errors("INFO",
            f"Found {', '.join(variables['processed_reads'])}, skipping trimming.")
    else:
        sequencing_files_check()
        reads_trimmer.main(variables["all_variables_path"])

# folder (in the current directory) that receives the example output of --test
TEST_RUN_FOLDER = "tnseeker_example"


def program_works(program):
    ''' True when `program -h` runs successfully. '''
    try:
        return subprocess.run([program, "-h"], capture_output=True, text=True).returncode == 0
    except OSError:  # not installed / not on the PATH
        return False


def test_functionalities():
    ''' --test: checks that the programs tnseeker relies on work, then runs the
    whole pipeline on the small bundled test library. Its results are kept in
    ./tnseeker_example/test/ (a new numbered folder if that one exists, so an
    earlier test run is never overwritten) as an example of tnseeker's output.
    Exits with status 1 when something does not work. '''

    missing = []
    for program, purpose in (("bowtie2", "read alignment"), ("tblastn", "finding the reference essential genes")):
        if program_works(program):
            colourful_errors("INFO", f"{program} ({purpose}) is working.")
        else:
            colourful_errors("FATAL",
                f"{program} ({purpose}) is not working. Check that it is installed and on the PATH.")
            missing.append(program)
    if missing:
        stop("The test run was skipped: fix the programs above first.")

    run_folder, number = os.path.join(os.getcwd(), TEST_RUN_FOLDER), 1
    while os.path.exists(run_folder):
        number += 1
        run_folder = os.path.join(os.getcwd(), f"{TEST_RUN_FOLDER}_{number}")
    os.makedirs(run_folder)
    output_folder = os.path.join(run_folder, "test")

    colourful_errors("INFO",
        f"Running tnseeker on the bundled test library. Check {output_folder}. This may take several minutes.")
    data_dir = resources.files('tnseeker').joinpath('data/test/')
    result = subprocess.run([sys.executable, "-m", "tnseeker",
                             "-n", "test",
                             "-r", str(data_dir),
                             "-a", str(data_dir.joinpath("test.gb")),
                             "-g", str(data_dir.joinpath("test.fasta")),
                             "-T", "AGATGTGTATAAGAGACAG",
                             "--min-phred", "10",
                             "--min-quality", "40"], cwd=run_folder)  # default run: intermediate files are deleted

    # a run can stop on an error without a failing exit status, so check its results too
    expected = ["final_report.txt", "all_insertions_test.csv", "test_essential_features_final.csv"]
    absent = [name for name in expected if not os.path.isfile(os.path.join(output_folder, name))]
    if result.returncode != 0 or absent:
        stop(f"The test run did not finish (see the messages above){'; missing: ' + ', '.join(absent) if absent else ''}.")

    colourful_errors("INFO",
        f"All tests passed. The results of the test run are in {output_folder}. For a quick way to see what tnseeker "
        f"produces start with final_report.txt.")
    print("\n")


# Other packages run the tnseeker command (`tnseeker -n ... -r ... -a ... -T ... --no-essentiality`, with the mismatches,
# --min-phred, --min-quality, --intergenic-margin, -p, and -2 or -g when needed) and read ./NAME/all_insertions_NAME.csv: renaming one
# of these options or moving that file breaks them
def argument_parser():
    ''' The command-line arguments. Short single-letter switches for the inputs
    and the most used settings, long ones (whole words) for all. Long switches
    must be written in full: shortened ones (e.g. --trim for --trim-to) are
    rejected, so that adding a switch never changes what a command means. '''
    parser = argparse.ArgumentParser(prog="tnseeker", allow_abbrev=False,
        description="Transposon insertion sequencing (Tn-seq) analysis: from reads to insertions and gene essentiality.")

    required = parser.add_argument_group("required arguments")
    required.add_argument("-n", "--name", metavar="NAME", help="Name of the run: the output folder ./NAME and the prefix of the output files")
    required.add_argument("-a", "--annotation", metavar="FILE", help="Genome annotation file: GenBank or GFF3 (recognised from the file, whatever its extension)")
    required.add_argument("-r", "--reads", metavar="FOLDER", help="Folder with the .gz read files (all of them are combined); the read 1 files of paired-end data. Not needed with --essentiality-only")

    inputs = parser.add_argument_group("other inputs")
    inputs.add_argument("-g", "--genome", metavar="FILE", help="Genome sequence (FASTA file), with the contig names and lengths of the annotation. Needed when the annotation holds no sequence (most GFF3 files); by default the sequence of a GenBank file is used")
    inputs.add_argument("-2", "--reads-2", metavar="FOLDER", help="Folder with the .gz read 2 files of paired-end data (a different folder from --reads). Giving it makes the run paired-end")

    reads = parser.add_argument_group("transposon and reads")
    reads.add_argument("-T", "--transposon", metavar="SEQUENCE", help="Transposon end sequence at the start of the reads, directly before the genomic DNA (Tn5: AGATGTGTATAAGAGACAG). Reads without it are discarded and it is trimmed off before alignment. Without it, reads are aligned as they are (single-end only)")
    reads.add_argument("--transposon-mismatches", metavar="N", type=int, default=0, help="Mismatches allowed in the transposon sequence (default 0)")
    reads.add_argument("--trim-to", metavar="BP", type=int, help="Keep only this many bp after the transposon sequence for the alignment, e.g. 100. By default the whole read after the transposon is kept")
    reads.add_argument("--min-phred", metavar="PHRED", type=int, default=1, help="Minimal base quality (Phred score): a read is removed when any base of its trimmed part is below it (default 1)")
    reads.add_argument("--barcodes", action="store_true", help="Extract the barcode linked to each insertion. Needs --barcode-up and --barcode-down")
    reads.add_argument("--barcode-up", metavar="SEQUENCE", help="Sequence just before (upstream of) the barcode, e.g. ATC")
    reads.add_argument("--barcode-down", metavar="SEQUENCE", help="Sequence just after (downstream of) the barcode, e.g. CTA")
    reads.add_argument("--barcode-up-mismatches", metavar="N", type=int, default=0, help="Mismatches allowed in --barcode-up (default 0)")
    reads.add_argument("--barcode-down-mismatches", metavar="N", type=int, default=0, help="Mismatches allowed in --barcode-down (default 0)")
    reads.add_argument("--barcode-up-phred", metavar="PHRED", type=int, default=1, help="Minimal base quality (Phred score) of --barcode-up (default: no filtering)")
    reads.add_argument("--barcode-down-phred", metavar="PHRED", type=int, default=1, help="Minimal base quality (Phred score) of --barcode-down (default: no filtering)")

    mapping = parser.add_argument_group("mapping")
    mapping.add_argument("--min-quality", metavar="MAPQ", type=int, default=1, help="Minimal mapping quality (bowtie2 MAPQ) of a read (default 1). Reads with a second possible location are discarded whatever this value")
    mapping.add_argument("--read-threshold", metavar="READS", type=int, default=0, help="Remove insertions supported by this number of reads or fewer (default 0: keep all)")
    mapping.add_argument("--min-mappable", metavar="BP", type=int, help=f"Read length (bp, after trimming) used to find the genome positions where reads can be placed uniquely; positions where they cannot (repeats) are left out of the essentiality analysis. By default it is measured from the aligned reads (the length 95%% of them reach), or {MIN_MAP_DEFAULT} when it cannot be measured")

    essentiality = parser.add_argument_group("essentiality")
    essentiality.add_argument("--analysed-from", metavar="FRACTION", type=float, default=0.05, help="Fraction of every gene's length, from its start (5'), from which it is tested for essentiality (default 0.05: the first 5%% is ignored)")
    essentiality.add_argument("--analysed-to", metavar="FRACTION", type=float, default=0.95, help="Fraction of every gene's length, from its start (5'), up to which it is tested for essentiality (default 0.95: the last 5%% is ignored). Intergenic regions are always tested whole")
    essentiality.add_argument("--intergenic-margin", metavar="BP", type=int, default=0, help="Number of bp up- and downstream of every gene that are not counted as intergenic region (default 0)")
    essentiality.add_argument("--operon-gap", metavar="BP", type=int, default=OPERON_GAP_DEFAULT, help=f"Largest gap (bp) between a gene and the next gene on the same strand for the two to be treated as one operon, when the final table notes the neighbours of genes with insertions in one orientation and possible polar effects (default {OPERON_GAP_DEFAULT})")

    run = parser.add_argument_group("run")
    run.add_argument("-p", "--threads", metavar="N", type=int, help="Number of threads. By default all CPU cores but one")
    run.add_argument("--keep", action="store_true", help="Keep the intermediate files (trimmed reads, alignment). By default they are deleted")
    run.add_argument("--resume", action="store_true", help="Continue a stopped run in its output folder ./NAME: its finished steps are skipped and the others are run (settings that differ from those of the stopped run are reported). Without it, a run never reuses an existing folder: when ./NAME already holds files, the results go to a new folder, ./NAME_<UNIX time>")
    run.add_argument("--essentiality-only", action="store_true", help="Run only the essentiality analysis, on the all_insertions_NAME.csv file of an earlier run in ./NAME (the settings of its earlier steps stay recorded in its cmd_input.txt)")
    run.add_argument("--no-essentiality", action="store_true", help="Map the insertions without the essentiality analysis")
    run.add_argument("--test", action="store_true", help="Check that bowtie2 and tblastn work and run tnseeker on a small bundled library; its results are kept in ./tnseeker_example as an example output")
    return parser


def checked_arguments(parser, args):
    ''' Stops the run on missing or contradictory arguments. '''
    required = [("-n/--name", args.name), ("-a/--annotation", args.annotation)]
    if not args.essentiality_only:
        required.append(("-r/--reads", args.reads))
    missing = [switch for switch, value in required if value is None]
    if missing:
        parser.print_usage()
        stop(f"Missing required argument(s): {', '.join(missing)}.")

    if args.essentiality_only and args.no_essentiality:
        stop("--essentiality-only and --no-essentiality cannot be used together.")
    if args.reads_2 is not None and not args.essentiality_only:
        if args.transposon is None:
            stop("Paired-end reads need the transposon sequence (-T/--transposon): reads are only taken as already "
                 "trimmed (without -T) for single-end data.")
        if os.path.abspath(args.reads_2) == os.path.abspath(args.reads):
            stop("The read 2 files (-2/--reads-2) must be in a different folder from the read 1 files (-r/--reads).")
    if args.barcodes and (args.barcode_up is None or args.barcode_down is None):
        stop("--barcodes needs the sequences around the barcode: --barcode-up and --barcode-down.")
    for switch, sequence in (("-T/--transposon", args.transposon), ("--barcode-up", args.barcode_up),
                             ("--barcode-down", args.barcode_down)):
        if sequence is not None and (not sequence or set(sequence.upper()) - set("ACGTN")):
            stop(f"{switch} must be a DNA sequence (A, C, G, T or N), not {sequence!r}.")
    if not 0 <= args.analysed_from < args.analysed_to <= 1:
        stop("--analysed-from and --analysed-to must be fractions with 0 <= --analysed-from < --analysed-to <= 1.")
    if args.threads is not None and args.threads < 1:
        stop("-p/--threads must be at least 1.")


def input_parser():

    parser = argument_parser()
    args = parser.parse_args()

    print("\n")
    print(f"{Fore.RED} Welcome to{Fore.RESET}")
    print(f"{Fore.RED} ████████╗███╗   ██╗ {Fore.RESET}███████╗███████╗███████╗██╗  ██╗███████╗██████╗ ")
    print(f"{Fore.RED} ╚══██╔══╝████╗  ██║ {Fore.RESET}██╔════╝██╔════╝██╔════╝██║ ██╔╝██╔════╝██╔══██╗")
    print(f"{Fore.RED}    ██║   ██╔██╗ ██║ {Fore.RESET}███████╗█████╗  █████╗  █████╔╝ █████╗  ██████╔╝")
    print(f"{Fore.RED}    ██║   ██║╚██╗██║ {Fore.RESET}╚════██║██╔══╝  ██╔══╝  ██╔═██╗ ██╔══╝  ██╔══██╗")
    print(f"{Fore.RED}    ██║   ██║ ╚████║ {Fore.RESET}███████║███████╗███████╗██║  ██╗███████╗██║  ██║")
    print(f"{Fore.RED}    ╚═╝   ╚═╝  ╚═══╝ {Fore.RESET}╚══════╝╚══════╝╚══════╝╚═╝  ╚═╝╚══════╝╚═╝  ╚═╝")

    try:  # single source of truth: the version of the installed package (setup.py)
        variables["version"] = version("tnseeker")
    except PackageNotFoundError:
        variables["version"] = "unknown (not installed)"

    print(f"{Fore.RED}            Version: {Fore.RESET}{variables['version']}")
    print("\n")

    if args.test:
        test_functionalities()
        sys.exit(0)

    checked_arguments(parser, args)

    def path(value):
        return os.path.abspath(value) if value is not None else None

    # the settings keep the names of the switches (cmd_input.txt, read by every step)
    variables["name"] = args.name
    variables["annotation"] = path(args.annotation)
    variables["genome"] = path(args.genome)
    variables["reads"] = path(args.reads)
    variables["reads_2"] = path(args.reads_2)
    variables["paired_end"] = args.reads_2 is not None
    variables["transposon"] = args.transposon.upper() if args.transposon else None
    variables["transposon_mismatches"] = args.transposon_mismatches
    variables["trim_to"] = args.trim_to
    variables["min_phred"] = args.min_phred
    variables["barcodes"] = args.barcodes
    variables["barcode_up"] = args.barcode_up.upper() if args.barcode_up else None
    variables["barcode_down"] = args.barcode_down.upper() if args.barcode_down else None
    variables["barcode_up_mismatches"] = args.barcode_up_mismatches
    variables["barcode_down_mismatches"] = args.barcode_down_mismatches
    variables["barcode_up_phred"] = max(1, args.barcode_up_phred)
    variables["barcode_down_phred"] = max(1, args.barcode_down_phred)
    variables["min_quality"] = args.min_quality
    variables["read_threshold"] = args.read_threshold
    variables["min_mappable"] = args.min_mappable
    variables["analysed_from"] = args.analysed_from  # fractions of each gene's length, from its 5' end, that are analysed
    variables["analysed_to"] = args.analysed_to
    variables["intergenic_margin"] = args.intergenic_margin
    variables["operon_gap"] = args.operon_gap
    variables["threads"] = args.threads or cpu()
    variables["keep"] = args.keep
    variables["essentiality_only"] = args.essentiality_only
    variables["no_essentiality"] = args.no_essentiality
    variables["resume"] = args.resume
    variables["cmd_used"] = "tnseeker " + shlex.join(sys.argv[1:])  # as typed, so that it can be run again


def previous_min_mappable_measured(settings_path):
    ''' The read length measured by an earlier run in this output folder (its
    cmd_input.txt), kept for the new run: it describes the insertions still in
    the folder, and is measured again, and replaced, whenever the insertions are
    mapped again. None when there is none. '''
    if not os.path.isfile(settings_path):
        return None
    try:
        measured = variables_parser(settings_path).get("min_mappable_measured")
    except ValueError:  # not a settings file written by tnseeker
        return None
    return None if measured in (None, "None", "") else measured


def variables_initializer():

    global variables
    variables = {}
    input_parser()
    output_folder()
    genome_files()
    variables["all_variables_path"] = os.path.join(variables['directory'],"cmd_input.txt")

    measured = previous_min_mappable_measured(variables["all_variables_path"])
    if measured is not None:
        variables["min_mappable_measured"] = measured

    previous = earlier_settings(variables["all_variables_path"])
    record = variables
    if variables["essentiality_only"] and previous:
        record = essentiality_only_settings(previous)
    elif variables["resume"] and previous:
        changes = changed_settings(previous, variables)
        if changes:
            colourful_errors("WARNING",
                f"--resume: settings differ from those of the run in {variables['directory']} ({described(changes)}). "
                f"Its finished steps are kept as they are; the steps still to run use the new settings.")

    print(f"{Fore.YELLOW} -- Parameters -- {Fore.RESET}\n")
    with open(variables["all_variables_path"],'w+') as current:
        for key in record:
            current.write(f"{key} : {record[key]}\n")
            if key not in ("all_variables_path", "cmd_used", "essentiality_only_cmd_used"):
                print(f"{Fore.GREEN} {key}:{Fore.RESET} {record[key]}")
    print(f"\n{Fore.YELLOW} ---- {Fore.RESET}\n")


# settings left out when comparing a run with the earlier one in its folder: they do not change the results,
# or are derived from other settings or bookkeeping
NOT_COMPARED = {"directory", "all_variables_path", "cmd_used", "resume", "threads", "keep", "essentiality_only",
                "no_essentiality", "min_mappable_measured", "annotation_format", "paired_end",
                "essentiality_only_cmd_used", "essentiality_only_version"}
# settings of the essentiality step: with --essentiality-only only these are taken from the command (and recorded);
# the others in cmd_input.txt keep describing how the insertions in the folder were made
ESSENTIALITY_SETTINGS = ("annotation", "genome", "annotation_format", "analysed_from", "analysed_to",
                         "intergenic_margin", "operon_gap", "min_mappable", "threads", "essentiality_only",
                         "no_essentiality")


def earlier_settings(settings_path):
    ''' Settings of the earlier run in this output folder (its cmd_input.txt);
    {} when there is none. '''
    if not os.path.isfile(settings_path):
        return {}
    try:
        return variables_parser(settings_path)
    except ValueError:  # not a settings file written by tnseeker
        return {}


def changed_settings(previous, keys):
    ''' (setting, earlier value, value now) of the settings among `keys` that
    differ from the earlier run's (`previous`, as read from cmd_input.txt),
    the tnseeker version included. '''
    return [(key, previous.get(key, "not set"), str(variables[key])) for key in keys
            if key not in NOT_COMPARED and str(variables[key]) != previous.get(key, "not set")]


def described(changes):
    return ", ".join(f"{key if key == 'version' else '--' + key.replace('_', '-')} {old} -> {new}"
                     for key, old, new in changes)


def essentiality_only_settings(previous):
    ''' Settings recorded by --essentiality-only: those of the earlier run in the
    folder, which describe how its insertions were made, with the settings of
    the essentiality step (ESSENTIALITY_SETTINGS) and the folder taken from this
    run, and this run's command and version added. '''
    changes = changed_settings(previous, ESSENTIALITY_SETTINGS)
    if changes:
        colourful_errors("INFO", f"Essentiality settings changed from the earlier run: {described(changes)}.")
    record = dict(previous)
    record.update({key: variables[key] for key in ESSENTIALITY_SETTINGS + ("directory", "all_variables_path")})
    record["essentiality_only_cmd_used"] = variables["cmd_used"]
    record["essentiality_only_version"] = variables["version"]
    return record


def step_logs():
    ''' Logs of the pipeline steps appended to final_report.txt, in run order:
    (file name, line from which to copy; None: the whole log). '''
    return (("trimming_log.log", None),
            ("bowtie_align_log.log", b"reads; of these:"),  # bowtie2's summary, after any warnings
            (f"library_stats_{variables['name']}.log", None),
            ("Essentiality_stats.log", None))


def final_report_compiler():
    final_report_path = os.path.join(variables['directory'],"final_report.txt")

    for name, first_line in step_logs():
        log = os.path.join(variables["directory"], name)
        if not os.path.isfile(log):
            continue
        with open(log, "rb") as source, open(final_report_path, "ab+") as report:
            copying = first_line is None
            for line in source:
                copying = copying or first_line in line
                if copying:
                    report.write(line)
        os.remove(log)

def main():

    variables_initializer()

    if not variables["essentiality_only"]:
        mapping_steps()

    if not variables["no_essentiality"]:
        colourful_errors("INFO","Inferring essential genes.")
        Essential_Finder.main(variables["all_variables_path"])

    final_report_compiler()
    outputs2html.main(variables["all_variables_path"])

    colourful_errors("INFO","Analysis Finished.")

if __name__ == "__main__":
    main()

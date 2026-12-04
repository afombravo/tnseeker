<div align="center">

[![Active Development](https://img.shields.io/badge/Maintenance%20Level-Actively%20Developed-brightgreen.svg)](https://gist.github.com/cheerfulstoic/d107229326a01ff0f333a1d3476e068d)
![PyPI](https://img.shields.io/pypi/v/tnseeker.svg)
![Docker Image Version (latest by date)](https://img.shields.io/docker/v/afombravo/tnseeker/latest)
![Docker Pulls](https://img.shields.io/docker/pulls/afombravo/tnseeker)

</div>

# Tnseeker
Tnseeker is a pipeline for transposon insertion sequencing (Tn-Seq) analysis. Starting from raw sequencing reads, it:

1. trims the reads at the transposon sequence and, if present, extracts the barcodes linked to each insertion;
2. aligns the reads to the reference genome (bowtie2);
3. maps every transposon insertion to the annotated genes, and inferred intergenic regions (GenBank or GFF annotation);
4. infers which genes are essential.

Tnseeker sets its essentiality calling thresholds automatically from the data, using genes known to be essential across different bacteria as a reference, so little parameter tuning is needed. It works with any transposon (Tn5, Himar1, etc...) and automatically adapts to the inherent noise of tnseq.

Tnseeker is under active development. Please report bugs or unexpected behaviour on the [issue tracker](https://github.com/afombravo/tnseeker/issues).

**Contents:** [Quick start](#quick-start-using-containers) · [Installation](#installation) · [Preparing your input files](#preparing-your-input-files) · [Running tnseeker](#running-tnseeker) · [Choosing parameters](#choosing-parameters) · [Re-running and intermediate files](#re-running-and-intermediate-files) · [Arguments](#arguments) · [Troubleshooting](#troubleshooting) · [Run time](#run-time) · [License and citation](#license-and-citation)

---
## Quick start using containers
The tnseeker container includes everything it needs (bowtie2, BLAST+ and all Python packages). Run it with **Singularity / Apptainer**, the usual choice on HPC clusters, or with **Docker**, e.g. on a workstation. The steps are the same for both. With Apptainer, write `apptainer` instead of `singularity`.

**1. Get tnseeker**

Singularity (this writes `tnseeker_latest.sif` into the current folder):
```bash
singularity pull docker://afombravo/tnseeker:latest
```
Docker:
```bash
docker pull afombravo/tnseeker:latest
```

**2. Check that everything works.** This runs a small test dataset and takes a few minutes. It should end with `All tests passed.` The results of this test run are kept in a new `tnseeker_example/` folder in the current directory: a quick way to see what tnseeker produces.

Singularity:
```bash
singularity exec --bind "$PWD:/input_files:rw" --pwd /input_files tnseeker_latest.sif tnseeker --test
```
Docker:
```bash
docker run --rm -v "$PWD:/data" afombravo/tnseeker:latest tnseeker --test
```

**3. Put your files in one folder**, for example:
```
my_run/
├── BW25113.gb          annotation (GenBank, or GFF3)
├── BW25113.fasta       genome sequence (only needed when the annotation has no sequence, e.g. most GFF3 files)
└── reads/
    └── reads.fastq.gz  sequencing reads (gzipped)
```

**4. Run tnseeker on it.** Replace `/path/to/my_run` and the names; `-n` names the run, and `-T` is the transposon sequence at the start of your reads (see [Choosing parameters](#choosing-parameters)).

Singularity (give the full path to `tnseeker_latest.sif` if it is in another folder; on a cluster, put this command in your job script):
```bash
singularity exec --bind "/path/to/my_run:/input_files:rw" --pwd /input_files tnseeker_latest.sif \
  tnseeker -n BW25113 -r reads/ -a BW25113.gb -T AGATGTGTATAAGAGACAG -p 8
```
Docker:
```bash
docker run --rm -v "/path/to/my_run:/data" afombravo/tnseeker:latest \
  tnseeker -n BW25113 -r reads/ -a BW25113.gb -T AGATGTGTATAAGAGACAG -p 8
```

**5. Find your results** in a new folder named after the run: `my_run/BW25113/`.

---
## Installation
Tnseeker needs Python 3.10 or newer, bowtie2 and BLAST+. The Singularity and Docker images contain everything; with pip you install bowtie2 and BLAST+ yourself.

Tnseeker runs on Linux. Which way in to use on each system:

| System | How to run tnseeker |
|---|---|
| Linux (workstation or HPC cluster) | Singularity / Apptainer, Docker, or pip |
| Windows | Docker Desktop, or pip inside WSL2 (a Linux system within Windows) |
| macOS | Docker Desktop |

On Windows and macOS the container is the Linux system, so the Docker commands in this README work as written. A direct `pip install` on Windows or macOS is not supported.

### Singularity / Apptainer (HPC)
The most common way to run tnseeker, also on clusters where Docker is not available.
1. Install Singularity (or Apptainer), if your cluster does not provide it already (check with `singularity --version`, or `module avail`), for example with conda:
```bash
conda create -n singularity -c conda-forge singularity -y
conda activate singularity
```
2. Download the image. This writes `tnseeker_latest.sif` into the current directory:
```bash
singularity pull docker://afombravo/tnseeker:latest
```
3. Run tnseeker either in one command (as in the [Quick start](#quick-start-using-containers)), or in an interactive session with your data folder bound to `/input_files`. The `:rw` at the end is required so that tnseeker can write its results:
```bash
singularity shell --bind /path/to/your/data:/input_files:rw tnseeker_latest.sif
cd /input_files
tnseeker -n NAME -r reads/ -a ANNOTATION.gb -T TRANSPOSON_SEQUENCE -p 8
```
All files tnseeker needs (reads, annotation and genome) must be inside the bound folder.

To update to the latest version, run `singularity pull --force docker://afombravo/tnseeker:latest` again.

### Docker
```bash
docker pull afombravo/tnseeker:latest
```
Optionally give the image a shorter name:
```bash
docker tag afombravo/tnseeker:latest tnseeker
```
You can also build the image yourself from the `Dockerfile` in this repository:
```bash
docker build --no-cache -t tnseeker .
```
Run tnseeker either in one command (as in the [Quick start](#quick-start-using-containers)) or in an interactive session:
```bash
docker run -it -v "/path/to/your/data:/data" tnseeker
tnseeker -n NAME -r reads/ -a ANNOTATION.gb -T TRANSPOSON_SEQUENCE
```
All files tnseeker needs (reads, annotation and genome) must be inside the folder you mount with `-v`. Inside the container, that folder is `/data`, which is also where the command runs.

To update to the latest version, run `docker pull afombravo/tnseeker:latest` again.

### pip
Linux only (on Windows, inside WSL2). Install bowtie2 and BLAST+ so that they can be called from the terminal, for example on Debian/Ubuntu:
```bash
apt update
apt install bowtie2 ncbi-blast+
```
Then install tnseeker:
```bash
pip install tnseeker
```
Check the installation with `tnseeker --test`.

---
## Preparing your input files
Tnseeker needs three kinds of files:

| File | Given with | Notes |
| --- | --- | --- |
| Reads (`.fastq.gz`) | `-r`: the folder | Must be gzipped. **All `.gz` files in this folder are combined into one sample** (see below). |
| Annotation | `-a`: the file | GenBank or GFF3 (e.g. from NCBI, Prokka, Bakta or Ensembl), recognised from the file itself whatever its extension. GTF/GFF2 files are not supported; convert them to GFF3 first (e.g. with gffread or AGAT). An example GFF is included in this repository (`example_gff_annotation.gff`). |
| Genome (FASTA) | `-g`: the file | Needed when the annotation holds no sequence (most GFF3 files). A GenBank file, or a GFF3 file with a `##FASTA` section (e.g. from Prokka or Bakta), already contains the sequence; give `-g` only to use another FASTA of the same genome. |

- **Several read files are combined automatically:** tnseeker reads every `.gz` file in the `-r` folder and analyses them together as one sample. This is convenient for a library sequenced over several lanes or runs: just put all its read files in one folder. It also means that each folder should only contain the read files of one sample.
- **Contig names must match** between the FASTA headers and the annotation: the VERSION/accession of each GenBank record, or the first column of the GFF file. Tnseeker checks this at the start, together with the contig lengths, and stops if they differ.
- **Paired-end data:** put the read files whose reads start in the transposon (read 1) in the `-r` folder and the read 2 files in a *different* folder given with `-2`. Giving `-2` makes the run paired-end, which requires `-T`.

---
## Running tnseeker
### Test mode
Checks that bowtie2 and BLAST+ work and runs a small test dataset. It should end with `All tests passed.`
```bash
tnseeker --test
```
The results of the test run are kept in a new folder, `tnseeker_example/test/`, in the current directory (`tnseeker_example_2/`, etc. if it already exists). Browse it to see what tnseeker produces before running your own data.

### Single-end reads
```bash
tnseeker -n BW25113 -r reads/ -a BW25113.gb -T AGATGTGTATAAGAGACAG --min-phred 10 --min-quality 40 -p 8
```

### Paired-end reads
```bash
tnseeker -n BW25113 -r read1/ -2 read2/ -a BW25113.gff -g BW25113.fasta -T AGATGTGTATAAGAGACAG -p 8
```

### Barcoded libraries
For libraries where each insertion carries a barcode in the read, add `--barcodes` and the sequences flanking the barcode:
```bash
tnseeker -n NAME -r reads/ -a ANNOTATION.gff -g GENOME.fasta -T TRANSPOSON_SEQUENCE \
  --barcodes --barcode-up UPSTREAM_BARCODE_FLANK --barcode-down DOWNSTREAM_BARCODE_FLANK \
  --barcode-up-mismatches 3 --barcode-down-mismatches 3 \
  --min-phred 10 --min-quality 20 --intergenic-margin 100 -p 8
```

### Running only part of the pipeline
Tnseeker has two parts:
1. **Read processing:** trimming, alignment and mapping of the insertions to the annotation, producing `all_insertions_NAME.csv`. To run only this part, add `--no-essentiality`.
2. **Essentiality analysis** from `all_insertions_NAME.csv`. To run only this part, add `--essentiality-only` (`-r` is then not needed). The file must already be in the output folder (`<current directory>/NAME/`), where the analysis is then done. This is the quickest way to try different essentiality settings, for example `--analysed-from` and `--analysed-to`.

---
## Choosing parameters
Only `-n`, `-a` and `-r` are required (and `-g` for an annotation without sequence). These optional parameters are the ones most worth setting:

| Parameter | What to use |
| --- | --- |
| `-T`, `--transposon` | The transposon end sequence at the start of your reads, directly before the genomic DNA (about 15-20 bp). For example `AGATGTGTATAAGAGACAG` for Tn5 (upper or lower case). Reads without it are discarded and the sequence is trimmed off before alignment. Without `-T`, reads are aligned as they are (single-end only). |
| `--transposon-mismatches` | Mismatches allowed in the `-T` sequence. `0` (default) or `1` for lower-quality data. |
| `--min-phred` | Minimal base quality of the trimmed reads (the part kept after the transposon sequence), e.g. `10` to `20`. |
| `--min-quality` | Minimal mapping quality, e.g. `20` to `40`. Higher values are stricter about reads that could map to several places (see [Discarded reads](#discarded-reads) below). |
| `--analysed-from` / `--analysed-to` | Part of each gene tested for essentiality, as fractions of its length measured from the start (5'). Insertions near gene ends often do not disrupt the gene. By default the first and the last 5% are ignored (`--analysed-from 0.05 --analysed-to 0.95`). For example, `--analysed-from 0.1 --analysed-to 0.9` ignores the first and the last 10%, and `--analysed-from 0 --analysed-to 1` uses the whole gene. Intergenic regions are always tested whole. |
| `--intergenic-margin` | Number of bp next to each gene that are not counted as intergenic region, e.g. `100`. |
| `--read-threshold` | Removes insertions supported by this number of reads or fewer, e.g. `1` to remove insertions seen in a single read. |
| `--min-mappable` | Read length used to find repeated parts of the genome, where reads cannot be placed uniquely: these parts are left out of the essentiality analysis. Usually not needed: tnseeker measures it from your aligned reads (the length that 95% of them reach) and keeps it for later runs in the same folder (`--resume`, `--essentiality-only`); it uses 50 bp when it cannot measure it (e.g. for insertions mapped by an older version). Set it to override the measured value. |
| `-p`, `--threads` | Number of threads to use. |

### Discarded reads
Reads that bowtie2 can also align to a second location are always discarded. `--min-quality` also discards reads with a mapping quality below it. These are not only reads from repeated sequences: bowtie2 also gives a low mapping quality to a read with only one possible location when the read has several mismatches.

Discarded reads are not used for the essentiality analysis. They are counted for every gene and intergenic region in the `Ambiguous reads` column of the essentiality results, so that column includes both kinds of reads. Each read is counted where bowtie2 placed it; for a sequence present in several copies, bowtie2 picks one of the copies at random. Only the part of the feature that is analysed for essentiality (see `--analysed-from` / `--analysed-to`) is counted.

---
## Re-running and intermediate files
- **Output folder:** results are written to a folder named after `-n`, created **in the directory where you run the command** (`<current directory>/NAME/`). Run tnseeker from your data folder, as in the examples, to get the results next to your input files.
- **Every run starts from scratch.** A run never reuses the results of an earlier one: when `./NAME` already holds files, the new run writes to a new folder, `./NAME_<UNIX time>` (e.g. `./lib_1764512345`), and says so. Changed settings or a new version of tnseeker therefore never mix with earlier results. The output files keep the `NAME` prefix.
- **Stopped runs: `--resume`.** If a run stops part-way, e.g. at the time limit of a cluster job, run the same command again with `--resume`. It continues in `./NAME`: the finished steps are skipped and the others are run.

  | Step | Skipped when the output folder contains |
  | --- | --- |
  | Genome index | `indexes/`, `alignment.sam` or `all_insertions_NAME.csv` |
  | Read trimming | `processed_reads_1.fastq`, `alignment.sam` or `all_insertions_NAME.csv` |
  | Alignment | `alignment.sam` or `all_insertions_NAME.csv` |
  | Insertion mapping | `all_insertions_NAME.csv` |
  | Essentiality analysis | never skipped |

  A step is also skipped when a later one is finished, as its intermediate files may already be deleted (e.g. no reads are trimmed again when `alignment.sam` is there). The trimmed reads, `alignment.sam` and `all_insertions_NAME.csv` only get their final names once complete, so the step that was stopped is redone, and an incomplete genome index is built again. If the settings or the version of tnseeker differ from those of the stopped run, tnseeker warns and continues: the finished steps keep their results. Without an earlier run in `./NAME`, `--resume` starts a new run there.
- **Essentiality analysis only:** `--essentiality-only` works in `./NAME` itself: it analyses the insertions of the earlier run there again and replaces its essentiality results, e.g. to try other `--analysed-from` / `--analysed-to` values.
- **Intermediate files** (trimmed reads and `alignment.sam`) are deleted as soon as the next step has used them. Add `--keep` to keep them, e.g. to map the insertions again with other settings without aligning again: delete `all_insertions_NAME.csv`, then run with `--resume` and the new settings.
- **`final_report.txt`** is added to when a run continues in the same folder (`--resume`, `--essentiality-only`). Delete it first if you want a report of the new run only.

---
## Arguments
Run `tnseeker -h` to see all arguments.

| Flag | Required | Description |
| --- | --- | --- |
| `-n`, `--name` | yes | Name of the run: the output folder `./NAME` and the prefix of the output files. |
| `-a`, `--annotation` | yes | Annotation file: GenBank or GFF3, recognised from the file whatever its extension. |
| `-r`, `--reads` | yes (not with `--essentiality-only`) | Folder with the read files (`.fastq.gz`, all combined). For paired-end data: the read 1 files. |
| `-g`, `--genome` | annotation without sequence | Genome sequence (FASTA), with the contig names and lengths of the annotation. By default the sequence of a GenBank (or GFF3 with `##FASTA`) annotation is used. |
| `-2`, `--reads-2` | paired-end | Folder with the read 2 files (a different folder from `-r`). Giving it makes the run paired-end. |
| `-T`, `--transposon` | paired-end | Transposon end sequence at the start of the reads (e.g. `AGATGTGTATAAGAGACAG`). Used for trimming. Without it, no trimming is done and the reads are aligned as they are (single-end only). |
| `--transposon-mismatches` | | Mismatches allowed in the transposon sequence (default 0). |
| `--trim-to` | | Keep only this many bp after the transposon sequence (e.g. `100`) before aligning. By default the whole remaining read is used. |
| `--min-phred` | | Minimal Phred score: a read is removed when any base of its trimmed part (what is kept after the transposon sequence) is below it (default 1). |
| `--min-quality` | | Minimal bowtie2 mapping quality (MAPQ) of a read (default 1). Reads with a second possible location are discarded whatever this value; see [Discarded reads](#discarded-reads). |
| `--read-threshold` | | Removes insertions supported by this number of reads or fewer (default 0: keep all). |
| `--min-mappable` | | Read length (bp, after trimming) used to find the genome positions where reads can be placed uniquely; the others (repeats) are left out of the essentiality analysis (default: measured from the aligned reads, or 50 when it cannot be measured). |
| `--analysed-from` | | Fraction of every gene's length, from its start (5'), from which it is tested for essentiality, between 0 and 1 (default 0.05). E.g. `--analysed-from 0.1` ignores the first 10%. Intergenic regions are always tested whole. |
| `--analysed-to` | | Fraction of every gene's length, from its start (5'), up to which it is tested for essentiality, between 0 and 1 (default 0.95, i.e. the last 5% is ignored). E.g. `--analysed-to 0.9` ignores the last 10%. |
| `--intergenic-margin` | | Number of bp up- and downstream of every gene that are not counted as intergenic region (default 0). |
| `--operon-gap` | | Largest gap (bp) between a gene and the next gene on the same strand for the two to be treated as one operon (default 50). |
| `--barcodes` | | Extract barcodes linked to the insertions. Requires `--barcode-up` and `--barcode-down`. |
| `--barcode-up` | | Sequence directly upstream of the barcode (e.g. `--barcode-up ATC`). |
| `--barcode-down` | | Sequence directly downstream of the barcode (e.g. `--barcode-down CTA`). |
| `--barcode-up-mismatches` / `--barcode-down-mismatches` | | Mismatches allowed in `--barcode-up` / `--barcode-down` (default 0). |
| `--barcode-up-phred` / `--barcode-down-phred` | | Minimal Phred score of the `--barcode-up` / `--barcode-down` sequences; if a base is below it, the read is kept without a barcode (default 1). |
| `--no-essentiality` | | Run only the read processing, without the essentiality analysis. |
| `--essentiality-only` | | Run only the essentiality analysis, in `./NAME`. Needs `all_insertions_NAME.csv` there. |
| `--resume` | | Continue a stopped run in `./NAME`: its finished steps are skipped. Without it, an existing `./NAME` is never reused: the results go to `./NAME_<UNIX time>`. |
| `--keep` | | Keep the intermediate files (trimmed reads, alignment). By default they are deleted. |
| `-p`, `--threads` | | Number of threads (default: all CPU cores but one). |
| `--test` | | Test mode: checks the installation and runs a small test dataset; its results are kept in `tnseeker_example/` as an example output. |

---
## Troubleshooting
- **"unrecognized arguments" or "ambiguous option"**: an argument is misspelled or shortened. Run `tnseeker -h` for the argument names.
- **"Missing required argument(s)"**: one of the required arguments (`-n`, `-a`, `-r`) is missing.
- **"is neither a GenBank nor a GFF3 file"**: `-a` must be the annotation file itself (not its folder), in GenBank or GFF3 format.
- **"The annotation and the genome FASTA do not match"**: the FASTA given with `-g` has other contig names, or other contig lengths, than the annotation. Use the FASTA of the same genome assembly as the annotation, or leave out `-g` when the annotation holds the sequence.
- **"holds no genome sequence"**: the annotation (usually a GFF3 file) has no sequence; give the genome FASTA with `-g`.
- **"No .gz read files found"**: the read files must be gzipped (`.gz`) and directly inside the folder given with `-r` (and `-2`).
- **"Could not read ... the file may be damaged or truncated"**: one of the read files is incomplete, e.g. after an interrupted download or copy. Check it with `gzip -t FILE`, then copy it again or remove it from the read folder. The run stops so that it never continues with only part of the reads.
- **Few or no insertions mapped to genes**: check that the reads come from the genome of the annotation.
- **A changed parameter has no effect after `--resume`**: the finished steps keep their results (tnseeker warns about the changed settings). Run without `--resume` to start again in a new folder. See [Re-running and intermediate files](#re-running-and-intermediate-files).
- **`final_report.txt` contains several reports**: it is added to by `--resume` and `--essentiality-only` runs in the same folder. Delete it before re-running.
- **Singularity cannot see your files**: all input files must be inside the folder given with `--bind`, and the paths you give tnseeker are relative to `/input_files` inside the container.
- **Singularity cannot write the results**: add `:rw` to the end of the `--bind` path.
- **Docker cannot see your files**: all input files must be inside the folder mounted with `-v`, and the paths you give tnseeker are relative to `/data` inside the container.
- **Result files owned by root (Docker on Linux)**: add `--user "$(id -u):$(id -g)"` to the `docker run` command.
- **No reference essential genes found** (unusual organisms): tnseeker cannot choose its settings automatically, so it does not call features essential or non-essential. A warning is shown, and the significance level is left to you.

---
## Run time
As a rough guide, here is the bundled test library (`tnseeker --test`: *E. coli*, 219,737 single-end reads) on Linux with 11 threads (`-p 11`):

| Step | Time |
|---|---|
| Read processing (trimming, alignment and parsing the alignments) | about 4 seconds: roughly 20 microseconds per read, or 50,000 reads per second |
| Annotating the insertions | about 12 seconds |
| Essentiality analysis of the 152,637 insertions found | about 1.5 minutes |
| Whole run | under 2 minutes |

Read processing grows with the number of reads and shrinks with more threads. The essentiality analysis depends on the number of insertions and the size of the genome, not on the number of reads, so for small and medium libraries it takes most of the run.

---
## License and citation
Tnseeker is released under the MIT License (see `LICENSE`). If you use tnseeker in your work, please cite this repository: https://github.com/afombravo/tnseeker

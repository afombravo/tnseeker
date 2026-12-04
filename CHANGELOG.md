# Changelog

## 2.0.0

Tnseeker 2 is a rewrite of most of the pipeline. Commands written for 1.x need to be rewritten, and results
may differ from 1.x due to the corrections below: Reanalysis of your libraries is advised.

### Command line (breaking)
- All arguments have new names: single letters for the required inputs and major settings (`-n`, `-a`, `-r`, `-g`, `-2`, `-T`, `-p`), whole words for the remaining ones (`--min-phred`, `--min-quality`, etc ...). The arguments of 1.x are not accepted. See the Arguments section of the README, or `tnseeker -h`.
- The annotation (`-a`) and the genome sequence (`-g`) are given as files. GenBank or GFF3 is recognised from the file itself, and `-g` is only needed when the annotation holds no sequence.
- Giving the read 2 folder (`-2`) makes a run paired-end.
- By default the first and the last 5% of every gene are left out of the essentiality analysis (`--analysed-from 0.05 --analysed-to 0.95`). In 1.x the whole gene was used by default.
- The significance settings of the essentiality analysis are chosen by tnseeker and are no longer arguments. These are reported at the end.
- Relative gene orientation to transposon analysis is improved.
- Novel improved quality metrics and browsable output.
- New parameters: `--operon-gap`, `--min-mappable`, `--resume`.

### Running
- Every run starts from scratch. When `./NAME` already holds files, the new run writes to `./NAME_<UNIX time>` and says so; an earlier run is never reused silently.
- `--resume` continues a stopped run in `./NAME` and skips its finished steps.
- `--essentiality-only` repeats the essentiality analysis in `./NAME`; `--keep` keeps the trimmed reads and the bowtie2 alignment.
- `tnseeker --test` checks bowtie2 and BLAST+ by runing a bundled test library and keeping its results in `tnseeker_example/`.
- A damaged or truncated read file stops the run with a message naming the file.

### Corrections
- Paired-end reads: Some insertions were placed a read length away from their position.
- Reverse-strand reads with an insertion or deletion against the genome were placed 1 to 3 bp off.
- Ambiguous reads that bowtie2 can align to more than 1 location are now recognised and discarded (novel from 1.x). Repeated sequences are thus masked, and depend on read length resolution.
- Annotations are read with Biopython (GenBank) and BCBio-GFF (GFF3, including files with a `##FASTA` section). Gene coordinates were 1 bp early for GenBank files and now fixed. Genes spanning the origin, and nested genes are handled.
- Insertions inside overlapping genes are assigned to each of them, not just the first.

### Faster
- Read trimming runs in parallel blocks using 2FAST2Q. Assigning insertions to genes and the essentiality prediction pipeline are also many times faster. See "Run time" in the README.

### Installation
- Python 3.10 or newer. Tnseeker runs on Linux. For Windows and macOS, use the Docker image (see the README).
- Dependencies: `fast2q >= 3.0.1`, `bcbio-gff` and `isal` are new; `numba`, `seaborn`, `regex`, `multiprocess` and the backport packages are no longer needed.
- The Docker image is built from the same source as the PyPI package and tested before it is published, with a tag per version (`afombravo/tnseeker:2.0.0`) next to `latest`. It is also on `ghcr.io/afombravo/tnseeker`.

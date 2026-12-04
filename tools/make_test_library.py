"""
Makes the small read file used by `tnseeker --test` (tnseeker/data/test/test.fastq.gz)
from a full single-end library, so that the test run stays small but has enough
insertions for essentiality calls.

A random sample of reads mostly keeps the insertions with many reads (read counts
are very uneven), so a small random sample covers few insertions. Instead, this
script picks a random set of the library's unique insertions and keeps at least
one read of each, plus a random share of their other reads (so read counts keep
their uneven spread) and a random sample of all other reads of the library (so
the trimming and alignment statistics of the test run stay realistic). Reads are
written exactly as they came off the sequencer, so the test run trims them again.

Needs a finished tnseeker run of the full library made with --keep (which keeps
alignment.sam), the library's original .fastq.gz files, and tnseeker installed.
Single-end libraries only (that is what --test runs).

Usage:
    python make_test_library.py --sam RUN_FOLDER/alignment.sam --reads READS_FOLDER --out test.fastq.gz

Then replace tnseeker/data/test/test.fastq.gz with the new file (test.gb and
test.fasta must be the genome of that library) and check it with `tnseeker --test`.
The bundled file was made this way with the default settings (150,000 of the
library's 283,910 insertions, 219,737 reads).
"""
import argparse
import array
import gzip
import time

import numpy as np

from tnseeker.extras.helper_functions import bowtie2parser, file_finder
from tnseeker.reads_trimmer import open_gz


def transposon_reads(sam_path, mapq):
    ''' (read name, insertion) for every read that tnseeker counts towards an
    insertion, using tnseeker's own filters (flags, --min-quality, multi-mapping, clipping). '''
    with open(sam_path) as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            parsed = bowtie2parser(fields, mapq, paired_end=False)  # the bundled test library is single-end
            if "aligned_valid_reads" in parsed:
                name = fields[0].split(":BC:")[0]  # barcoded runs append the barcode to the read name
                yield name, (parsed["contig"], parsed["local"], parsed["orientation"])


def choose_reads(sam_path, mapq, n_insertions, n_reads, rng):
    ''' Reads to keep: one read of each of n_insertions random unique insertions,
    plus the same random share of the other reads of those insertions, so that
    about n_reads reads are kept in total. The alignment is read once; reads are
    remembered by a 64-bit hash of their name (enough to tell tens of millions
    of names apart; a collision at most adds one unrelated read). Returns
    (set of name hashes, insertions chosen, insertions available). '''
    insertion_ids, name_hashes, read_insertion = {}, array.array("q"), array.array("l")
    for name, insertion in transposon_reads(sam_path, mapq):
        name_hashes.append(hash(name))
        read_insertion.append(insertion_ids.setdefault(insertion, len(insertion_ids)))
    name_hashes = np.frombuffer(name_hashes, dtype=np.int64)
    read_insertion = np.frombuffer(read_insertion, dtype=np.dtype(f"i{read_insertion.itemsize}")).astype(np.int64)

    reads_per_insertion = np.bincount(read_insertion, minlength=len(insertion_ids))
    chosen = rng.choice(len(insertion_ids), size=min(n_insertions, len(insertion_ids)), replace=False)
    other_reads = int((reads_per_insertion[chosen] - 1).sum())
    share = min(1.0, max(0.0, (n_reads - len(chosen)) / other_reads)) if other_reads else 0.0
    quota = np.zeros(len(insertion_ids), dtype=np.int64)
    quota[chosen] = 1 + rng.binomial(reads_per_insertion[chosen] - 1, share)

    # rank the reads of every insertion in random order and keep the first `quota` of them
    order = np.lexsort((rng.random(len(read_insertion)), read_insertion))
    sorted_insertion = read_insertion[order]
    group_start = np.searchsorted(sorted_insertion, sorted_insertion, side="left")
    rank = np.arange(len(order)) - group_start
    kept = order[rank < quota[sorted_insertion]]
    return set(name_hashes[kept].tolist()), len(chosen), len(insertion_ids)


def write_reads(read_folder, name_hashes, n_other, out_path, rng):
    ''' Writes the chosen reads (by the hash of their name), in their original
    form, followed by a random sample (reservoir sampling) of n_other of the
    library's remaining reads. Returns (chosen reads written, other reads
    written, chosen reads not found). '''
    files = file_finder(read_folder, ['*.gz'])
    if not files:
        raise SystemExit(f"No .gz read files found in {read_folder}.")
    wanted, other, seen_other, written = set(name_hashes), [], 0, 0
    with gzip.open(out_path, "wb", compresslevel=9) as out:
        for path in files:
            print(f"  reading {path}", flush=True)
            with open_gz(path) as handle:
                for header in handle:
                    record = header + next(handle) + next(handle) + next(handle)
                    name_hash = hash(header[1:].split()[0].decode())
                    if name_hash in wanted:
                        out.write(record)
                        wanted.discard(name_hash)
                        written += 1
                        continue
                    seen_other += 1
                    if len(other) < n_other:
                        other.append(record)
                    else:
                        slot = int(rng.integers(seen_other))
                        if slot < n_other:
                            other[slot] = record
        out.writelines(other)
    return written, len(other), len(wanted)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sam", required=True, help="alignment.sam of a tnseeker run of the full library made with --keep")
    parser.add_argument("--reads", required=True, help="folder with the library's original .fastq.gz files (as given with -r)")
    parser.add_argument("--out", default="test.fastq.gz", help="output file (default test.fastq.gz)")
    parser.add_argument("--insertions", type=int, default=150_000, help="unique insertions to keep (default 150000)")
    parser.add_argument("--reads-total", type=int, default=200_000,
                        help="reads to keep for those insertions, at least one per insertion (default 200000)")
    parser.add_argument("--other-reads", type=int, default=20_000,
                        help="random other reads of the library to add, for realistic trimming and alignment statistics (default 20000)")
    parser.add_argument("--min-quality", type=int, default=40, help="minimal mapping quality, as --min-quality of tnseeker --test (default 40)")
    parser.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    start = time.perf_counter()
    print("Choosing insertions and reads from the alignment...", flush=True)
    names, chosen, available = choose_reads(args.sam, args.min_quality, args.insertions, args.reads_total, rng)
    print(f"  {chosen:,} of {available:,} unique insertions, {len(names):,} reads ({time.perf_counter() - start:.0f}s)", flush=True)

    print("Copying the reads from the original files...", flush=True)
    written, other, missing = write_reads(args.reads, names, args.other_reads, args.out, rng)
    print(f"  {written:,} chosen reads and {other:,} other reads written to {args.out} ({time.perf_counter() - start:.0f}s)")
    if missing:
        print(f"WARNING: {missing:,} chosen reads were not found in {args.reads}: are these the files of that run?")


if __name__ == "__main__":
    main()

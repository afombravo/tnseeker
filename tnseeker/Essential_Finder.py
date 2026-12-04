import statsmodels.stats.multitest
import os
import math
import numpy as np
from tnseeker.extras.helper_functions import colourful_errors,csv_writer,subprocess_cmd,variables_parser,load_features,inter_gene_annotater,unique_read_windows,MIN_MAP_DEFAULT,OPERON_GAP_DEFAULT,min_map_length
from scipy.stats import betabinom, nbinom, poisson
from scipy.special import expit, logit, logsumexp
from scipy.optimize import minimize
import multiprocessing
import matplotlib.pyplot as plt
import sys
import importlib.resources as resources
import pandas as pd
from pathlib import Path
from dataclasses import dataclass, field
from typing import Optional, Dict, List
import matplotlib
matplotlib.use('Agg')

"""
Disclaimer: 
    I am aware this script is messy and complex. 
    It was 6y in the making and changed a lot over time to accommodate endless 
    features, exceptions, and use cases. 
    I learnt Python by building this script. AND IT SHOWS!
    It's more of a patchwork than anything else at the moment.
    Please don't judge me too harshly.

"""

def inputs(argv):
    ''' Sets the global Variables instance from the run settings
    (cmd_input.txt, written by tnseeker's main module): output folder and run
    name, annotation and genome files, the analysed part of genes, the
    intergenic margin and operon gap, the read length for unique mapping,
    threads, the insertions file and the benchmark protein lists. '''

    global variables
    variables = Variables()
    variables_input = variables_parser(argv)
    variables.directory = variables_input["directory"]
    variables.name = variables_input["name"]
    variables.annotation_file = variables_input["annotation"]
    variables.genome_file = variables_input["genome"]
    variables.subdomain_length = [float(variables_input["analysed_from"]), float(variables_input["analysed_to"])]
    variables.ir_size_cutoff = int(variables_input["intergenic_margin"])
    variables.operon_gap = int(variables_input["operon_gap"])
    variables.output_name = variables.name + "_essential_features"
    variables.read_length, variables.read_length_source = min_map_length(variables_input)
    variables.cpus = int(variables_input["threads"])

    variables.insertion_file_path = os.path.join(variables.directory, f"all_insertions_{variables.name}.csv")
    if not os.path.isfile(variables.insertion_file_path):
        colourful_errors("FATAL",
            f"{variables.insertion_file_path} not found: map the insertions first (run without --essentiality-only).")
        sys.exit(1)

    variables.true_positives = resources.files('tnseeker').joinpath('data/true_positives.fasta')
    variables.true_negatives = resources.files('tnseeker').joinpath('data/true_negatives.fasta')

def output_writer(output_folder, name_folder, output_file):
    output_file_path = os.path.join(output_folder, name_folder + ".csv")
    csv_writer(output_file_path,output_file)

@dataclass
class Variables:
    """
    Run settings and genome-wide data shared by all steps (and, once, by the
    worker processes): the genome, the insertions, the insertion-rate tables and
    the parameters chosen on the benchmark genes.
    """

    directory: Optional[str] = None
    name: Optional[str] = None
    output_name: Optional[str] = None
    annotation_file: Optional[str] = None
    genome_file: Optional[str] = None
    # benchmark genes: fasta paths, then (after blast_maker) name -> Gene
    true_positives: Optional[Dict] = None
    true_negatives: Optional[Dict] = None
    insertion_file_path: Optional[str] = None
    cpus: int = 1
    # bp next to each feature left out of the intergenic regions (--intergenic-margin)
    ir_size_cutoff: int = 0
    # length of the longest annotated or benchmark gene (bp)
    biggest_gene: int = 0
    genome_seq: Dict = field(default_factory=dict)
    genome_length: int = 0
    total_insertions: Optional[int] = None
    # per contig, per position (0-based): 1 if a +/- oriented insertion was found there
    orientation_contig_plus: Dict = field(default_factory=dict)
    orientation_contig_neg: Dict = field(default_factory=dict)
    # per contig, per position (0-based): junction dinucleotide id read by a +/- insertion (see motif_tracks)
    motif_plus: Dict = field(default_factory=dict)
    motif_minus: Dict = field(default_factory=dict)
    # per contig: cumulative (over genome bins) insertion opportunities / insertion events per dinucleotide, shape (n_bins + 1, 16)
    motif_opportunity_bins: Dict = field(default_factory=dict)
    motif_insertion_bins: Dict = field(default_factory=dict)
    # read length deciding which positions can be mapped uniquely (see genome_loader, min_map_length)
    read_length: Optional[int] = None
    read_length_source: str = "default"
    # per contig: (sorted positions, cumulative read counts) of reads rejected as multi-mapping / low MAPQ; None if unknown
    ambiguous_reads: Optional[Dict] = None
    # library overdispersion of sub-domain insertion counts and share of always-empty sub-domains (see fit_dispersion)
    dispersion: float = 0.0
    empty_share: float = 0.0
    subdomain_length: List[float] = field(default_factory=lambda: [0, 1])
    # largest gap (bp) between a gene and the next one on the same strand for an operon (--operon-gap, see operon_partners)
    operon_gap: int = OPERON_GAP_DEFAULT
    # how the significance level of the calls was set (reported in Essentiality_stats.log)
    level_source: str = "chosen on benchmark genes"
    domain_iteration: List[int] = field(init=False, repr=False)
    best_genome_size: Optional[int] = None
    best_domain_size: Optional[int] = None
    bin_size: int = 10000

    def __post_init__(self):
        self.domain_iteration = self.fibonacci(1, 1, 50000, [])[1:]

    def fibonacci(self,a,b,n,result):
        c = a+b
        result.append(c)
        if c < n:
            self.fibonacci(b,c,n,result)
        return result

@dataclass
class Significant:
    """
    The test result of one stretch of a feature (a whole feature, or a run of
    sub-domains), as reported in the verbose table.

    Attributes:
        dom_insert: insertions observed in the stretch.
        expected: insertions expected in the stretch (see subdomain_expectations).
        pvalue: essentiality p-value (see essentials).
        dom_len: uniquely mappable length of the stretch in bp.
        domain_part: "whole gene" (the whole analysed part) or "start to end",
            relative to the analysed start (see stretch_span).
    """

    dom_insert: Optional[float] = None
    expected: Optional[float] = None
    pvalue: Optional[float] = None
    dom_len: Optional[int] = None
    domain_part: Optional[str] = None

@dataclass
class Gene:
    """
    One annotated feature (gene, intergenic region or benchmark gene): its
    coordinates, the sub-domains it is split into, the insertion counts of
    each sub-domain and the test results (significant: label -> Significant).
    start_trim / end_trim delimit the analysed part (see trimmed_bounds);
    domains holds the sub-domain boundaries (see domain_resizer).
    Terms: in the code, "sub-domain" (and "domain" in names such as
    best_domain_size) is one of the equal pieces of a feature (see
    domain_resizer), called a "gene segment" in the outputs; a tested run of sub-domains is a "stretch"
    (not a protein domain).
    """

    gene: Optional[str] = None
    start: Optional[int] = None
    end: Optional[int] = None
    start_trim: Optional[int] = None
    end_trim: Optional[int] = None
    orientation: Optional[str] = None
    domains: Optional[List[int]] = None
    identity: Optional[str] = None
    product: Optional[str] = None
    contig: Optional[str] = None
    # per sub-domain: insertions observed (all dinucleotides together)
    domain_insertions_total: Optional[np.ndarray] = None
    # per sub-domain: insertion opportunities per junction dinucleotide (both strands)
    domain_opportunities: Optional[List[np.ndarray]] = None
    # per sub-domain: observed insertion events per junction dinucleotide
    domain_observed: Optional[List[np.ndarray]] = None
    # per-dinucleotide insertion rate in the genome window around the feature
    local_rates: Optional[np.ndarray] = None
    # share of the analysed part's insertion opportunities (both strands) whose reads map uniquely
    mappable_fraction: Optional[float] = None
    # reads rejected as multi-mapping / low MAPQ with their junction in the analysed part (None if unknown)
    ambiguous_reads: Optional[int] = None
    subdomain_insert_orient_plus: Dict = field(default_factory=dict)
    subdomain_insert_orient_neg: Dict = field(default_factory=dict)
    significant: Dict = field(default_factory=dict)
    length: Optional[int] = field(init=False, repr=False)

    def __post_init__(self):
        self.length = (self.end - self.start + 1) if self.start is not None and self.end is not None else None

def blast_hits(path):
    ''' The best hit of each benchmark protein in a tblastn table (-outfmt 6),
    as a Gene spanning the aligned genome stretch. tblastn lists the hits of
    each query best first; the later ones are weaker matches elsewhere
    (paralogs) or fragments. See benchmark_genes for the genes they fall in. '''
    found = {}
    with open(path) as current:
        for line in current:
            fields = line.split("\t")
            if fields[0] in found:
                continue
            first, last = int(fields[8]), int(fields[9])
            orientation, start, end = ("-", last, first) if first > last else ("+", first, last)
            start_trim, end_trim = trimmed_bounds(start, end, orientation)
            found[fields[0]] = Gene(gene=fields[0], contig=fields[1], start=start, end=end,
                                    start_trim=start_trim, end_trim=end_trim, orientation=orientation)
    return found


def benchmark_genes(hits, features):
    ''' The annotated genes hit by benchmark proteins (see blast_hits): a hit
    belongs to the annotated feature it overlaps most, and each gene enters the
    benchmark once, with its own annotated coordinates (trimmed like every other
    feature), however many benchmark proteins hit it (the lists hold several
    versions of many proteins). Returns (gene ID -> Gene, number of hits that
    overlap no annotated feature, left out). '''
    by_contig = {}
    for feature in features:
        by_contig.setdefault(feature["contig"], []).append(feature)
    index = {contig: (np.array([f["start"] for f in contig_features]), np.array([f["end"] for f in contig_features]),
                      contig_features) for contig, contig_features in by_contig.items()}

    genes, outside = {}, 0
    for hit in hits.values():
        if hit.contig not in index:
            outside += 1
            continue
        starts, ends, contig_features = index[hit.contig]
        overlap = np.minimum(ends, hit.end) - np.maximum(starts, hit.start) + 1
        best = int(np.argmax(overlap))
        if overlap[best] <= 0:
            outside += 1
            continue
        feature = contig_features[best]
        if feature["ID"] not in genes:
            start_trim, end_trim = trimmed_bounds(feature["start"], feature["end"], feature["orientation"])
            genes[feature["ID"]] = Gene(gene=feature["ID"], contig=feature["contig"], start=feature["start"],
                                        end=feature["end"], start_trim=start_trim, end_trim=end_trim,
                                        orientation=feature["orientation"])
    return genes, outside


def benchmark_sets(essential_hits, non_essential_hits, features):
    ''' The known essential and usually non-essential benchmark genes (see
    benchmark_genes), each gene once. A gene hit by both lists is kept as
    known essential only: the known essential list is the stronger evidence
    (essential across databases), while the usually non-essential list only
    holds genes not reported essential; in another genome, a usually
    non-essential protein can also find its best hit in an essential paralog.
    Reports the numbers on screen.
    Returns (essential genes, non-essential genes), each gene ID -> Gene. '''
    essential, outside_essential = benchmark_genes(essential_hits, features)
    non_essential, outside_non_essential = benchmark_genes(non_essential_hits, features)
    in_both = essential.keys() & non_essential.keys()
    for gene in in_both:
        del non_essential[gene]

    notes = [f"{len(in_both)} usually non-essential also in the known essential list, kept there only" if in_both else "",
             f"{outside_essential + outside_non_essential} benchmark proteins match a genome stretch without an annotated "
             f"gene (e.g. small genes missing from the annotation), so they cannot be tested"
             if outside_essential + outside_non_essential else ""]
    notes = [note for note in notes if note]
    colourful_errors("INFO",
        f"Benchmark genes: {len(essential)} known essential, {len(non_essential)} usually non-essential"
        + (f" (left out: {'; '.join(notes)})" if notes else "") + ".")
    return essential, non_essential


def blast_maker(features):
    ''' Finds the benchmark genes: a BLAST database of the genome in
    blast_db/ of the output folder, searched with the known essential and
    usually non-essential protein lists (tblastn, see blast_hits and
    benchmark_sets). Returns the benchmark genes, gene ID -> Gene. '''

    def tblastn(file):
        out = f"{blast_db}/{database_name}_{Path(file).stem}.txt"
        subprocess_cmd(["tblastn", "-query", file, "-db", database, "-evalue", "0.00001", "-out", out, "-outfmt", "6"])
        return blast_hits(out)

    blast_db = f"{variables.directory}/blast_db"
    os.makedirs(blast_db, exist_ok=True)
    database_name = Path(variables.name).stem
    database = f"{blast_db}/{database_name}"
    subprocess_cmd(["makeblastdb", "-in", variables.genome_file, "-dbtype", "nucl", "-out", database])

    variables.true_positives, variables.true_negatives = benchmark_sets(
        tblastn(variables.true_positives), tblastn(variables.true_negatives), features)

    compiled_benchmark = {**variables.true_positives, **variables.true_negatives}
    for gene in compiled_benchmark:
        length = compiled_benchmark[gene].end-compiled_benchmark[gene].start
        if length > variables.biggest_gene:
            variables.biggest_gene = length
    
    return compiled_benchmark

def domain_resizer(domain_size, basket):
    ''' Splits the analysed part of every feature (positions start_trim to
    end_trim, inclusive) into the number of equal sub-domains whose length is
    closest to domain_size bp (at least one): no short remainder, whose few
    expected insertions would weaken the test of the whole feature (see
    scan_corrected_pvalue). gene.domains holds the boundaries [start_trim, ...,
    end_trim + 1]; sub-domain i covers the 1-based positions [domains[i],
    domains[i+1] - 1]. '''

    domain_size = max(1, int(domain_size))
    for gene in basket.values():
        length = gene.end_trim - gene.start_trim + 1
        parts = max(1, int(round(length / domain_size)))
        gene.domains = [gene.start_trim + int(round(i * length / parts)) for i in range(parts)] + [gene.end_trim + 1]
    return basket


def trimmed_bounds(start, end, orientation):
    ''' 1-based, inclusive bounds of the analysed part of a gene: the positions
    whose relative position from the gene's 5' end lies within
    [--analysed-from, --analysed-to]. The 5' end of a '-' strand gene is its end
    coordinate. Matches the "Relative Position in Gene" definition of
    sam2insertions. Intergenic regions are not trimmed (see basket_storage). '''

    size = end - start
    low, high = variables.subdomain_length
    if orientation == "-":
        trim_start, trim_end = end - size * high, end - size * low
    else:
        trim_start, trim_end = start + size * low, start + size * high
    trim_start, trim_end = math.ceil(trim_start - 1e-9), math.floor(trim_end + 1e-9)
    return trim_start, max(trim_start, trim_end)


# Category of every tested stretch (verbose table): what its test found, nothing more
DEPLETED = "Depleted"                    # fewer insertions than expected, q-value at most the significance level
NOT_DEPLETED = "Not depleted"
UNTESTABLE_LABEL = "Untestable (too few expected insertions)"  # no insertion, but could not be called even so
NOT_ASSAYABLE_LABEL = "Not assayable (repeated sequence)"       # no uniquely mappable position
# without benchmark genes no significance level is chosen: features are not called, the q-values are reported
NOT_CALLED_LABEL = "Not called (see q-value)"
# stretch categories by code (the value written to the essentiality bedgraphs)
STRETCH_CATEGORIES = (NOT_DEPLETED, DEPLETED, UNTESTABLE_LABEL, NOT_ASSAYABLE_LABEL, NOT_CALLED_LABEL)
# Call of every feature (final table): Essential when any of its stretches is depleted
ESSENTIAL, NON_ESSENTIAL = "Essential", "Non-Essential"
QVALUE_COLUMN = "Essentiality q-value (FDR adjusted)"

# Output tables, columns grouped by topic, Notes last. The final table has one row per feature; the
# verbose table one row per tested stretch, with all the final table's columns (same names, same
# values) and the stretch's own.
GENE_COLUMNS = ["Gene ID", "Gene Name", "Gene Orientation", "Contig", "Gene Start", "Gene End", "Gene Length",
                "Gene Product"]
ESSENTIALITY_COLUMNS = ["Total Number of insertions", "Essentiality", QVALUE_COLUMN]
# insertion orientation of genes (see orientation_selection): all values (verbose table), the final table's
ORIENTATION_COLUMNS = ["Insertions in sense orientation (share)", "Insertion orientation (relative to the gene)",
                       "Orientation selection probability", "Orientation selection q-value (FDR)"]
FINAL_ORIENTATION_COLUMNS = [ORIENTATION_COLUMNS[1], ORIENTATION_COLUMNS[3]]
NOTES_COLUMN = "Notes"
FINAL_COLUMNS = GENE_COLUMNS + ESSENTIALITY_COLUMNS + FINAL_ORIENTATION_COLUMNS + [NOTES_COLUMN]
STRETCH_START, STRETCH_END = "Stretch start (genome)", "Stretch end (genome)"
STRETCH_CODON_START, STRETCH_CODON_END = "Stretch start (bp from the start codon)", "Stretch end (bp from the start codon)"
STRETCH_LENGTH = "Stretch length (uniquely mappable bp)"
STRETCH_INSERTIONS, STRETCH_EXPECTED = "Stretch insertions", "Stretch expected insertions"
STRETCH_CATEGORY, STRETCH_PVALUE = "Stretch essentiality", "Stretch p-value"
STRETCH_QVALUE = "Stretch q-value (FDR adjusted)"
STRETCH_COLUMNS = [STRETCH_START, STRETCH_END, STRETCH_CODON_START, STRETCH_CODON_END, STRETCH_LENGTH,
                   STRETCH_INSERTIONS, STRETCH_EXPECTED, STRETCH_CATEGORY, STRETCH_PVALUE, STRETCH_QVALUE]
# per feature, verbose table only
MAPPABILITY_COLUMNS = ["Uniquely mappable fraction", "Ambiguous reads"]
VERBOSE_COLUMNS = (GENE_COLUMNS + MAPPABILITY_COLUMNS + STRETCH_COLUMNS + ESSENTIALITY_COLUMNS
                   + ORIENTATION_COLUMNS + [NOTES_COLUMN])


def not_assayable(mappable_fraction):
    ''' A feature cannot be assayed when none of its analysed positions can be
    mapped uniquely: every insertion there would give multi-mapping reads.
    Partially duplicated features are tested on their unique positions. '''
    return mappable_fraction is not None and mappable_fraction == 0



# junction dinucleotides are encoded as 4 * first + second base, bases ordered as below
MOTIF_BASES = "ATCG"
MOTIF_NAMES = [a + b for a in MOTIF_BASES for b in MOTIF_BASES]


def motif_tracks(sequence):
    ''' Junction dinucleotide id (0-15, -1 if not A/C/G/T) for every position of a
    contig, for both insertion orientations: the first two genome bases of a
    transposon read with its junction there (sam2insertions):
        plus[i]  : read by a '+' insertion at 1-based position i+1 = seq[i] seq[i+1]
        minus[i] : read by a '-' insertion at 1-based position i+1 = reverse
                   complement of seq[i-1] seq[i]
    Every position is thus one insertion opportunity per strand. Contig edges
    wrap around (circular). '''

    lookup = np.full(256, -1, dtype=np.int16)
    for code, base in enumerate(MOTIF_BASES):
        lookup[ord(base)] = code
    bases = lookup[np.frombuffer(sequence.upper().encode("ascii", "replace"), dtype=np.uint8)]
    complement = np.array([1, 0, 3, 2], dtype=np.int16)  # A<->T, C<->G in MOTIF_BASES order

    following, preceding = np.roll(bases, -1), np.roll(bases, 1)
    plus = np.where((bases >= 0) & (following >= 0), 4 * bases + following, -1)
    minus = np.where((bases >= 0) & (preceding >= 0),
                     4 * complement[np.clip(bases, 0, 3)] + complement[np.clip(preceding, 0, 3)], -1)
    return plus.astype(np.int8), minus.astype(np.int8)


def motif_counts(motifs):
    ''' Number of occurrences of each of the 16 dinucleotide ids (-1 ignored). '''
    return np.bincount(motifs[motifs >= 0].astype(np.intp), minlength=16)


def motif_bin_table(motifs, positions, n_bins):
    ''' Cumulative (over genome bins) counts of each dinucleotide id at the given
    0-based positions; shape (n_bins + 1, 16), first row zero. '''
    ids = motifs[positions].astype(np.int64)
    valid = ids >= 0
    flat = (positions[valid] // variables.bin_size) * 16 + ids[valid]
    table = np.bincount(flat, minlength=n_bins * 16).reshape(n_bins, 16)
    return np.vstack([np.zeros((1, 16), dtype=np.int64), np.cumsum(table, axis=0)])


def local_insertion_rates(contig, down, up):
    ''' Per-dinucleotide insertion rate in the 1-based window [down, up]: insertion
    events / insertion opportunities (both strands), pooled over all genome bins
    overlapping the window, including bins without insertions. A single contig is
    treated as circular; with several contigs the window is clipped to the contig.
    Dinucleotides absent from the window fall back to the contig-wide rate. '''

    length = len(variables.genome_seq[contig])
    bin_size = variables.bin_size
    insertions_cum = variables.motif_insertion_bins[contig]
    opportunities_cum = variables.motif_opportunity_bins[contig]
    n_bins = insertions_cum.shape[0] - 1

    if up - down + 1 >= length:
        spans = [(0, n_bins - 1)]
    elif len(variables.genome_seq) == 1:
        first, last = (down - 1) % length, (up - 1) % length
        if first <= last:
            spans = [(first // bin_size, last // bin_size)]
        elif first // bin_size > last // bin_size:
            spans = [(first // bin_size, n_bins - 1), (0, last // bin_size)]
        else:  # wrapped window covering (almost) every bin
            spans = [(0, n_bins - 1)]
    else:
        spans = [((max(down, 1) - 1) // bin_size, (min(up, length) - 1) // bin_size)]

    insertions = sum(insertions_cum[b1 + 1] - insertions_cum[b0] for b0, b1 in spans)
    opportunities = sum(opportunities_cum[b1 + 1] - opportunities_cum[b0] for b0, b1 in spans)
    contig_insertions, contig_opportunities = insertions_cum[-1], opportunities_cum[-1]

    with np.errstate(divide="ignore", invalid="ignore"):
        contig_rate = np.where(contig_opportunities > 0, contig_insertions / contig_opportunities, 0.0)
        return np.where(opportunities > 0, insertions / opportunities, contig_rate)


def depletion_pvalue(expected, observed, dispersion):
    ''' P(X <= observed) for the insertion count X of a stretch with mean `expected`.

    The expectation is the stretch's insertion opportunities times the local
    per-dinucleotide insertion rates. Its true rate is that expectation times a
    random factor with mean 1 and variance `dispersion`, shared by all its
    dinucleotides (local effects the model does not see: expression, DNA-binding
    proteins, fitness effects...), so X is negative binomial; dispersion 0 gives
    the Poisson limit of the per-opportunity binomial model. Vectorised over
    `expected`. '''
    expected = np.asarray(expected, dtype=float)
    if dispersion <= 1e-9:
        return poisson.cdf(observed, expected)
    size = 1.0 / dispersion
    return nbinom.cdf(observed, size, size / (size + expected))


def scan_corrected_pvalue(domain_expected, first, last, observed, dispersion):
    ''' Depletion p-value of the run of sub-domains first..last of a feature,
    corrected for the run having been found by searching the feature: summed over
    every placement of a run of the same number of sub-domains in the feature,
    each with its own expectation (Bonferroni bound of the scan statistic). A run
    covering the whole feature has a single placement and is not corrected. '''
    width = last - first + 1
    cumulative = np.concatenate([[0.0], np.cumsum(domain_expected)])
    placements = cumulative[width:] - cumulative[:len(domain_expected) - width + 1]
    return float(min(1.0, np.sum(depletion_pvalue(placements, observed, dispersion))))


def fit_dispersion(expected, observed):
    ''' Maximum-likelihood estimate of the overdispersion of sub-domain insertion
    counts: a zero-inflated negative binomial in which a share of sub-domains has
    no insertions whatever its expectation (essential regions) and the rest
    follows the model of depletion_pvalue. Returns (dispersion, empty_share);
    (0, 0) when there are too few sub-domains to estimate it. '''
    expected, observed = np.asarray(expected, dtype=float), np.asarray(observed, dtype=float)
    keep = expected > 0
    mu, x = expected[keep], observed[keep]
    if len(mu) < 50 or x.sum() == 0:
        return 0.0, 0.0

    def negative_log_likelihood(theta):
        dispersion, empty_share = np.exp(np.clip(theta[0], -12, 3)), expit(theta[1])
        size = 1.0 / dispersion
        log_pmf = nbinom.logpmf(x, size, size / (size + mu))
        likelihood = np.where(x == 0, np.log(empty_share + (1 - empty_share) * np.exp(log_pmf)),
                              np.log1p(-empty_share) + log_pmf)
        return -likelihood.sum()

    fits = [minimize(negative_log_likelihood, [np.log(start), -2.5], method="Nelder-Mead",
                     options={"xatol": 1e-3, "fatol": 1e-2, "maxiter": 400}) for start in (0.05, 0.5)]
    best = min(fits, key=lambda fit: fit.fun)
    return float(np.exp(np.clip(best.x[0], -12, 3))), float(expit(best.x[1]))


def domain_runs(insertions):
    ''' Maximal runs of consecutive sub-domains that all have, or all lack,
    insertions, as (first, last) indices. '''
    runs, first = [], 0
    for i in range(1, len(insertions) + 1):
        if i == len(insertions) or (insertions[i] == 0) != (insertions[first] == 0):
            runs.append((first, i - 1))
            first = i
    return runs


def subdomain_expectations(gene):
    ''' Expected insertions (opportunities x local per-dinucleotide rates) and
    observed insertions of each sub-domain of a feature. '''
    n = len(gene.domain_insertions_total)
    if n == 0:
        return np.zeros(0), np.zeros(0)
    opportunities = np.array(gene.domain_opportunities, dtype=float).reshape(n, 16)
    observed = np.array([np.sum(m) for m in gene.domain_observed], dtype=float)
    return opportunities @ np.asarray(gene.local_rates, dtype=float), observed


# genes enter the orientation fit with at least this many insertions in their analysed part;
# with fewer such genes than ORIENTATION_FIT_MIN_GENES the model is not fitted
ORIENTATION_FIT_MIN_INSERTIONS = 10
ORIENTATION_FIT_MIN_GENES = 50
# genes selected for one orientation: share of their insertions in that orientation, and its spread
SELECTED_SHARE, SELECTED_RHO = 0.98, 0.02
# FDR level used to count the orientation-selected genes in the essentiality report
ORIENTATION_REPORT_FDR = 0.1


def _betabinom_logpmf(k, n, mean, rho):
    scale = (1 - rho) / rho
    return betabinom.logpmf(k, n, mean * scale, (1 - mean) * scale)


def _orientation_components(model, codirectional, total):
    ''' Log of (share of genes of that kind x probability of each gene's
    sense count for a gene of that kind; sense: same orientation as the gene),
    rows: background genes, genes selected for sense insertions, genes selected
    for antisense insertions. model: (background sense share,
    background overdispersion, shares of the three kinds of genes). '''
    background_share, background_rho, weights = model
    return np.vstack([_betabinom_logpmf(codirectional, total, background_share, background_rho),
                      _betabinom_logpmf(codirectional, total, SELECTED_SHARE, SELECTED_RHO),
                      _betabinom_logpmf(codirectional, total, 1 - SELECTED_SHARE, SELECTED_RHO)]) \
        + np.log(weights)[:, None]


def fit_orientation(codirectional, total):
    ''' The library's insertion orientation model (a mixture), fitted on the
    genes with at least ORIENTATION_FIT_MIN_INSERTIONS insertions in their
    analysed part. Most genes are "background" genes: their insertions lean
    towards the gene's own orientation (sense; transposons are often tolerated
    better in sense orientation, e.g. when their outward-reading promoter keeps
    downstream genes expressed), each gene by its own amount (beta-binomial
    around a mean sense share, with overdispersion rho). A minority of genes is
    selected for one orientation: about SELECTED_SHARE of their insertions are
    sense (or antisense), as if the other orientation were not tolerated.
    codirectional / total: per gene, sense insertions and all insertions.
    Returns (background sense share, background rho, shares of background /
    sense-selected / antisense-selected genes), or None when too few genes
    qualify. '''
    fit = total >= ORIENTATION_FIT_MIN_INSERTIONS
    if fit.sum() < ORIENTATION_FIT_MIN_GENES:
        return None
    k, n = codirectional[fit], total[fit]

    def unpack(x):
        weights = np.array([1.0, np.exp(x[2]), np.exp(x[3])])
        return expit(x[0]), expit(x[1]), weights / weights.sum()

    def negative_log_likelihood(x):
        return -logsumexp(_orientation_components(unpack(x), k, n), axis=0).sum()

    start = [logit(np.clip(k.sum() / n.sum(), 0.05, 0.95)), logit(0.1), np.log(0.03), np.log(0.01)]
    best = minimize(negative_log_likelihood, start, method="Nelder-Mead",
                    options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-6})
    return unpack(best.x)


def gene_orientation_counts(basket):
    ''' Genes with insertions in their analysed part (intergenic regions have no
    orientation): (gene IDs, insertions in sense orientation, i.e. in the
    gene's own orientation, all insertions), the last two as arrays. '''
    ids, codirectional, total = [], [], []
    for key, gene in basket.items():
        if is_intergenic(key) or gene.orientation not in ("+", "-"):
            continue
        plus = sum(gene.subdomain_insert_orient_plus.values())
        n = plus + sum(gene.subdomain_insert_orient_neg.values())
        if n:
            ids.append(key)
            codirectional.append(plus if gene.orientation == "+" else n - plus)
            total.append(n)
    return ids, np.array(codirectional, dtype=int), np.array(total, dtype=int)


def orientation_selection(basket):
    ''' Per gene (intergenic regions have no orientation and are left out), from
    the insertions in its analysed part: the share in sense orientation,
    the probability that the gene is selected for one orientation (see
    fit_orientation: how likely its count is for a selected gene vs a
    background gene, weighted by how common each kind is), and a q-value: the
    expected share of background genes among all genes at least as likely to be
    selected (the mean of 1 - probability over them). Returns (gene ID ->
    (share, probability, q-value), with None for the last two when the model
    could not be fitted; the fitted model or None). '''
    ids, codirectional, total = gene_orientation_counts(basket)
    model = fit_orientation(codirectional, total) if len(total) else None
    if model is None:
        return {key: (c / n, None, None) for key, c, n in zip(ids, codirectional, total)}, None

    parts = _orientation_components(model, codirectional, total)
    background = np.exp(parts[0] - logsumexp(parts, axis=0))  # probability of being a background gene
    order = np.argsort(background, kind="stable")
    qvalues = np.empty(len(background))
    qvalues[order] = np.cumsum(background[order]) / np.arange(1, len(background) + 1)
    return {key: (c / n, 1 - b, q) for key, c, n, b, q in zip(ids, codirectional, total, background, qvalues)}, model


# genes with at least this many insertions enter the model-fit panel of the orientation plot
ORIENTATION_PLOT_MIN_INSERTIONS = 20


def orientation_plot(basket, selection, model):
    ''' Insertion orientation of genes (see orientation_selection), two panels:
    - each gene's share of sense insertions against its insertions,
      with the range expected for 95% of background genes (narrowing as
      insertions accumulate) and the genes selected for one orientation at
      ORIENTATION_REPORT_FDR highlighted;
    - for genes with at least ORIENTATION_PLOT_MIN_INSERTIONS insertions, the
      distribution of that share and the one the fitted model expects, with the
      part due to selected genes.
    Not drawn when the model could not be fitted. '''
    if model is None:
        return
    ids, codirectional, total = gene_orientation_counts(basket)
    share = codirectional / total
    selected = np.array([selection[key][2] <= ORIENTATION_REPORT_FDR for key in ids])
    background_share, background_rho, weights = model

    fig, (funnel, fit) = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [3, 2], "wspace": 0.28})
    # share of sense insertions of background genes: mean +/- 1.96 standard deviations (beta-binomial)
    grid = np.logspace(0, np.log10(max(total.max(), 2)), 200)
    spread = 1.96 * np.sqrt(background_share * (1 - background_share) * (background_rho + (1 - background_rho) / grid))
    funnel.fill_between(grid, np.clip(background_share - spread, 0, 1) * 100, np.clip(background_share + spread, 0, 1) * 100,
                        color="#0072B2", alpha=0.15, linewidth=0, label="Range of 95% of ordinary genes")
    funnel.axhline(background_share * 100, color="#0072B2", linewidth=1, linestyle="--",
                   label=f"Mean of ordinary genes ({background_share:.0%})")
    funnel.scatter(total[~selected], share[~selected] * 100, s=6, color="0.45", alpha=0.35, linewidths=0, label="Genes")
    funnel.scatter(total[selected], share[selected] * 100, s=16, color="#D55E00", linewidths=0,
                   label=f"Selected for one orientation (q ≤ {ORIENTATION_REPORT_FDR}, {selected.sum()} genes)")
    funnel.set_xscale("log")
    funnel.xaxis.set_major_formatter(plt.FuncFormatter(lambda value, _: f"{value:,.0f}"))
    funnel.set_ylim(-3, 103)
    funnel.set_xlabel("Insertions in the gene (log scale)")
    funnel.set_ylabel("Insertions in sense orientation (%)")
    funnel.set_title(f"Insertion orientation in genes ({variables.name})", size=10)
    funnel.legend(frameon=False, fontsize=7, loc="lower right")

    enough = total >= ORIENTATION_PLOT_MIN_INSERTIONS
    # bins centred on 0, 5, ..., 100%: common exact shares (1/2, 3/4, ...) fall in the middle of a bin, not on an edge
    edges = np.linspace(-0.025, 1.025, 22)
    expected_all, expected_selected = np.zeros(21), np.zeros(21)
    for k_n in np.unique(total[enough]):
        count = np.sum(total[enough] == k_n)
        k = np.arange(k_n + 1)
        parts = np.exp(_orientation_components(model, k, np.full(k_n + 1, k_n)))
        bins = np.rint(k / k_n * 20).astype(int)
        expected_all += count * np.bincount(bins, parts.sum(axis=0), minlength=21)
        expected_selected += count * np.bincount(bins, parts[1] + parts[2], minlength=21)
    observed = fit.hist(share[enough] * 100, bins=edges * 100, color="0.75", edgecolor="white", linewidth=0.5,
                        label=f"Genes with ≥ {ORIENTATION_PLOT_MIN_INSERTIONS} insertions ({enough.sum():,})")[0]
    fit.set_ylim(0, max(observed.max(), expected_all.max(), 1) * 1.4)  # room for the legend above the bars
    fit.stairs(expected_all, edges * 100, color="#0072B2", linewidth=1.5, label="Expected by the fitted model")
    fit.stairs(expected_selected, edges * 100, color="#D55E00", linewidth=1.5,
               label=f"of which selected genes ({weights[1] + weights[2]:.1%} of genes)")
    fit.set_xlim(-2.5, 102.5)
    fit.set_xlabel("Insertions in sense orientation (%)")
    fit.set_ylabel("Genes")
    fit.set_title("Model fit", size=10)
    fit.legend(frameon=False, fontsize=7, loc="upper left")
    for ax in (funnel, fit):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(os.path.join(variables.directory, f"{variables.output_name}_insertion_orientation.png"),
                dpi=300, bbox_inches="tight")
    plt.close(fig)


def orientation_summary(selection, model):
    ''' One-line description of the orientation model for the report. '''
    if model is None:
        return (f"not modelled (fewer than {ORIENTATION_FIT_MIN_GENES} genes with "
                f"{ORIENTATION_FIT_MIN_INSERTIONS} or more insertions)")
    background_share, background_rho, weights = model
    selected = sum(1 for _, _, q in selection.values() if q <= ORIENTATION_REPORT_FDR)
    return (f"background genes {background_share:.1%} in sense orientation (overdispersion {background_rho:.3f}); "
            f"genes selected for one orientation: {weights[1] + weights[2]:.1%} estimated, "
            f"{selected} at FDR {ORIENTATION_REPORT_FDR}")


def essentials(chunk, variables, dispersion=0.0):
    ''' Tests every feature for stretches with fewer insertions than expected.

    Features without any insertion in their analysed part are tested as a whole
    ("whole gene"). In the others, sub-domains are grouped into maximal runs that
    all have, or all lack, insertions; each run is tested with depletion_pvalue,
    corrected for the search within the feature (scan_corrected_pvalue). A run
    is labelled "whole gene" when it spans the whole analysed part, otherwise
    "start to end" relative to the start of the analysed part (see stretch_span).
    `dispersion` is the library's overdispersion (see fit_dispersion). '''

    for key, gene in chunk.items():
        gene.significant = {}  # clears results of previous iterations
        insertions = gene.domain_insertions_total
        bounds, start = gene.domains, gene.start_trim
        expected, observed = subdomain_expectations(gene)
        opportunities = np.array([np.sum(c) for c in gene.domain_opportunities])
        rates = np.asarray(gene.local_rates, dtype=float)
        valid_rates = bool(np.all(np.isfinite(rates)) and np.all((rates >= 0) & (rates <= 1)))
        if not valid_rates:
            colourful_errors("WARNING",
                f"Abnormal insertion density around {key}; it could not be evaluated.")

        whole_feature_empty = np.sum(insertions) == 0
        if whole_feature_empty:
            runs = [(0, len(insertions) - 1, "whole gene")]
        else:
            runs = [(first, last, "whole gene" if (first, last) == (0, len(insertions) - 1)
                     else f"{bounds[first] - start} to {bounds[last + 1] - start}")
                    for first, last in domain_runs(insertions)]

        for first, last, label in runs:
            part = slice(first, last + 1)
            significant = Significant()
            significant.dom_insert = int(observed[part].sum())
            significant.expected = float(expected[part].sum())
            # every analysed position offers one insertion opportunity per strand
            significant.dom_len = int(round(opportunities[part].sum() / 2))
            significant.domain_part = label
            if not valid_rates:
                significant.pvalue = 1.0
            elif whole_feature_empty:  # one test of the whole feature: nothing was searched
                significant.pvalue = float(depletion_pvalue(expected.sum(), 0, dispersion))
            else:
                significant.pvalue = scan_corrected_pvalue(expected, first, last, significant.dom_insert, dispersion)
            gene.significant[label] = significant
    return chunk


def stretch_categories(significant, pvalues, insertions, duplicated, bonferroni_levels, called=True):
    ''' Category code of every tested stretch (index in STRETCH_CATEGORIES):
    Depleted when significant; Untestable when not significant, without
    insertions and with a p-value that could not reach the Bonferroni level of
    its correction (`bonferroni_levels`): even no insertion at all could not
    have been called; Not depleted otherwise. Stretches of features without a
    uniquely mappable position (`duplicated`) are Not assayable. With `called`
    False (no significance level chosen) the others are Not called. '''
    code = {label: i for i, label in enumerate(STRETCH_CATEGORIES)}
    if not called:
        return np.where(duplicated, code[NOT_ASSAYABLE_LABEL], code[NOT_CALLED_LABEL])
    codes = np.where(significant, code[DEPLETED], code[NOT_DEPLETED])
    codes[~significant & (insertions == 0) & (pvalues >= bonferroni_levels)] = code[UNTESTABLE_LABEL]
    codes[duplicated] = code[NOT_ASSAYABLE_LABEL]
    return codes


def basket_storage(features):
    ''' The basket_storage function builds the gene basket from the annotated
    features (see load_features) and adds the intergenic regions.'''

    colourful_errors("INFO",
        "Parsing gene annotations.")

    basket = {}
    for gene_info in features:
        basket = gene_basket_maker(basket, gene_info)

    if len(basket) == 0:
        colourful_errors("FATAL",
            "Watch out, no genomic features were loaded. The annotation file is not being parsed correctly.")
        sys.exit(1)

    contigs = {}
    for contig in variables.genome_seq:
        contigs[contig] = len(variables.genome_seq[contig])

    intergenic_regions = inter_gene_annotater(features, contigs, variables.ir_size_cutoff)
    for ir, (start, end, _, contig) in intergenic_regions.items():
        # analysed whole: --analysed-from / --analysed-to leave out the ends of genes only
        basket[ir] = Gene(gene=ir, start=start, end=end, start_trim=start, end_trim=end, identity=ir, contig=contig)
    return basket


def gene_basket_maker(basket,gene_info):

    if gene_info["domain_size"] > variables.biggest_gene:
        variables.biggest_gene = gene_info["domain_size"]

    start_trim, end_trim = trimmed_bounds(gene_info["start"], gene_info["end"], gene_info["orientation"])
    basket[gene_info["ID"]] = Gene(gene=gene_info["gene"],
                                    start=gene_info["start"], 
                                    end=gene_info["end"], 
                                    orientation=gene_info["orientation"],
                                    identity=gene_info["ID"], 
                                    product=gene_info["product"], 
                                    contig=gene_info["contig"],
                                    start_trim=start_trim,
                                    end_trim=end_trim)
    return basket

def insertions_parser():
    ''' Loads every unique insertion (contig, position, orientation) into
    per-position orientation arrays and pre-computes, per genome bin, the
    insertion events per junction dinucleotide (the insertion-rate numerators).
    All insertions are used: trimming is applied per feature downstream, and
    the rate estimates cover every position of the genome. '''

    insertions_df = pd.read_csv(variables.insertion_file_path, dtype={"#Contig": str},
                                usecols=["#Contig", "position", "Orientation"])
    # an insertion inside overlapping genes has one row per gene; every insertion counts once
    insertions_df = insertions_df.drop_duplicates()

    unknown = sorted(set(insertions_df["#Contig"]) - set(variables.genome_seq))
    if unknown:
        colourful_errors("WARNING",
            f"Ignoring insertions on contig(s) missing from the genome: {', '.join(unknown)}")
        insertions_df = insertions_df[insertions_df["#Contig"].isin(variables.genome_seq)]

    variables.total_insertions = len(insertions_df)
    if variables.total_insertions == 0:
        colourful_errors("FATAL", "No insertions found in the insertions file.")
        sys.exit(1)

    colourful_errors("INFO",
            f"Total Insertions in library: {variables.total_insertions}")
    colourful_errors("INFO","Generating the insertion matrix.")

    grouped = dict(tuple(insertions_df.groupby("#Contig")))
    for contig, sequence in variables.genome_seq.items():
        length = len(sequence)
        n_bins = (length - 1) // variables.bin_size + 1
        contig_df = grouped.get(contig, insertions_df.iloc[0:0])
        positions = contig_df["position"].to_numpy(dtype=np.int64) - 1
        orientation = contig_df["Orientation"].to_numpy()
        valid = (positions >= 0) & (positions < length)
        plus_positions = positions[valid & (orientation == "+")]
        neg_positions = positions[valid & (orientation == "-")]

        variables.orientation_contig_plus[contig][plus_positions] = 1
        variables.orientation_contig_neg[contig][neg_positions] = 1

        variables.motif_insertion_bins[contig] = \
            motif_bin_table(variables.motif_plus[contig], plus_positions, n_bins) + \
            motif_bin_table(variables.motif_minus[contig], neg_positions, n_bins)

    # reads rejected as multi-mapping, written by sam2insertions (absent for older runs)
    ambiguous_path = os.path.join(variables.directory or "", f"ambiguous_insertions_{variables.name}.csv")
    variables.ambiguous_reads = None
    if os.path.isfile(ambiguous_path):
        variables.ambiguous_reads = {}
        ambiguous = pd.read_csv(ambiguous_path, dtype={"#Contig": str})
        for contig, contig_df in ambiguous.groupby("#Contig"):
            contig_df = contig_df.sort_values("position")
            variables.ambiguous_reads[contig] = (contig_df["position"].to_numpy(np.int64),
                                                 np.concatenate([[0], np.cumsum(contig_df["Reads"].to_numpy(np.int64))]))

def insertion_annotater(chunk, variables):
    ''' For every sub-domain of each feature (see domain_resizer), counts the
    insertion opportunities and the observed insertion events per junction
    dinucleotide (both strands, see motif_tracks) and the insertions in each
    orientation; also sets the feature's uniquely mappable fraction and its
    ambiguous (multi-mapping) reads. '''

    for gene in chunk.values():
        plus_track, minus_track = variables.motif_plus[gene.contig], variables.motif_minus[gene.contig]
        plus_insertions = variables.orientation_contig_plus[gene.contig]
        neg_insertions = variables.orientation_contig_neg[gene.contig]

        gene.subdomain_insert_orient_neg, gene.subdomain_insert_orient_plus = {}, {}  # clear past values
        opportunities, observed, insertions_total = [], [], []
        bounds = gene.domains

        for subdomain, next_boundary in zip(bounds[:-1], bounds[1:]):
            first, last = subdomain - 1, next_boundary - 1  # 0-based, half-open
            plus_motifs, minus_motifs = plus_track[first:last], minus_track[first:last]
            # positions that cannot be mapped uniquely (motif -1) are not insertion opportunities
            plus_hit = (plus_insertions[first:last] == 1) & (plus_motifs >= 0)
            neg_hit = (neg_insertions[first:last] == 1) & (minus_motifs >= 0)

            opportunities.append(motif_counts(plus_motifs) + motif_counts(minus_motifs))
            observed.append(motif_counts(plus_motifs[plus_hit]) + motif_counts(minus_motifs[neg_hit]))
            gene.subdomain_insert_orient_plus[subdomain] = int(plus_hit.sum())
            gene.subdomain_insert_orient_neg[subdomain] = int(neg_hit.sum())
            insertions_total.append(int(plus_hit.sum() + neg_hit.sum()))

        gene.domain_opportunities = opportunities
        gene.domain_observed = observed
        gene.domain_insertions_total = np.array(insertions_total, dtype=float)
        positions = bounds[-1] - bounds[0]
        gene.mappable_fraction = float(sum(c.sum() for c in opportunities) / (2 * positions)) if positions > 0 else None
        gene.ambiguous_reads = None
        if variables.ambiguous_reads is not None:
            gene.ambiguous_reads = 0
            if gene.contig in variables.ambiguous_reads:
                ambiguous_positions, cumulative = variables.ambiguous_reads[gene.contig]
                low = np.searchsorted(ambiguous_positions, bounds[0], "left")
                high = np.searchsorted(ambiguous_positions, bounds[-1] - 1, "right")
                gene.ambiguous_reads = int(cumulative[high] - cumulative[low])

    return chunk


# One process pool for the whole run. The genome-wide arrays in `variables` are
# sent once to each worker when the pool starts, instead of with every task.
_worker_pool = None
_worker_pool_variables = None
_worker_variables = None


def _initialise_worker(shared_variables):
    global _worker_variables
    _worker_variables = shared_variables


def worker_pool():
    ''' The shared process pool, (re)started when `variables` is a new object. '''
    global _worker_pool, _worker_pool_variables
    if _worker_pool is None or _worker_pool_variables is not variables:
        close_worker_pool()
        _worker_pool = multiprocessing.Pool(processes=variables.cpus, initializer=_initialise_worker,
                                            initargs=(variables,))
        _worker_pool_variables = variables
    return _worker_pool


def close_worker_pool():
    global _worker_pool, _worker_pool_variables
    if _worker_pool is not None:
        _worker_pool.close()
        _worker_pool.join()
    _worker_pool, _worker_pool_variables = None, None


def _annotate_chunk(chunk):
    return insertion_annotater(chunk, _worker_variables)


def _test_chunk(chunk, dispersion):
    return essentials(chunk, _worker_variables, dispersion)


def subdomain_counts(basket):
    ''' Expected and observed insertions of every sub-domain of every feature. '''
    counts = [subdomain_expectations(gene) for gene in basket.values()]
    if not counts:
        return np.zeros(0), np.zeros(0)
    return np.concatenate([e for e, _ in counts]), np.concatenate([o for _, o in counts])


def multi_annotater(basket):
    ''' Counts insertion opportunities and insertions in every sub-domain
    (insertion_annotater), estimates the library's overdispersion from the
    sub-domains of genes (fit_dispersion; intergenic regions are left out so that
    their definition, e.g. --intergenic-margin, does not change the tests of genes), then tests
    the features (essentials); both steps run in parallel, one block of features
    per worker. '''

    keys = list(basket)
    def blocks():
        return [c for c in ({k: basket[k] for k in keys[i::variables.cpus]} for i in range(variables.cpus)) if c]

    for subresult in worker_pool().map(_annotate_chunk, blocks()):
        basket.update(subresult)

    genes = {key: feature for key, feature in basket.items() if not is_intergenic(key)}
    expected, observed = subdomain_counts(genes or basket)
    variables.dispersion, variables.empty_share = fit_dispersion(expected, observed)
    colourful_errors("INFO",
        f"Insertion count overdispersion {variables.dispersion:.3f} (a stretch's insertion rate typically deviates "
        f"+/-{np.sqrt(variables.dispersion):.0%} from its expectation); always-empty segments: {variables.empty_share:.1%}")

    for subresult in worker_pool().starmap(_test_chunk, [(c, variables.dispersion) for c in blocks()]):
        basket.update(subresult)
    return basket


def benchmark_rates(names, pvalues_list, duplicated, level, essential_names, non_essential_names):
    ''' Sensitivity and false-positive rate on the benchmark genes when stretches
    are called significant by Benjamini-Hochberg at `level`. A benchmark essential
    gene counts as found when all its stretches are significant; a benchmark
    non-essential gene counts as called when any of its stretches is. Genes that
    cannot be assayed (`duplicated`, per stretch) are left out. 'Untestable'
    depends on the level, so it is scored like any non-significant stretch (a
    known essential gene left Untestable counts as missed; otherwise stricter
    levels would look free). Returns (level, (false-positive rate, sensitivity)). '''

    significant = statsmodels.stats.multitest.multipletests(pvalues_list, level, "fdr_bh")[0]
    essential, non_essential = set(essential_names), set(non_essential_names)
    essential -= {name for name, dup in zip(names, duplicated) if dup}
    non_essential -= {name for name, dup in zip(names, duplicated) if dup}

    seen_essential, missed_essential, seen_non_essential, called_non_essential = set(), set(), set(), set()
    for name, is_significant in zip(names, significant):
        if name in essential:
            seen_essential.add(name)
            if not is_significant:
                missed_essential.add(name)
        elif name in non_essential:
            seen_non_essential.add(name)
            if is_significant:
                called_non_essential.add(name)

    sensitivity = (len(seen_essential) - len(missed_essential)) / len(seen_essential) if seen_essential else 0
    false_positive_rate = len(called_non_essential) / len(seen_non_essential) if seen_non_essential else 0
    return level, (false_positive_rate, sensitivity)


def stretch_table(basket):
    ''' One entry per tested stretch, in basket order: the feature names, the
    p-values entering the multiple-testing correction (1 for features that
    cannot be assayed), and as arrays the stretches' own p-values, their
    insertions and whether their feature cannot be assayed (see not_assayable). '''
    names, corrected, pvalues, insertions, duplicated = [], [], [], [], []
    for gene in basket.values():
        not_mappable = not_assayable(gene.mappable_fraction)
        for result in gene.significant.values():
            names.append(gene.gene)
            corrected.append(1.0 if not_mappable else result.pvalue)
            pvalues.append(result.pvalue)
            insertions.append(result.dom_insert)
            duplicated.append(not_mappable)
    return (names, corrected, np.array(pvalues, dtype=float), np.array(insertions, dtype=float),
            np.array(duplicated, dtype=bool))


# Candidate significance levels (Benjamini-Hochberg FDR) for the benchmark (ROC)
# optimisation: 0.9 to 0.4 in steps of 0.1, then quarter-decade steps down to 1e-30,
# so the optimal level is found whatever the scale of the p-values (the
# overdispersion-aware p-values are far less extreme than binomial ones; the optimum
# often lies above 0.05). 1.0 is excluded: at that level every test is accepted.
SIGNIFICANCE_LEVELS = list(np.concatenate([np.linspace(0.9, 0.4, 6), np.logspace(-0.5, -30, 119)]))


def benchmark_curve(basket):
    ''' ROC curve of the benchmark genes: (level, (false-positive rate,
    sensitivity)) for every candidate significance level, from the most lenient
    to the strictest, computed in parallel. '''
    names, pvalues_list, _, _, duplicated = stretch_table(basket)
    essential, non_essential = list(variables.true_positives), list(variables.true_negatives)
    tasks = [(names, pvalues_list, duplicated, level, essential, non_essential) for level in SIGNIFICANCE_LEVELS]
    return sorted(worker_pool().starmap(benchmark_rates, tasks), key=lambda point: point[0], reverse=True)


# share of genes that could not be called essential even without any insertion,
# above which the essentiality report warns about low library saturation
LOW_SATURATION_SHARE = 0.25
# FDR level the saturation check refers to when no significance level was chosen
# (no benchmark genes): only used for that check, features are then not called
SATURATION_REFERENCE_FDR = 0.05


def saturation_report(basket, call_threshold, called=True):
    ''' Text for the top of the essentiality report: the share of annotated,
    assayable genes that could not be called essential even if their analysed
    part had no insertion at all (whole-gene test at the library's
    overdispersion vs the p-value accepted by the multiple-testing correction).
    Such genes are reported Untestable when they lack insertions. A warning
    is added when the share reaches LOW_SATURATION_SHARE. When features are not
    called (`called` False: no benchmark genes), the share refers to the
    p-value accepted at an FDR of SATURATION_REFERENCE_FDR. Also reports the
    median expected insertions per gene (what decides whether a gene can be
    called) and per kb of the tested part of genes (the library's insertion
    density, comparable between genomes whatever their gene lengths). '''

    expected, per_kb, underpowered = [], [], 0
    for key, gene in basket.items():
        if is_intergenic(key) or not_assayable(gene.mappable_fraction):
            continue
        mu = float(subdomain_expectations(gene)[0].sum())
        expected.append(mu)
        per_kb.append(mu / max(1, gene.end_trim - gene.start_trim + 1) * 1000)
        underpowered += float(depletion_pvalue(mu, 0, variables.dispersion)) > call_threshold
    if not expected:
        return ""

    share, median, median_per_kb = underpowered / len(expected), float(np.median(expected)), float(np.median(per_kb))
    outcome = "be called essential" if called else f"reach a q-value of {SATURATION_REFERENCE_FDR}"
    note = (f"Genes that could not {outcome} even without any insertion: {share:.1%} "
            f"({underpowered} of {len(expected)}); median expected insertions per gene: {median:.1f} "
            f"(per kb: {median_per_kb:.1f})\n")
    if share >= LOW_SATURATION_SHARE:
        consequence = (f"Such genes without insertions are reported as '{UNTESTABLE_LABEL}'. " if called else "")
        warning = (f"Low saturation library: {share:.0%} of genes could not {outcome} "
                   f"(median {median:.1f} expected insertions per gene, {median_per_kb:.1f} per kb, insertion count "
                   f"overdispersion {variables.dispersion:.2f}). {consequence}"
                   f"Deeper sequencing, or building a more saturated library is recommended.")
        colourful_errors("WARNING",
            warning)
        note = f"{warning}\n" + note
    return note


def is_intergenic(key):
    ''' Intergenic regions are named IR_... (see inter_gene_annotater). '''
    return key.startswith("IR_")


def fdr_by_feature_type(pvalues, intergenic, level):
    ''' Benjamini-Hochberg at `level`. The stretches of genes are corrected among
    genes only, so that how many intergenic regions are tested (which depends on
    --intergenic-margin, for example) does not change the calls of genes. The stretches of
    intergenic regions are corrected together with those of all features: on
    their own, the few depleted intergenic regions (e.g. inside essential operons)
    could hardly pass a correction over thousands of mostly short regions.
    Returns the per-stretch significance, the per-stretch q-value (Benjamini-
    Hochberg adjusted p-value of the same correction: a stretch is significant
    when its q-value is at most `level`), the per-stretch Bonferroni level of its
    correction (see stretch_categories), and per feature type the largest accepted
    p-value (the Bonferroni level when none was accepted), whether any was
    accepted and which features it was corrected among. '''
    pvalues, intergenic = np.asarray(pvalues, dtype=float), np.asarray(intergenic, dtype=bool)
    significant = np.zeros(len(pvalues), dtype=bool)
    qvalues = np.ones(len(pvalues))
    bonferroni_levels = np.zeros(len(pvalues))
    thresholds = {}
    corrections = (("genes", ~intergenic, ~intergenic, "genes"),
                   ("intergenic regions", intergenic, np.ones(len(pvalues), dtype=bool), "all features"))
    for group, rows, family, family_name in corrections:
        if not rows.any():
            continue
        accepted, adjusted, _, bonferroni = statsmodels.stats.multitest.multipletests(pvalues[family], level, "fdr_bh")
        accepted, adjusted = accepted[rows[family]], adjusted[rows[family]]  # the group's own stretches
        significant[rows], qvalues[rows], bonferroni_levels[rows] = accepted, adjusted, bonferroni
        thresholds[group] = (float(pvalues[rows][accepted].max()) if accepted.any() else float(bonferroni),
                             bool(accepted.any()), family_name)
    return significant, qvalues, bonferroni_levels, thresholds


def mappability_columns(feature):
    ''' "Uniquely mappable fraction" and "Ambiguous reads" output values. '''
    fraction = "N/A" if feature.mappable_fraction is None else round(feature.mappable_fraction, 4)
    ambiguous = "N/A" if feature.ambiguous_reads is None else feature.ambiguous_reads
    return [fraction, ambiguous]


def stretch_span(feature, region):
    ''' 1-based, inclusive genome positions of a tested stretch of a feature,
    from its label (see essentials): "whole gene" is the analysed part, "a to b"
    counts from the start of the analysed part (sub-domain boundaries, see
    domain_resizer). '''
    if region == "whole gene":
        return feature.start_trim, feature.end_trim
    first, last = (int(x) for x in region.split(" to "))
    return feature.start_trim + first, feature.start_trim + last - 1


def category_report(calls, partial, called):
    ''' Report lines with the number of features in each final call (genes and
    intergenic regions), with how many are Essential in part only (`partial`). '''
    intergenic = calls.index.map(is_intergenic).to_numpy(dtype=bool)
    if called:
        labels = (ESSENTIAL, NON_ESSENTIAL, UNTESTABLE_LABEL, NOT_ASSAYABLE_LABEL)
    else:
        labels = (NOT_CALLED_LABEL, NOT_ASSAYABLE_LABEL)
    descriptions = {ESSENTIAL: "called Essential", NON_ESSENTIAL: "called Non-Essential",
                    UNTESTABLE_LABEL: "untestable (too few expected insertions)",
                    NOT_ASSAYABLE_LABEL: f"not assayable (no uniquely mappable position with {variables.read_length}bp "
                                         f"reads, {variables.read_length_source})",
                    NOT_CALLED_LABEL: "not called (see their q-values)"}
    lines = ""
    for label in labels:
        rows = (calls == label).to_numpy()
        genes, regions = int((rows & ~intergenic).sum()), int((rows & intergenic).sum())
        extra = f"; Essential in part of the feature only: {partial}" if label == ESSENTIAL else ""
        lines += f"Features {descriptions[label]}: {genes + regions} ({genes} genes, {regions} intergenic regions){extra}\n"
    return lines


def start_codon_positions(feature, key, first, last):
    ''' Genome positions first..last of a gene counted from its start codon
    (position 1 = first base of the gene; strand-aware). "N/A" for intergenic
    regions, which have no start codon. '''
    if is_intergenic(key):
        return "N/A", "N/A"
    if feature.orientation == "-":
        return feature.end - last + 1, feature.end - first + 1
    return first - feature.start + 1, last - feature.start + 1


def final_compiler(optimal_basket, level):
    ''' Calls every tested stretch with Benjamini-Hochberg at the significance
    level `level` (genes among genes, intergenic regions among all features,
    see fdr_by_feature_type; categories see stretch_categories), writes the
    per-feature final table (gene_essentiality_compressor), the verbose table
    (one row per stretch: the final table's columns of its feature, its
    mappability, the stretch's coordinates, insertions, expected insertions,
    category, p- and q-value, and all the feature's orientation values; see
    VERBOSE_COLUMNS), the bedgraphs (one interval per stretch, valued with its
    category code) and the essentiality report (Essentiality_stats.log). With
    `level` None (no benchmark genes to choose it on) the stretches are not
    called: all but the not assayable ones are reported as NOT_CALLED_LABEL,
    with their q-values, so that the user chooses the level. '''

    called = level is not None
    orientation, orientation_model = orientation_selection(optimal_basket)
    _, corrected, pvalues, insertions, duplicated = stretch_table(optimal_basket)

    # one entry per stretch, in the order of stretch_table; q-values do not depend on the level
    intergenic = [is_intergenic(key) for key, feature in optimal_basket.items() for _ in feature.significant]
    significant, qvalues, bonferroni_levels, call_thresholds = fdr_by_feature_type(
        corrected, intergenic, level if called else SATURATION_REFERENCE_FDR)
    codes = stretch_categories(significant, pvalues, insertions, duplicated, bonferroni_levels, called)
    saturation_note = saturation_report(optimal_basket, call_thresholds["genes"][0] if "genes" in call_thresholds else 0.0,
                                        called)

    keys, stretch_rows = [], []
    bedgraph = {"+": [], "-": []}  # intergenic regions (no strand) go with the forward strand

    i = 0
    for key, current in optimal_basket.items():
        for result in current.significant.values():
            first, last = stretch_span(current, result.domain_part)
            # bedgraph: 0-based, half-open
            bedgraph["-" if current.orientation == "-" else "+"].append(
                f"{current.contig}\t{first - 1}\t{last}\t{codes[i]}\n")
            keys.append(key)
            stretch_rows.append([first, last, *start_codon_positions(current, key, first, last),
                                 int(result.dom_len), int(result.dom_insert),
                                 round(float(result.expected), 2)
                                 if result.expected is not None and np.isfinite(result.expected) else "N/A",
                                 STRETCH_CATEGORIES[codes[i]], float(result.pvalue),
                                 "N/A" if duplicated[i] else float(qvalues[i])])
            i += 1
    stretches = pd.DataFrame(stretch_rows, columns=STRETCH_COLUMNS)
    stretches.insert(0, "Gene ID", [str(key) for key in keys])

    notes_line, calls, partial, final_rows = gene_essentiality_compressor(
        optimal_basket, stretches, level, orientation, orientation_model)
    verbose = [VERBOSE_COLUMNS]
    for key, values in zip(keys, stretch_rows):
        share, probability, _ = orientation_values(orientation.get(key))
        row = {**dict(zip(FINAL_COLUMNS, final_rows[key])), **dict(zip(STRETCH_COLUMNS, values)),
               **dict(zip(MAPPABILITY_COLUMNS, mappability_columns(optimal_basket[key]))),
               ORIENTATION_COLUMNS[0]: share, ORIENTATION_COLUMNS[2]: probability}
        verbose.append([row[column] for column in VERBOSE_COLUMNS])
    output_writer(variables.directory, f"{variables.output_name}_verbose", verbose)
    for strand, name in (("+", "plus"), ("-", "minus")):
        with open(os.path.join(variables.directory, f"{variables.output_name}_bedgraph_{name}.bedgraph"), "w+") as current:
            current.writelines(bedgraph[strand])

    if called:
        level_lines = (
            f"Significance level (FDR) {variables.level_source}: {level:.3g}\n"
            + "".join(f"Largest p-value called significant ({group}, corrected among {family}): {threshold:.4g}"
                      f"{'' if any_accepted else ' (no stretch was significant)'}\n"
                      for group, (threshold, any_accepted, family) in call_thresholds.items()))
    else:
        level_lines = f"Significance level (FDR): none, {variables.level_source}\n"

    stats_file = (
        "\n    ####\nESSENTIALITY INFO\n    ####\n\n"
        f"{saturation_note}"
        f"Gene segment size: {variables.best_domain_size}bp\n"
        f"Normalization window (insertion rates around each feature): +/-{variables.best_genome_size}bp\n"
        f"{level_lines}"
        f"Insertion count overdispersion: {variables.dispersion:.4f} (always-empty segments: {variables.empty_share:.2%})\n"
        f"Insertion orientation in genes: {orientation_summary(orientation, orientation_model)}\n"
        f"Notes in the final table: {notes_line}\n"
        f"{category_report(calls, partial, called)}")
    with open(os.path.join(variables.directory, "Essentiality_stats.log"), "w+") as text_file:
        text_file.write(stats_file)

    orientation_plot(optimal_basket, orientation, orientation_model)


def genome_loader():
    ''' This function loads the genome sequence and stores it in a dictionary 
    named `genome_seq` under their respective contigs. It also initializes
    the per-position orientation arrays and pre-computes the junction
    dinucleotide tracks and insertion opportunities of each contig
    (see motif_tracks). The annotation and the genome FASTA (the alignment
    reference) are read with load_features. Returns the annotated features. '''

    features, contig_lengths, sequences = load_features(variables.annotation_file, variables.genome_file)

    missing = [contig for contig in contig_lengths if contig not in sequences]
    if missing:
        colourful_errors("FATAL",
            f"No sequence found for contig(s) {', '.join(missing)}. Check the genome FASTA.")
        sys.exit(1)

    variables.genome_seq = sequences
    variables.genome_length = 0
    for contig in variables.genome_seq:
        colourful_errors("INFO",f"Loaded contig {contig}")
        variables.genome_length += len(variables.genome_seq[contig])

    # positions whose reads cannot be placed uniquely can never yield an observed insertion
    variables.read_length = int(variables.read_length or MIN_MAP_DEFAULT)
    unique_windows = unique_read_windows(variables.genome_seq, variables.read_length)

    for contig, sequence in variables.genome_seq.items():
        contig_size = len(sequence)
        variables.orientation_contig_plus[contig] = np.zeros(contig_size, dtype=np.int8)
        variables.orientation_contig_neg[contig] = np.zeros(contig_size, dtype=np.int8)

        # insertion opportunities: every uniquely mappable position, once per strand, by junction dinucleotide
        plus, minus = motif_tracks(sequence)
        unique = unique_windows[contig]
        plus[~unique] = -1                                         # '+' read starts at the junction
        minus[~np.roll(unique, variables.read_length - 1)] = -1    # '-' read ends at the junction
        variables.motif_plus[contig], variables.motif_minus[contig] = plus, minus
        n_bins = (contig_size - 1) // variables.bin_size + 1
        every_position = np.arange(contig_size, dtype=np.int64)
        variables.motif_opportunity_bins[contig] = \
            motif_bin_table(variables.motif_plus[contig], every_position, n_bins) + \
            motif_bin_table(variables.motif_minus[contig], every_position, n_bins)

    return features

def genome_probability_2feature_range(basket, genome_sub_divider):
    ''' Sets, for every feature, the per-dinucleotide insertion rate of the genome
    window of +/- genome_sub_divider bp around the feature centre (see
    local_insertion_rates), so expectations are normalised to the local area. '''
    for feature in basket.values():
        half_way = int((feature.end - feature.start) / 2) + feature.start
        feature.local_rates = local_insertion_rates(
            feature.contig, half_way - genome_sub_divider, half_way + genome_sub_divider)
    return basket

def choose_setting(evaluated, known_essentials):
    ''' The segment (sub-domain) size and normalization window used for the
    essentiality calls, from the ROC result of every combination (dicts with
    "domain", "window", "distance" to the ideal corner and "dispersion", the
    insertion count overdispersion fitted with that combination). Combinations
    closer to the best distance than half a known essential gene on the
    sensitivity axis (0.5 / known_essentials) cannot be told apart by the
    benchmark genes. Among them, the window of the best-fitting model is taken
    (the lowest overdispersion: its local insertion rates explain the counts
    best, so the tests are the most powerful), then the smallest segment size
    with that window (finest resolution within genes).
    Returns (chosen combination, all equivalent combinations). '''
    best_distance = min(e["distance"] for e in evaluated)
    tolerance = 0.5 / max(1, known_essentials)
    equivalent = [e for e in evaluated if e["distance"] <= best_distance + tolerance]
    window = min(equivalent, key=lambda e: (e["dispersion"], e["domain"]))["window"]
    chosen = min((e for e in equivalent if e["window"] == window), key=lambda e: e["domain"])
    return chosen, equivalent


def domain_iterator(basket):
    ''' Chooses, on the benchmark genes, the sub-domain size, the genome
    normalization window and the significance level used for the essentiality
    calls. Every combination of candidate domain size (multiples of the mean
    distance between insertions, up to the first one exceeding the largest
    benchmark gene) and window (half-widths from 15x the largest benchmark gene
    to half the genome) is evaluated with an ROC curve (benchmark_curve), at the
    level closest to the ideal corner (no false positives, all essential genes
    found); among equally close levels the strictest is taken, so that a library
    unable to separate essential genes gets no calls rather than all features
    called. Combinations within half a known essential gene of the closest one
    count as equivalent; among them the best-fitting window, then the smallest
    segment size, is used (see choose_setting). Saves the ROC plot and returns
    the level (None when no combination could be evaluated). '''

    # candidate half-widths of the genome normalization window (whole genome for small genomes)
    windows = [variables.genome_length]
    if variables.biggest_gene * 30 < variables.genome_length:
        windows = variables.fibonacci(variables.biggest_gene * 15, 1, int(variables.genome_length / 2), [])[1:-1:2]
        windows.append(int(variables.genome_length / 2))

    # candidate domain sizes: multiples of the mean distance between insertions
    mean_spacing = variables.genome_length / variables.total_insertions
    domain_sizes = []
    for multiple in variables.domain_iteration[:-1]:
        domain_sizes.append(int(mean_spacing * multiple))
        if domain_sizes[-1] > variables.biggest_gene:
            break

    evaluated = []
    for iteration, domain_size in enumerate(domain_sizes, start=1):
        colourful_errors("INFO",f"Gene segment size {iteration} out of {len(domain_sizes)}: {domain_size}bp")
        for window in windows:
            try:
                basket = genome_probability_2feature_range(basket, window)
                basket = multi_annotater(domain_resizer(domain_size, basket))
                curve = benchmark_curve(basket)
            except Exception as e:
                # one failing parameter combination must not discard the others; report why it failed
                colourful_errors("WARNING",
                    f"Segment size {domain_size}bp with a +/-{window}bp normalization window could not be evaluated ({type(e).__name__}: {e}). Skipping it.")
                continue
            distances = [float(np.hypot(fpr, 1 - tpr)) for _, (fpr, tpr) in curve]
            best = min(distances)
            strictest_best = max(i for i, d in enumerate(distances) if d <= best + 1e-12)
            evaluated.append({"domain": domain_size, "window": window, "level": curve[strictest_best][0],
                              "point": curve[strictest_best][1], "distance": best, "curve": [point for _, point in curve],
                              "dispersion": variables.dispersion})

    if not evaluated:
        colourful_errors("WARNING",
            "No segment size / normalization window could be evaluated on the benchmark genes (low saturation library?).")
        return None

    chosen, equivalent = choose_setting(evaluated, len(variables.true_positives))
    variables.best_domain_size, variables.best_genome_size = chosen["domain"], chosen["window"]
    colourful_errors("INFO",
        f"{len(equivalent)} of {len(evaluated)} segment size / normalization window combinations performed equally "
        f"well on the benchmark genes; using the best-fitting window (lowest insertion count overdispersion, "
        f"{chosen['dispersion']:.3f}) and the smallest segment size with it.")

    colourful_errors("INFO",
        f"Gene segment size: {variables.best_domain_size}bp")
    colourful_errors("INFO",
        f"Normalization window (insertion rates around each feature): +/-{variables.best_genome_size}bp")

    roc_plot(evaluated, chosen)
    return chosen["level"]


def roc_plot(evaluated, chosen):
    ''' ROC curves of the benchmark genes, one per domain size / normalization
    window combination (each point: one candidate significance level), with the
    chosen combination and level highlighted. The x axis is zoomed to the
    curves, which stay close to the left edge. '''
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    for result in evaluated:
        if result is not chosen:
            fpr, tpr = zip(*result["curve"])
            ax.plot(fpr, tpr, color="0.75", linewidth=0.8, zorder=1)
    fpr, tpr = zip(*chosen["curve"])
    ax.plot(fpr, tpr, color="#0072B2", linewidth=2.2, zorder=3)
    chosen_fpr, chosen_tpr = chosen["point"]
    ax.scatter([chosen_fpr], [chosen_tpr], color="#D55E00", s=40, zorder=4)

    highest_fpr = max(max(f for f, _ in result["curve"]) for result in evaluated)
    x_max = min(1.0, max(0.2, 1.25 * highest_fpr))
    ax.plot([0, x_max], [0, x_max], color="0.35", linestyle="--", linewidth=0.8, zorder=0)
    ax.set_xlim(0, x_max)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Usually non-essential benchmark genes called (false positive rate)")
    ax.set_ylabel("Known essential genes called\n(true positive rate)")
    ax.set_title(f"Choice of the essentiality settings on benchmark genes ({variables.name})", size=10)
    ax.legend(handles=[
        plt.Line2D([0], [0], color="#0072B2", linewidth=2.2,
                   label=f"Chosen: gene segments of {chosen['domain']} bp, rates from ±{chosen['window'] / 1000:,.0f} kb"),
        plt.Line2D([0], [0], marker="o", color="#D55E00", linestyle="none",
                   label=f"Chosen significance level (FDR {chosen['level']:.3g}): {chosen_tpr:.0%} of known essential\n"
                         f"and {chosen_fpr:.1%} of usually non-essential genes called"),
        plt.Line2D([0], [0], color="0.75", linewidth=0.8, label="Other segment sizes / windows"),
        plt.Line2D([0], [0], color="0.35", linestyle="--", linewidth=0.8, label="No better than chance")],
        loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=7, frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(variables.directory, f"ROC_curves_iterator_{variables.name}.png"), dpi=300)
    plt.close(fig)

# the stretch category deciding a feature's call (the first one found, in this order) and the call it gives
FEATURE_CALLS = {NOT_ASSAYABLE_LABEL: NOT_ASSAYABLE_LABEL,
                 DEPLETED: ESSENTIAL,
                 NOT_DEPLETED: NON_ESSENTIAL,
                 UNTESTABLE_LABEL: UNTESTABLE_LABEL,
                 NOT_CALLED_LABEL: NOT_CALLED_LABEL}


def feature_essentiality(stretches):
    ''' One call per feature from the categories of its stretches (rows of the
    stretch table, see final_compiler and stretch_categories): Essential when
    any stretch is Depleted, otherwise Non-Essential when any is Not depleted
    (an untestable empty stretch next to stretches with insertions adds no
    evidence), otherwise Untestable. Features that cannot be assayed, or are
    not called, keep that label. Returns a Series: Gene ID -> call. '''
    rank = stretches[STRETCH_CATEGORY].map({label: r for r, label in enumerate(FEATURE_CALLS)})
    best = rank.groupby(stretches["Gene ID"].astype(str), sort=False).min()
    calls = list(FEATURE_CALLS.values())
    return best.map(lambda r: calls[int(r)])


def feature_qvalues(stretches):
    ''' One q-value per feature: the smallest q-value among its tested stretches
    (its strongest evidence of depletion), so that a feature is called
    Essential exactly when its q-value is at most the significance level.
    NaN for features that cannot be assayed. Returns a Series: Gene ID -> q-value. '''
    qvalues = pd.to_numeric(stretches[STRETCH_QVALUE], errors="coerce")
    return qvalues.groupby(stretches["Gene ID"].astype(str), sort=False).min()


def orientation_values(selection):
    ''' Verbose table values of one feature's orientation (share, probability,
    q-value; see orientation_selection), "N/A" when unknown. '''
    return ["N/A" if value is None else float(value) for value in (selection or (None,) * 3)]


def orientation_in_words(share):
    ''' Orientation of most of a gene's insertions relative to the gene, from
    their share in sense orientation (the gene's own): sense, antisense or equal. '''
    if share is None:
        return "N/A"
    return "sense" if share > 0.5 else "antisense" if share < 0.5 else "equal"


# note on Essential genes whose remaining insertions all point one way (see orientation_notes):
# largest chance of that for a gene without orientation selection
ONE_WAY_CHANCE = 0.10


def partial_notes(stretches, calls):
    ''' Notes for the final table on features called Essential in part only
    (some of their stretches are not Depleted): where the depleted stretches
    lie, counted from the gene's start codon (genome positions for intergenic
    regions), and the share of the tested part they cover (uniquely mappable
    positions, STRETCH_LENGTH). `stretches`: the stretch table (see
    final_compiler). Returns feature ID -> note. '''
    ids = stretches["Gene ID"].astype(str)
    essential = stretches[(ids.map(calls) == ESSENTIAL).to_numpy()]
    notes = {}
    for key, rows in essential.groupby(ids[essential.index], sort=False):
        depleted = (rows[STRETCH_CATEGORY] == DEPLETED).to_numpy()
        if depleted.all():
            continue
        length = pd.to_numeric(rows[STRETCH_LENGTH]).to_numpy()
        share = length[depleted].sum() / max(1, length.sum())
        if is_intergenic(key):
            spans = zip(rows[STRETCH_START][depleted].astype(int), rows[STRETCH_END][depleted].astype(int))
            where = " and ".join(f"{first:,}-{last:,}" for first, last in sorted(spans))
            notes[key] = f"Essential only in part of the region: positions {where} ({share:.0%} of the tested part)"
            continue
        spans = zip(rows[STRETCH_CODON_START][depleted].astype(int), rows[STRETCH_CODON_END][depleted].astype(int))
        where = " and ".join(f"{first:,}-{last:,}" for first, last in sorted(spans))
        notes[key] = f"Essential only in part of the gene: bp {where} from the start codon ({share:.0%} of the tested part)"
    return notes


def operon_neighbours(basket, max_gap):
    ''' Per gene (intergenic regions left out): the annotated features next to it
    on each side, upstream and downstream in the gene's direction of
    transcription, when they are on the same strand and at most `max_gap` bp away
    (bases in between, negative when they overlap), so probably in the same
    operon. Features nested in the gene, or containing it, are skipped; on each
    side the nearest other feature, on either strand, ends the search (nothing
    on that side when it is on the other strand). Returns gene ID ->
    {"upstream" / "downstream": (feature ID, gap)}, with only the sides found. '''
    by_contig = {}
    for key, gene in basket.items():
        if not is_intergenic(key) and gene.start is not None and gene.end is not None:
            by_contig.setdefault(gene.contig, []).append(key)

    neighbours = {}
    for keys in by_contig.values():
        by_start = sorted(keys, key=lambda k: (basket[k].start, basket[k].end))
        by_end = sorted(keys, key=lambda k: (basket[k].end, basket[k].start))
        end_rank = {key: i for i, key in enumerate(by_end)}
        for i, key in enumerate(by_start):
            gene = basket[key]
            if gene.orientation not in ("+", "-"):
                continue
            after = before = None
            for other in by_start[i + 1:]:  # the first feature starting and ending after the gene
                if basket[other].start > gene.start and basket[other].end > gene.end:
                    after = (other, basket[other].start - gene.end - 1)
                    break
            for other in reversed(by_end[:end_rank[key]]):  # the last feature starting and ending before it
                if basket[other].start < gene.start and basket[other].end < gene.end:
                    before = (other, gene.start - basket[other].end - 1)
                    break
            sides = {"downstream": after, "upstream": before} if gene.orientation == "+" else \
                {"downstream": before, "upstream": after}
            found = {side: hit for side, hit in sides.items()
                     if hit is not None and basket[hit[0]].orientation == gene.orientation and hit[1] <= max_gap}
            if found:
                neighbours[key] = found
    return neighbours


def operon_partners(basket, max_gap):
    ''' Per gene: its downstream neighbour in the same operon (see
    operon_neighbours). Returns gene ID -> partner ID. '''
    return {key: sides["downstream"][0] for key, sides in operon_neighbours(basket, max_gap).items()
            if "downstream" in sides}


def orientation_notes(basket, calls, orientation, model, max_gap):
    ''' Final table notes on genes whose insertions are biased towards one
    orientation relative to the gene:
    - genes selected for one orientation (orientation q-value at most
      ORIENTATION_REPORT_FDR, see orientation_selection);
    - otherwise, genes called Essential whose remaining insertions all point
      one way, when a gene without orientation selection (a background gene of
      the orientation model) has that by chance at most ONE_WAY_CHANCE of the
      time; the chance is part of the note.
    Every note lists the gene's neighbours in the same operon, upstream and
    downstream, whatever their calls (see operon_neighbours, `max_gap`).
    Most insertions of a library lean towards the orientation that keeps the
    genes downstream expressed (background sense share above 0.5: the gene's
    own orientation). A gene leaning that way whose downstream neighbour is
    called Essential may have lost its insertions of the other orientation
    because they block that neighbour (polar effect); a gene called Essential
    may then look essential partly for that reason. A gene leaning the other
    way is noted as unlike most of the library.
    `calls`: feature ID -> call (see feature_essentiality). No notes without a
    fitted orientation model (`model`, see fit_orientation). Returns (gene ID ->
    note, [orientation-selected genes, of them next to an Essential gene,
    Essential one-way genes, of them next to an Essential gene]). '''
    notes, counts = {}, [0, 0, 0, 0]
    if model is None:
        return notes, counts
    background_share, background_rho, _ = model
    neighbours = operon_neighbours(basket, max_gap)
    ids, codirectional, total = gene_orientation_counts(basket)
    name_of = lambda feature: basket[feature].gene or feature
    apart = lambda gap: f"overlapping by {-gap} bp" if gap < 0 else f"{gap} bp apart"

    for key, k, n in zip(ids, codirectional, total):
        k, n = int(k), int(n)
        if 2 * k == n:
            continue
        own = 2 * k > n  # most insertions in the gene's own orientation (sense)
        way = "in sense orientation" if own else "in antisense orientation"
        essential = calls.get(str(key)) == ESSENTIAL
        q = orientation.get(key, (None,) * 3)[2]
        if q is not None and q <= ORIENTATION_REPORT_FDR:
            towards = "sense" if own else "antisense"
            kind, note = 0, f"Insertions significantly biased towards {towards} orientation ({max(k, n - k)} of {n})"
        elif essential and k in (0, n):
            chance = float(np.exp(_betabinom_logpmf(k, n, background_share, background_rho)))
            if chance > ONE_WAY_CHANCE:
                continue
            kind, note = 2, f"All {n} remaining insertions {way} ({100 * chance:.2g}% chance without orientation selection)"
        else:
            continue
        counts[kind] += 1

        library_way = own == (background_share > 0.5)
        if not library_way:
            note += ", unlike most of the library"
        sides = neighbours.get(key, {})
        if sides:
            note += f"; same strand, at most {max_gap} bp away: " + ", ".join(
                f"{side} {name_of(feature)} ({calls.get(str(feature), 'no call')}, {apart(gap)})"
                for side, (feature, gap) in sorted(sides.items(), key=lambda item: item[0] != "upstream"))
        partner = sides.get("downstream", (None, 0))[0]
        if library_way and partner is not None and calls.get(str(partner)) == ESSENTIAL:
            counts[kind + 1] += 1
            name = name_of(partner)
            if essential:
                note += (f"; this gene may look essential partly because insertions in the other orientation "
                         f"block {name} (polar effect)")
            else:
                note += (f"; insertions in the other orientation may be lost because they block the expression "
                         f"of {name} (polar effect)")
        notes[key] = note
    return notes, counts


def notes_summary(counts, model):
    ''' One-line description of the orientation notes (see orientation_notes) for the report. '''
    if model is None:
        return "none on insertion orientation (not modelled)"
    selected, selected_polar, one_way, one_way_polar = counts
    return (f"{selected} genes with insertions significantly biased towards one orientation ({selected_polar} with the next gene "
            f"downstream, on the same strand at most {variables.operon_gap}bp away, called Essential); {one_way} genes "
            f"called Essential with all remaining insertions in one orientation ({one_way_polar} with the next gene "
            f"downstream called Essential)")


def gene_essentiality_compressor(basket, stretches, level=None, orientation=None, orientation_model=None):
    ''' Writes the final table (FINAL_COLUMNS): one row per feature, with its
    coordinates, call (see feature_essentiality), q-value (see feature_qvalues)
    and, for genes, the orientation of most of their insertions in words and the
    orientation selection q-value (`orientation`, see orientation_selection;
    "N/A" for intergenic regions and genes without insertions), and notes:
    features Essential in part only (see partial_notes) and genes whose
    insertions are biased towards one orientation (see orientation_notes;
    `orientation_model`: see fit_orientation). `stretches`: the stretch table
    (see final_compiler). `level`: the significance level of the calls (None:
    features not called), marked on the q-value ranking plot. Returns the report
    line on the orientation notes (see notes_summary), the calls, the number of
    features Essential in part only and each feature's final table row (feature
    ID -> values), which also begin its verbose table rows. '''
    orientation = orientation or {}

    calls = feature_essentiality(stretches)
    qvalues = feature_qvalues(stretches)
    smallest_pvalues = pd.to_numeric(stretches[STRETCH_PVALUE], errors="coerce").groupby(
        stretches["Gene ID"].astype(str), sort=False).min()

    one_way, note_counts = orientation_notes(basket, calls, orientation, orientation_model, variables.operon_gap)
    partial = partial_notes(stretches, calls)
    notes = {key: ". ".join(note for note in (partial.get(key), one_way.get(key)) if note)
             for key in set(partial) | set(one_way)}

    rows = {}
    for gene, feature in basket.items():
        qvalue = qvalues.get(str(gene), np.nan)
        share, _, orientation_q = orientation.get(gene, (None,) * 3)
        rows[gene] = [feature.identity, feature.gene, feature.orientation, feature.contig,
                      feature.start, feature.end, feature.length, feature.product,
                      int(round(np.sum(feature.domain_insertions_total))),
                      calls.get(str(gene)),
                      "N/A" if pd.isna(qvalue) else float(qvalue),
                      orientation_in_words(share),
                      "N/A" if orientation_q is None else float(orientation_q),
                      notes.get(gene, "")]

    output_writer(variables.directory, f"{variables.output_name}_final", [FINAL_COLUMNS] + list(rows.values()))
    insertion_position_plot(basket, calls)
    qvalue_rank_plot(basket, qvalues, smallest_pvalues, level)
    essential_plot()
    return notes_summary(note_counts, orientation_model), calls, len(partial), rows


# neighbouring ranks over which the q-value ranking plot shows the share of genes without insertions
QVALUE_RANK_WINDOW = 50


def qvalue_rank_plot(basket, qvalues, pvalues, level):
    ''' Genes ranked by q-value, smallest first (q on a log scale), with the genes
    that have no insertion in their tested part told apart from the others, and
    below, the share of genes without insertions among QVALUE_RANK_WINDOW
    neighbouring ranks: genes essential in the library gather at the top of the
    ranking as a block of insertion-free genes that fades with rank. Marks the
    smallest q-value reached (no gene can be called at a stricter level) and the
    significance level of the calls when one was chosen (`level`). Only the top
    of the ranking is shown (twice as many ranks as there are genes without
    insertions, at least 200). Intergenic regions and duplicated (not assayable)
    genes are left out. `pvalues`: each feature's smallest p-value, which orders
    genes sharing a q-value. '''

    rows = []
    for key, gene in basket.items():
        q = qvalues.get(str(key), np.nan)
        if is_intergenic(key) or pd.isna(q):
            continue
        rows.append((float(pvalues.get(str(key), q)), float(q), sum(gene.domain_insertions_total) == 0))
    if not rows:
        return
    rows.sort()
    q = np.array([row[1] for row in rows])
    empty = np.array([row[2] for row in rows])
    n = len(q)
    shown = min(n, max(200, 2 * int(empty.sum())))
    ranks = np.arange(1, shown + 1)

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(6.4, 5.4), sharex=True,
                                      gridspec_kw={"height_ratios": [3, 1.2], "hspace": 0.08})
    for mask, colour, label in ((~empty[:shown], "#0072B2", "Genes with insertions"),
                                (empty[:shown], "#D55E00", "Genes without insertions")):
        top.scatter(ranks[mask], q[:shown][mask], s=10, color=colour, alpha=0.5, linewidths=0, label=label, zorder=3)

    low = q[0] / 1.6
    top.axhline(q[0], color="0.35", linestyle=":", linewidth=1, zorder=2,
                label=f"Smallest q-value reached: {q[0]:.2g} (no gene can be called below it)")
    if level is not None:
        called = int((q <= level).sum())
        label = f"Significance level chosen on benchmark genes: {level:.3g} ({called:,} genes called)"
        if level >= low:
            top.axhline(level, color="0.1", linestyle="--", linewidth=1, zorder=2, label=label)
        else:
            top.plot([], [], color="0.1", linestyle="--", linewidth=1, label=label + ", below every q-value")
    top.set_yscale("log")
    top.set_ylim(low, 1.2)
    ticks = [t for t in (1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1)
             if low <= t <= 1]
    if len(ticks) > 8:  # wide range: 1-2-5 steps only
        ticks = [t for t in ticks if t not in (0.3, 0.4, 0.6, 0.8)]
    top.set_yticks(ticks)
    top.set_yticklabels([f"{t:g}" for t in ticks])
    top.minorticks_off()
    top.grid(axis="y", color="0.9", linewidth=0.6, zorder=0)
    top.set_ylabel("q-value (FDR adjusted, log scale)")
    top.set_title(f"Genes ranked by essentiality q-value ({variables.name})", size=10)
    handles, labels = top.get_legend_handles_labels()  # below the figure: the curve can fill any corner
    fig.legend(handles, labels, frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 0.0),
               markerscale=1.5)

    window = min(QVALUE_RANK_WINDOW, n)
    share = np.convolve(empty.astype(float), np.ones(window) / window, mode="valid") * 100
    centres = np.arange(len(share)) + (window + 1) / 2
    keep = centres <= shown
    bottom.plot(centres[keep], share[keep], color="#D55E00", linewidth=1.5)
    bottom.set_ylim(0, 100)
    bottom.set_yticks([0, 50, 100])
    bottom.grid(axis="y", color="0.9", linewidth=0.6, zorder=0)
    bottom.set_ylabel(f"Genes without\ninsertions (%), moving\nwindow of {window} ranks", size=8)
    bottom.set_xlim(0, shown + 1)
    bottom.set_xlabel(f"Gene rank, smallest q-value first (top {shown:,} of {n:,} genes shown)")
    for ax in (top, bottom):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.savefig(os.path.join(variables.directory, f"{variables.output_name}_qvalue_ranking.png"),
                dpi=300, bbox_inches="tight")
    plt.close(fig)


def insertion_position_plot(basket, calls, bins=20):
    ''' Where insertions fall inside genes (0 = start codon, 1 = stop codon), for
    the genes called Essential and those called Non-Essential, as density relative
    to an even spread (1). The parts left out with --analysed-from /
    --analysed-to are shaded:
    essential genes typically keep insertions only near their ends, which is what
    these settings leave out of the test. '''
    groups = {ESSENTIAL: [], NON_ESSENTIAL: []}
    for key, gene in basket.items():
        call = calls.get(str(key))
        if is_intergenic(key) or call not in groups or gene.contig not in variables.orientation_contig_plus:
            continue
        first, last = gene.start - 1, gene.end  # 0-based slice of the gene
        hits = np.concatenate([np.flatnonzero(variables.orientation_contig_plus[gene.contig][first:last]),
                               np.flatnonzero(variables.orientation_contig_neg[gene.contig][first:last])])
        relative = hits / max(1, gene.end - gene.start)
        groups[call].append(1 - relative if gene.orientation == "-" else relative)
    if not any(groups.values()):  # features not called (no benchmark genes): nothing to compare
        return

    fig, ax = plt.subplots(figsize=(6, 3.4))
    edges = np.linspace(0, 1, bins + 1)
    for call, colour in ((ESSENTIAL, "#D55E00"), (NON_ESSENTIAL, "#0072B2")):
        relative = np.concatenate(groups[call]) if groups[call] else np.zeros(0)
        label = f"Genes called {call} ({len(groups[call])} genes, {len(relative):,} insertions)"
        if len(relative) == 0:
            ax.plot([], [], color=colour, label=label)
            continue
        counts = np.histogram(np.clip(relative, 0, 1), edges)[0]
        ax.stairs(counts / counts.sum() * bins, edges, color=colour, linewidth=1.5, label=label)
    analysed_from, analysed_to = variables.subdomain_length
    if analysed_from > 0 or analysed_to < 1:
        ax.axvspan(0, analysed_from, color="0.35", alpha=0.12, linewidth=0,
                   label=f"Not tested (--analysed-from {analysed_from:g} / --analysed-to {analysed_to:g})")
        ax.axvspan(analysed_to, 1, color="0.35", alpha=0.12, linewidth=0)
    ax.axhline(1, color="0.35", linewidth=0.6, linestyle=":")
    ax.set_xlim(0, 1)
    ax.set_xlabel("Position in gene (0 = start codon, 1 = stop codon)")
    ax.set_ylabel("Insertion density\n(1 = evenly spread along the gene)")
    ax.set_title("Where insertions fall inside genes")
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.savefig(os.path.join(variables.directory, f"{variables.output_name}_insertion_position_in_genes.png"),
                dpi=300, bbox_inches="tight")
    plt.close(fig)

CATEGORY_PLOT_ORDER = [ESSENTIAL, NON_ESSENTIAL, UNTESTABLE_LABEL, NOT_ASSAYABLE_LABEL]


def essential_plot():
    ''' Number of genes and of intergenic regions in each call of the final
    table, from Essential to the least informative. '''
    final = pd.read_csv(f"{variables.directory}/{variables.output_name}_final.csv", dtype={"Gene ID": str})
    intergenic = final["Gene ID"].astype(str).map(is_intergenic)
    order = CATEGORY_PLOT_ORDER + ([NOT_CALLED_LABEL] if (final["Essentiality"] == NOT_CALLED_LABEL).any() else [])
    counts = {kind: final[rows]["Essentiality"].value_counts().reindex(order, fill_value=0)
              for kind, rows in (("Genes", ~intergenic), ("Intergenic regions", intergenic))}

    fig, ax = plt.subplots(figsize=(7, 4))
    positions = np.arange(len(order))
    height = 0.38
    for offset, (kind, colour) in zip((-height / 2, height / 2), (("Genes", "#0072B2"), ("Intergenic regions", "#D55E00"))):
        bars = ax.barh(positions + offset, counts[kind].to_numpy(), height=height, color=colour, label=kind)
        ax.bar_label(bars, labels=[f"{n:,}" for n in counts[kind].to_numpy()], padding=3, fontsize=7)
    ax.set_yticks(positions)
    ax.set_yticklabels(order)
    ax.invert_yaxis()  # Essential on top
    ax.set_xlim(0, max(1, max(c.max() for c in counts.values())) * 1.15)
    ax.set_xlabel("Number of features")
    ax.set_title("Features per essentiality call", size=10)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{variables.directory}/{variables.output_name}_category_distribution.png", dpi=300)
    plt.close(fig)

def main(argv):
    ''' Essentiality analysis: loads the genome, annotation and insertions,
    finds the benchmark genes (blast_maker) and uses them to choose the domain
    size, normalization window and significance level (domain_iterator), then
    tests every feature and writes the result tables (final_compiler). Without
    benchmark genes, whole features are tested against genome-wide insertion
    rates and are not called: their q-values are reported for the user to
    choose a significance level. '''

    inputs(argv)
    features = genome_loader()
    insertions_parser()
    evaluator_basket = blast_maker(features)
    level = None
    if (len(variables.true_positives) != 0) or (len(variables.true_negatives) != 0):
        level = domain_iterator(evaluator_basket)

    basket = basket_storage(features)

    if variables.best_domain_size is None:
        # no benchmark-based optimisation: analyse each feature as a single domain against genome-wide insertion rates
        variables.best_domain_size = max(variables.biggest_gene, 1)
        variables.best_genome_size = variables.genome_length
        variables.level_source = "no benchmark genes to choose it on: features are not called, see their q-values"
        colourful_errors("WARNING",
            "Segment size, normalization window and significance level could not be chosen on benchmark genes. "
            "Analysing whole features against genome-wide insertion rates. Features are not called essential or "
            f"non-essential: choose a significance level with the '{QVALUE_COLUMN}' column of the output tables.")

    basket = domain_resizer(variables.best_domain_size, basket)
    basket = genome_probability_2feature_range(basket, variables.best_genome_size)
    basket = multi_annotater(basket)
    close_worker_pool()
    final_compiler(basket, level)

if __name__ == "__main__":
    main(sys.argv[1])

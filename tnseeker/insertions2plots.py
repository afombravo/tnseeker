import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tnseeker.extras.helper_functions import colourful_errors, variables_parser, adjust_spines, load_features
from tnseeker.Essential_Finder import motif_tracks, motif_counts, MOTIF_NAMES

""" Overview plots of the library, made once the insertions are mapped:
    - reads_insertion_genome_distribution.png: insertion density per strand and reads per insertion along the genome;
    - Histogram of transposon insertions per gene per length.png: insertion density of every gene;
    - Histogram of barcodes per gene per length.png (barcoded libraries): barcode density of every gene;
    - library_complexity.png: library saturation (subsampled reads) and how evenly reads spread over insertions;
    - junction_dinucleotide_preference.png: insertion rate per dinucleotide at the insertion junction.
"""

PLUS_COLOUR, MINUS_COLOUR, GREY = "#0072B2", "#D55E00", "0.35"   # colour-blind safe (Okabe-Ito)
DENSITY_BIN = 10_000    # bp; insertion density along the genome
SMOOTHING_BINS = 5      # the density is averaged over this many neighbouring bins (centred)
READS_BIN = 25_000      # bp; median reads per insertion along the genome


def main(argv):
    global variables
    variables = variables_parser(argv)
    variables["barcodes"] = variables["barcodes"] == "True"

    genes, contig_lengths, sequences = load_annotation()
    insertions = load_insertions()
    if insertions.empty:
        colourful_errors("WARNING", "No insertions to plot.")
        return

    genome_plot(insertions, contig_lengths)

    genes["insertions"] = per_feature_totals(genes, insertions)
    density_histogram(genes["insertions"] / genes["length"] * 1000,
                      genome_average=len(insertions) / sum(contig_lengths.values()) * 1000,
                      xlabel="Unique insertion sites per kb of gene",
                      title="Insertion density of genes",
                      empty="with no insertion",
                      file_name="Histogram of transposon insertions per gene per length.png")

    library_complexity_plot(insertions, genes)
    dinucleotide_plot(insertions, sequences)

    if variables["barcodes"]:
        barcodes = load_barcodes()
        if barcodes is not None:
            genes["barcodes"] = per_feature_totals(genes, barcodes, weights="barcodes")
            density_histogram(genes["barcodes"] / genes["length"] * 1000,
                              genome_average=barcodes["barcodes"].sum() / sum(contig_lengths.values()) * 1000,
                              xlabel="Different barcodes per kb of gene",
                              title="Barcode density of genes",
                              empty="with no barcode",
                              file_name="Histogram of barcodes per gene per length.png")


# ---------------------------------------------------------------- data

def load_annotation():
    ''' One row per annotated feature (contig, start, end, length in bp), the
    contig lengths and the contig sequences. Features are kept apart even when
    they share a gene name. '''
    features, contig_lengths, sequences = load_features(variables["annotation"], variables["genome"])
    genes = pd.DataFrame([{"name": f["gene"], "contig": str(f["contig"]), "start": f["start"], "end": f["end"]}
                          for f in features], columns=["name", "contig", "start", "end"])
    genes["length"] = genes["end"] - genes["start"] + 1
    return genes, contig_lengths, sequences


def load_insertions():
    ''' Every unique insertion (contig, position, orientation) with its reads. An
    insertion inside overlapping genes has one row per gene in the file; it is
    kept once here. '''
    table = pd.read_csv(f'{variables["directory"]}/all_insertions_{variables["name"]}.csv',
                        usecols=["#Contig", "position", "Orientation", "Read Counts"], dtype={"#Contig": str})
    table = table.drop_duplicates(subset=["#Contig", "position", "Orientation"])
    return pd.DataFrame({"contig": table["#Contig"].to_numpy(),
                         "position": table["position"].astype(int).to_numpy(),
                         "orientation": table["Orientation"].to_numpy(),
                         "reads": table["Read Counts"].astype(float).to_numpy()})


def load_barcodes():
    ''' Number of different barcodes at every unique insertion, from
    barcoded_insertions_NAME.csv (one row per insertion, so much smaller than
    the barcode-by-barcode table). '''
    path = f'{variables["directory"]}/barcoded_insertions_{variables["name"]}.csv'
    if not os.path.isfile(path):
        colourful_errors("WARNING", f"{path} not found; skipping the barcode histogram.")
        return None
    table = pd.read_csv(path, usecols=["#Contig", "position", "Orientation", "Number of different barcodes in coordinate"],
                        dtype={"#Contig": str})
    table = table.drop_duplicates(subset=["#Contig", "position", "Orientation"])
    return pd.DataFrame({"contig": table["#Contig"].to_numpy(),
                         "position": table["position"].astype(int).to_numpy(),
                         "barcodes": table["Number of different barcodes in coordinate"].astype(float).to_numpy()})


def per_feature_totals(features, items, weights=None):
    ''' For every feature (rows with contig, start, end; 1-based, inclusive), the
    number of `items` (rows with contig and position) inside it, or the sum of
    their `weights` column. Features without any item get 0, and an item inside
    overlapping features counts for each of them. '''
    totals = np.zeros(len(features))
    for contig, contig_items in items.groupby("contig"):
        order = np.argsort(contig_items["position"].to_numpy(), kind="stable")
        positions = contig_items["position"].to_numpy()[order]
        values = np.ones(len(order)) if weights is None else contig_items[weights].to_numpy(dtype=float)[order]
        cumulative = np.concatenate([[0.0], np.cumsum(values)])
        on_contig = np.flatnonzero((features["contig"] == contig).to_numpy())
        first = np.searchsorted(positions, features["start"].to_numpy()[on_contig], "left")
        last = np.searchsorted(positions, features["end"].to_numpy()[on_contig], "right")
        totals[on_contig] = cumulative[last] - cumulative[first]
    return totals


# ---------------------------------------------------------------- plots

def save(fig, file_name):
    fig.savefig(os.path.join(variables["directory"], file_name), dpi=300, bbox_inches="tight")
    plt.close(fig)


def clean_axes(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def density_histogram(per_kb, genome_average, xlabel, title, empty, file_name):
    ''' Histogram over all genes (including those with none) of insertions or
    barcodes per kb of gene (whole gene length). The few highest values are left
    out of the x range so that the bulk of the genes stays readable. '''
    per_kb = per_kb.to_numpy(dtype=float)
    upper = max(float(np.quantile(per_kb, 0.995)), genome_average * 2, 1e-9)
    fig, ax = plt.subplots()
    ax.hist(per_kb, bins=100, range=(0, upper), color=PLUS_COLOUR, edgecolor="none")
    ax.axvline(genome_average, color=GREY, linestyle="--", linewidth=1,
               label=f"Genome average ({genome_average:.1f} per kb)")
    notes = [f"{int(np.sum(per_kb == 0)):,} of {len(per_kb):,} genes {empty} (in the first bar)"]
    beyond = int(np.sum(per_kb > upper))
    if beyond:
        notes.append(f"{beyond} genes above {upper:.0f} per kb not shown")
    ax.text(0.98, 0.88, "\n".join(notes), transform=ax.transAxes, ha="right", va="top", fontsize=7, color=GREY)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Number of genes")
    ax.set_title(title)
    ax.legend(frameon=False, fontsize=8)
    adjust_spines(ax, ["left", "bottom"], (0, ax.get_xlim()[1]), (0, ax.get_ylim()[1]))
    save(fig, file_name)


def genome_plot(insertions, contig_lengths):
    ''' Top: unique insertion sites per kb along the genome (DENSITY_BIN bins,
    centred moving average over SMOOTHING_BINS bins), split by the orientation of
    the insertion, i.e. the genome strand the transposon read aligned to: forward
    strand upwards, reverse strand downwards. Bottom: reads per insertion (density
    of insertions) with the median per READS_BIN. Contigs are placed one after the other, longest first. Both
    panels share the x axis; the colour bar has its own column so that it does
    not narrow the bottom panel. '''
    fig = plt.figure(figsize=(10, 5.5))
    grid = fig.add_gridspec(2, 2, width_ratios=[60, 1], height_ratios=[1.2, 1], hspace=0.08, wspace=0.02)
    top = fig.add_subplot(grid[0, 0])
    bottom = fig.add_subplot(grid[1, 0], sharex=top)
    colour_bar = fig.add_subplot(grid[1, 1])

    contigs = sorted(contig_lengths.items(), key=lambda item: item[1], reverse=True)
    offsets, offset = {}, 0
    for i, (contig, length) in enumerate(contigs):
        offsets[contig] = offset
        if len(contigs) > 1 and i % 2 == 0:  # alternate shading marks the contigs
            for ax in (top, bottom):
                ax.axvspan(offset / 1e6, (offset + length) / 1e6, color=GREY, alpha=0.08, linewidth=0)
        offset += length
    genome_length = offset

    positions_mb = (insertions["position"].to_numpy() + insertions["contig"].map(offsets).fillna(-1e12).to_numpy()) / 1e6
    on_genome = positions_mb >= 0
    log_reads = np.log10(insertions["reads"].to_numpy())

    highest_density = 0.0
    for contig, length in contigs:
        contig_insertions = insertions[insertions["contig"] == contig]
        if contig_insertions.empty:
            continue
        n_bins = max(1, int(np.ceil(length / DENSITY_BIN)))
        centres = (offsets[contig] + np.minimum((np.arange(n_bins) + 0.5) * DENSITY_BIN, length)) / 1e6
        bins = np.minimum((contig_insertions["position"].to_numpy() - 1) // DENSITY_BIN, n_bins - 1)
        for strand, sign, colour in (("+", 1, PLUS_COLOUR), ("-", -1, MINUS_COLOUR)):
            per_kb = np.bincount(bins[(contig_insertions["orientation"] == strand).to_numpy()], minlength=n_bins) / (DENSITY_BIN / 1000)
            smooth = sign * pd.Series(per_kb).rolling(SMOOTHING_BINS, center=True, min_periods=1).mean().to_numpy()
            top.fill_between(centres, 0, smooth, color=colour, alpha=0.35, linewidth=0)
            top.plot(centres, smooth, color=colour, linewidth=1)
            highest_density = max(highest_density, float(np.abs(smooth).max()))

        n_read_bins = max(1, int(np.ceil(length / READS_BIN)))
        read_bins = np.minimum((contig_insertions["position"].to_numpy() - 1) // READS_BIN, n_read_bins - 1)
        medians = pd.Series(contig_insertions["reads"].to_numpy()).groupby(read_bins).median().reindex(range(n_read_bins))
        bottom.plot((offsets[contig] + (np.arange(n_read_bins) + 0.5) * READS_BIN) / 1e6, np.log10(medians.to_numpy()),
                    color=PLUS_COLOUR, linewidth=1.2)

    top.axhline(0, color=GREY, linewidth=0.6)
    if highest_density > 0:  # room above and below the curves for the legend and the note
        top.set_ylim(-1.35 * highest_density, 1.35 * highest_density)
    top.set_ylabel("Unique insertion sites per kb\n(forward strand up, reverse down)")
    top.yaxis.set_major_locator(plt.MaxNLocator(nbins=8, symmetric=True))
    top.yaxis.set_major_formatter(plt.FuncFormatter(lambda value, _: f"{abs(value):g}"))
    top.set_title(f"Insertions along the genome ({variables['name']})")
    top.legend(handles=[plt.Line2D([0], [0], color=PLUS_COLOUR, label="Transposon read on the forward strand"),
                        plt.Line2D([0], [0], color=MINUS_COLOUR, label="Transposon read on the reverse strand")],
               frameon=False, ncol=2, loc="upper right", fontsize=8)
    top.text(0.005, 0.97, f"Counted in {DENSITY_BIN // 1000} kb bins, averaged over {SMOOTHING_BINS * DENSITY_BIN // 1000} kb",
             transform=top.transAxes, ha="left", va="top", fontsize=7, color=GREY)
    top.tick_params(axis="x", labelbottom=False)

    density = bottom.hexbin(positions_mb[on_genome], log_reads[on_genome], gridsize=(150, 25), bins="log",
                            cmap="Greys", mincnt=1, linewidths=0, extent=(0, genome_length / 1e6, 0, max(log_reads.max(), 1)))
    decades = np.arange(0, int(np.floor(log_reads.max())) + 1)
    bottom.set_yticks(decades)
    bottom.set_yticklabels([f"{10 ** d:,.0f}" for d in decades])
    bottom.set_ylabel("Reads per insertion site")
    bottom.set_xlabel("Cumulative genome position (Mb)" if len(contigs) > 1 else "Genome position (Mb)")
    bottom.legend(handles=[plt.Line2D([0], [0], color=PLUS_COLOUR,
                                      label=f"Median reads per insertion site ({READS_BIN // 1000} kb bins)")],
                  frameon=False, loc="upper right", fontsize=8)
    bottom.set_xlim(0, genome_length / 1e6)
    fig.colorbar(density, cax=colour_bar, label="Insertion sites per cell")

    for ax in (top, bottom):
        clean_axes(ax)
    save(fig, "reads_insertion_genome_distribution.png")


def library_complexity_plot(insertions, genes, steps=30, seed=1):
    ''' Left: library saturation - unique insertions (and genes with at least one
    insertion) found in random subsamples of the reads; a curve still rising at
    full depth means that more sequencing would find more insertions. Right: read
    evenness - share of all reads carried by the insertions with most reads. '''
    rng = np.random.default_rng(seed)
    reads = np.rint(insertions["reads"].to_numpy()).astype(np.int64)
    fractions = np.linspace(1 / steps, 1, steps)
    found, genes_hit = [], []
    for fraction in fractions:
        kept = rng.binomial(reads, fraction) > 0 if fraction < 1 else reads > 0
        found.append(kept.sum())
        if len(genes):
            genes_hit.append(np.mean(per_feature_totals(genes, insertions[kept]) > 0) * 100)

    fig, (saturation, evenness) = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"wspace": 0.6})
    total_reads = fractions * reads.sum() / 1e6
    saturation.plot(total_reads, np.array(found) / 1e3, color=PLUS_COLOUR, linewidth=1.5)
    saturation.set_xlabel("Reads mapped to insertion sites\n(millions, random subsamples)")
    saturation.set_ylabel("Unique insertion sites (thousands)", color=PLUS_COLOUR)
    saturation.set_ylim(0, max(found) / 1e3 * 1.05)
    saturation.set_title("Library saturation")
    saturation.spines["top"].set_visible(False)
    if genes_hit:
        genes_axis = saturation.twinx()
        genes_axis.plot(total_reads, genes_hit, color=MINUS_COLOUR, linewidth=1.5)
        genes_axis.set_ylabel("Genes with ≥1 insertion (%)", color=MINUS_COLOUR)
        genes_axis.set_ylim(0, 100)
        genes_axis.spines["top"].set_visible(False)

    ranked = np.sort(reads)[::-1]
    share = np.cumsum(ranked) / max(1, ranked.sum()) * 100
    insertions_share = np.arange(1, len(ranked) + 1) / len(ranked) * 100
    evenness.plot(insertions_share, share, color=PLUS_COLOUR, linewidth=1.5, label="This library")
    evenness.plot([0, 100], [0, 100], color=GREY, linestyle=":", linewidth=0.8, label="Same reads at every site")
    top_percent = share[max(0, int(0.01 * len(ranked)) - 1)]
    evenness.scatter([1], [top_percent], color=MINUS_COLOUR, s=12, zorder=3)
    evenness.text(4, top_percent, f"the 1% of sites with most reads: {top_percent:.0f}% of all reads", fontsize=7, va="center")
    evenness.set_xlabel("Insertion sites, ranked by reads (%)")
    evenness.set_ylabel("Cumulative share of reads (%)")
    evenness.set_title("Read evenness")
    evenness.legend(frameon=False, fontsize=7, loc="lower right")
    clean_axes(evenness)
    save(fig, "library_complexity.png")


def dinucleotide_plot(insertions, sequences):
    ''' Insertion rate per dinucleotide at the insertion junction (as read from
    the transposon end, both strands), relative to the average over the genome.
    The essentiality analysis corrects for these differences. '''
    opportunities, observed = np.zeros(16), np.zeros(16)
    for contig, sequence in sequences.items():
        plus, minus = motif_tracks(sequence)
        opportunities += motif_counts(plus) + motif_counts(minus)
        contig_insertions = insertions[insertions["contig"] == contig]
        index = contig_insertions["position"].to_numpy() - 1
        valid = (index >= 0) & (index < len(sequence))
        on_plus = valid & (contig_insertions["orientation"] == "+").to_numpy()
        on_minus = valid & (contig_insertions["orientation"] == "-").to_numpy()
        observed += motif_counts(plus[index[on_plus]]) + motif_counts(minus[index[on_minus]])
    if observed.sum() == 0 or opportunities.sum() == 0:
        return

    with np.errstate(divide="ignore", invalid="ignore"):
        relative = np.where(opportunities > 0, observed / opportunities, 0) / (observed.sum() / opportunities.sum())
    order = np.argsort(relative)[::-1]
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    ax.bar(np.array(MOTIF_NAMES)[order], relative[order],
           color=[PLUS_COLOUR if r >= 1 else MINUS_COLOUR for r in relative[order]])
    ax.axhline(1, color=GREY, linewidth=0.8, linestyle=":")
    ax.set_ylabel("Insertions per possible site\n(1 = genome average)")
    ax.set_xlabel("First two genome bases after the transposon end")
    ax.set_title(f"Transposon insertion preference ({int(observed.sum()):,} insertion sites)")
    clean_axes(ax)
    save(fig, "junction_dinucleotide_preference.png")


if __name__ == "__main__":
    main(sys.argv[1])

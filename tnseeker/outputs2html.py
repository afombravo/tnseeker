import base64
import collections
import glob
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd

from tnseeker.extras.helper_functions import colourful_errors, variables_parser
from tnseeker import Essential_Finder as EF

""" Browser of the outputs of a run: {name}_browser.html, one self-contained file (no server or internet
    needed, it can be copied anywhere) with
    - the features of the final table, to search, filter and sort;
    - a view of the genome, from a whole contig down to single insertions: insertions per strand, every
      tested stretch with its call and insertions / expected insertions, and the features with their
      calls; the selected feature is marked, with the parts of it that were not analysed; with barcodes,
      hovering an insertion also shows its number of barcodes, its reads with and without a barcode,
      the barcode with most reads and at how many insertions that barcode was found;
    - all values of the selected feature in the final and verbose tables;
    - the run report (final_report.txt) and the plots of the run.
    It only reads the output files of the run: without the essentiality step it shows the report and plots.
"""

FEATURES = "{name}_essential_features_final.csv"
VERBOSE = "{name}_essential_features_verbose.csv"
INSERTIONS = "all_insertions_{name}.csv"
INSERTION_COLUMNS = ["#Contig", "position", "Orientation", "Read Counts"]
BARCODES = "barcoded_insertions_{name}.csv"
BARCODE_LIST = "Barcodes (barcode:read)"
BARCODE_COLUMNS = ["#Contig", "position", "Orientation", "Number of different barcodes in coordinate",
                   "Total barcode Reads", BARCODE_LIST]
SITE = ["#Contig", "position", "Orientation"]


def main(argv):
    ''' argv: the run's cmd_input.txt; the outputs are read from its folder. A browser that cannot be made
    is reported, without stopping the run: it only presents results that are already written. '''
    try:
        path = build(os.path.dirname(os.path.abspath(argv)))
        colourful_errors("INFO", f"Browse the results in {path}")
    except Exception as error:
        colourful_errors("WARNING", f"The output browser could not be made: {error}")


def build(folder):
    ''' Writes {name}_browser.html into the output folder `folder`; returns its path. '''
    settings = variables_parser(os.path.join(folder, "cmd_input.txt"))
    name = settings["name"]
    features = read_table(os.path.join(folder, FEATURES.format(name=name)))
    data = {"name": name,
            "version": settings.get("version", ""),
            "report": read_text(os.path.join(folder, "final_report.txt")),
            "features": features,
            "verbose": verbose_by_feature(os.path.join(folder, VERBOSE.format(name=name)),
                                          features["columns"] if features else []),
            "insertions": insertions_by_contig(os.path.join(folder, INSERTIONS.format(name=name)),
                                               os.path.join(folder, BARCODES.format(name=name))),
            "contigs": contig_lengths([settings.get("genome", ""), os.path.join(folder, "indexes", f"{name}.fasta")]),
            "plots": plots(folder),
            "names": column_names()}
    # JSON inside <script>: "</" would end the script element
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    page = TEMPLATE.replace("__TITLE__", html_text(f"tnseeker · {name}")).replace("__DATA__", payload)
    path = os.path.join(folder, f"{name}_browser.html")
    with open(path, "w", encoding="utf-8") as current:
        current.write(page)
    return path


def column_names():
    ''' Output column names and call labels the page relies on (see Essential_Finder). '''
    return {"id": "Gene ID", "name": "Gene Name", "strand": "Gene Orientation", "contig": "Contig",
            "start": "Gene Start", "end": "Gene End", "length": "Gene Length", "product": "Gene Product",
            "call": "Essentiality", "q": EF.QVALUE_COLUMN, "notes": EF.NOTES_COLUMN,
            "stretch": EF.STRETCH_COLUMNS, "stretch_start": EF.STRETCH_START, "stretch_end": EF.STRETCH_END,
            "stretch_call": EF.STRETCH_CATEGORY, "stretch_insertions": EF.STRETCH_INSERTIONS,
            "stretch_expected": EF.STRETCH_EXPECTED,
            "called": [EF.ESSENTIAL, EF.DEPLETED], "untestable": EF.UNTESTABLE_LABEL,
            "not_assayable": EF.NOT_ASSAYABLE_LABEL,
            "calls": [EF.ESSENTIAL, EF.NON_ESSENTIAL, EF.UNTESTABLE_LABEL, EF.NOT_ASSAYABLE_LABEL, EF.NOT_CALLED_LABEL]}


def read_text(path):
    if not os.path.isfile(path):
        return ""
    with open(path, encoding="utf-8", errors="replace") as current:
        return current.read()


def read_table(path):
    ''' {"columns", "rows"} of a csv output, values as written; None without the file. '''
    if not os.path.isfile(path):
        return None
    table = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {"columns": list(table.columns), "rows": table.values.tolist()}


def verbose_by_feature(path, final_columns):
    ''' The verbose table's columns that are not in the final table, as {"columns", "order" (all columns
    of the verbose table, in order), "rows": {feature: [one list per stretch]}}; None without the file. '''
    table = read_table(path)
    if table is None:
        return None
    extra = [i for i, column in enumerate(table["columns"]) if column not in final_columns]
    key = table["columns"].index("Gene ID")
    rows = {}
    for row in table["rows"]:
        rows.setdefault(row[key], []).append([row[i] for i in extra])
    return {"columns": [table["columns"][i] for i in extra], "order": table["columns"], "rows": rows}


def insertions_by_contig(path, barcodes_path=None):
    ''' Insertions per contig, sorted by position: position steps from the previous insertion, reads and
    strands ("+" / "-", one character per insertion); with a barcode table (barcodes_by_insertion), also
    the number of barcodes, the barcode reads and the main barcode with its reads of every insertion.
    The insertion table lists an insertion once per feature it falls in (overlapping genes); it is kept
    once. '''
    if not os.path.isfile(path):
        return {}
    table = pd.read_csv(path, usecols=lambda column: column in INSERTION_COLUMNS, dtype={"#Contig": str})
    table = table.drop_duplicates(SITE)
    if "Read Counts" not in table:
        table["Read Counts"] = 1
    barcodes = barcodes_by_insertion(barcodes_path)
    if barcodes is not None:
        table = table.merge(barcodes, on=SITE, how="left")
        counts = ["barcodes", "barcode_reads", "main_reads", "main_sites"]
        table[counts] = table[counts].fillna(0).astype(np.int64)
        table["main"] = table["main"].fillna("")
    contigs = {}
    for contig, rows in table.groupby("#Contig", sort=False):
        rows = rows.sort_values("position", kind="stable")
        positions = rows["position"].to_numpy(dtype=np.int64)
        contigs[str(contig)] = {"step": np.diff(positions, prepend=0).tolist(),
                                "reads": np.rint(rows["Read Counts"].to_numpy(dtype=float)).astype(np.int64).tolist(),
                                "strand": "".join("-" if strand == "-" else "+" for strand in rows["Orientation"])}
        if barcodes is not None:
            contigs[str(contig)].update({column: rows[column].tolist()
                                         for column in ("barcodes", "barcode_reads", "main", "main_reads", "main_sites")})
    return contigs


def barcodes_by_insertion(path):
    ''' Per insertion of the barcode table (barcoded_insertions): its number of barcodes, barcode reads,
    the barcode with most reads ("main", the first of them as listed) with its reads, and the number of
    insertions where exactly that barcode was found (this one included, as "Sites with this barcode" of
    annotated_barcodes); None without the table (a run without --barcodes). Taken from the listed values
    as written: barcodes are only counted, never compared with each other. '''
    if not path or not os.path.isfile(path):
        return None
    table = pd.read_csv(path, usecols=BARCODE_COLUMNS, dtype={"#Contig": str, BARCODE_LIST: str},
                        keep_default_na=False)
    table = table.drop_duplicates(SITE)
    main, main_reads, sites_per_barcode = [], [], collections.Counter()
    for listed in table[BARCODE_LIST]:
        best, best_reads = "", 0
        for item in listed.split(";"):
            barcode, _, reads = item.rpartition(":")
            if barcode:
                sites_per_barcode[barcode] += 1
                if int(reads) > best_reads:
                    best, best_reads = barcode, int(reads)
        main.append(best)
        main_reads.append(best_reads)
    return pd.DataFrame({"#Contig": table["#Contig"], "position": table["position"], "Orientation": table["Orientation"],
                         "barcodes": table["Number of different barcodes in coordinate"],
                         "barcode_reads": table["Total barcode Reads"], "main": main, "main_reads": main_reads,
                         "main_sites": [sites_per_barcode[barcode] if barcode else 0 for barcode in main]})


def contig_lengths(candidates):
    ''' Length of every contig, from the first genome FASTA of `candidates` that exists (the genome given
    to the run may be on another computer; the run keeps a copy in its indexes folder); {} when there is
    none, and the page then takes the last feature or insertion of each contig as its end. '''
    for path in candidates:
        if not path or not os.path.isfile(path):
            continue
        lengths, contig = {}, None
        with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as current:
            for line in current:
                if line.startswith(">"):
                    contig = (line[1:].split() or [""])[0]
                    lengths[contig] = 0
                elif contig is not None:
                    lengths[contig] += len(line.strip())
        return lengths
    return {}


def plots(folder):
    images = []
    for path in sorted(glob.glob(os.path.join(folder, "*.png"))):
        with open(path, "rb") as current:
            images.append({"name": os.path.splitext(os.path.basename(path))[0],
                           "src": "data:image/png;base64," + base64.b64encode(current.read()).decode("ascii")})
    return images


def html_text(text):
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root {
  --bg: #ffffff; --panel: #f6f7f9; --ink: #1f2328; --ink2: #57606a; --muted: #8c959f; --line: #d0d7de;
  --plus: #0072B2; --minus: #D55E00; --called: #1f2328; --other: #c4cad1; --accent: #0969da;
  --band: rgba(9, 105, 218, 0.07); color-scheme: light;
}
@media (prefers-color-scheme: dark) {
  :root {
    --bg: #0d1117; --panel: #161b22; --ink: #e6edf3; --ink2: #9da7b3; --muted: #6e7681; --line: #30363d;
    --plus: #56B4E9; --minus: #E69F00; --called: #e6edf3; --other: #484f58; --accent: #4493f8;
    --band: rgba(68, 147, 248, 0.10); color-scheme: dark;
  }
}
* { box-sizing: border-box; }
body { margin: 0; background: var(--bg); color: var(--ink); font: 14px/1.45 system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; }
header { display: flex; flex-wrap: wrap; align-items: baseline; gap: 6px 20px; padding: 14px 20px 0; border-bottom: 1px solid var(--line); }
h1 { font-size: 18px; margin: 0; font-weight: 600; }
h1 small { color: var(--ink2); font-weight: 400; font-size: 13px; margin-left: 6px; }
nav { display: flex; gap: 2px; margin-left: auto; }
nav button { border: 0; background: none; color: var(--ink2); font: inherit; padding: 8px 12px; border-bottom: 2px solid transparent; cursor: pointer; }
nav button[aria-selected="true"] { color: var(--ink); border-bottom-color: var(--accent); }
.summary { width: 100%; color: var(--ink2); font-size: 13px; padding-bottom: 8px; }
.summary b { color: var(--ink); font-weight: 600; }
main { padding: 14px 20px 40px; }
.error { background: #ffebe9; color: #82071e; border-radius: 6px; padding: 8px 12px; margin-bottom: 12px; }
.controls { display: flex; flex-wrap: wrap; gap: 8px 12px; align-items: center; margin-bottom: 10px; }
input[type="search"], select { font: inherit; color: var(--ink); background: var(--bg); border: 1px solid var(--line); border-radius: 6px; padding: 5px 8px; }
input[type="search"] { width: min(320px, 100%); }
.btn { font: inherit; color: var(--ink); background: var(--bg); border: 1px solid var(--line); border-radius: 6px; padding: 3px 10px; cursor: pointer; }
.btn:hover { background: var(--panel); }
.count, .hint { color: var(--ink2); font-size: 13px; }
.hint { margin: 0 0 14px; }
button.link { border: 0; background: none; color: var(--accent); font: inherit; cursor: pointer; padding: 0; }
.tablewrap { max-height: 42vh; overflow: auto; border: 1px solid var(--line); border-radius: 8px; }
table { border-collapse: collapse; width: 100%; font-size: 13px; }
th, td { text-align: left; padding: 4px 10px; border-bottom: 1px solid var(--line); white-space: nowrap; }
th { position: sticky; top: 0; background: var(--panel); font-weight: 600; cursor: pointer; user-select: none; z-index: 1; }
th .dir { color: var(--accent); }
th .grip { position: absolute; top: 0; right: 0; width: 6px; height: 100%; cursor: col-resize; z-index: 2; }
th .grip:hover, th .grip.active { background: var(--accent); opacity: 0.4; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
td.long { max-width: 260px; overflow: hidden; text-overflow: ellipsis; }
#table.fixed { table-layout: fixed; }
#table.fixed th, #table.fixed td { overflow: hidden; text-overflow: ellipsis; }
#table.fixed td.long { max-width: none; }
#table tbody tr { cursor: pointer; }
#table tbody tr:hover { background: var(--panel); }
#table tbody tr.selected { background: var(--band); box-shadow: inset 3px 0 0 var(--accent); }
.badge { display: inline-block; padding: 0 7px; border-radius: 10px; font-size: 12px; border: 1px solid var(--line); color: var(--ink); }
.badge.called { background: var(--called); color: var(--bg); border-color: var(--called); }
.badge.untestable { border-style: dashed; }
.badge.not_assayable { background: repeating-linear-gradient(135deg, var(--other) 0 3px, transparent 3px 6px); }
#detail-head { margin-top: 18px; }
.dhead { display: flex; flex-wrap: wrap; align-items: baseline; gap: 6px 12px; }
.dhead h2 { margin: 0; font-size: 18px; }
.dsub { color: var(--ink2); margin: 2px 0 10px; }
.dnav { margin-left: auto; display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }
.map { width: 100%; overflow-x: auto; border: 1px solid var(--line); border-radius: 8px; background: var(--bg); }
.map svg { display: block; }
.map text { fill: var(--ink2); font-size: 11px; }
.map .label { fill: var(--ink); }
.map .band { fill: var(--band); }
.map .unanalysed { fill: url(#unanalysed); opacity: 0.7; }
.hatch-light { stroke: var(--muted); stroke-width: 1.2; }
.hatch-dark { stroke: var(--ink2); stroke-width: 1.2; }
.map .plus { stroke: var(--plus); stroke-width: 1.2; fill: none; }
.map .minus { stroke: var(--minus); stroke-width: 1.2; fill: none; }
.map .bar-plus { fill: var(--plus); }
.map .bar-minus { fill: var(--minus); }
.map .bar-all { fill: var(--muted); }
.map .tick-called { stroke: var(--called); stroke-width: 1; }
.map .viewport { fill: var(--band); stroke: var(--accent); stroke-width: 1.5; }
.map .rule { stroke: var(--line); }
.map .cross { stroke: var(--ink2); stroke-dasharray: 2 2; pointer-events: none; }
.map .called { fill: var(--called); }
.map .other { fill: var(--other); }
.map .untestable { fill: none; stroke: var(--ink2); stroke-dasharray: 3 2; }
.map .not_assayable { fill: url(#not_assayable); stroke: var(--ink2); stroke-width: 0.5; }
.map .selected { stroke: var(--accent); stroke-width: 2; stroke-dasharray: none; }
.map text.on-called { fill: var(--bg); }
#g-overview { cursor: pointer; touch-action: none; }
#g-main { margin-top: 8px; cursor: grab; touch-action: none; user-select: none; }
#g-main.grabbing { cursor: grabbing; }
.legend { display: flex; flex-wrap: wrap; gap: 4px 16px; color: var(--ink2); font-size: 12px; margin: 6px 0 4px; }
.legend span::before { content: ""; display: inline-block; width: 12px; height: 10px; margin-right: 5px; vertical-align: -1px; border: 1px solid var(--line); }
.legend .plus::before { background: var(--plus); border-color: var(--plus); width: 3px; }
.legend .minus::before { background: var(--minus); border-color: var(--minus); width: 3px; }
.legend .band::before { background: var(--band); border-color: var(--accent); }
.legend .called::before { background: var(--called); border-color: var(--called); }
.legend .other::before { background: var(--other); border-color: var(--other); }
.legend .untestable::before { border-style: dashed; border-color: var(--ink2); }
.legend .not_assayable::before { background: repeating-linear-gradient(135deg, var(--ink2) 0 1px, transparent 1px 4px); }
.legend .unanalysed::before { background: repeating-linear-gradient(45deg, var(--muted) 0 1px, transparent 1px 5px); }
dl.facts { display: grid; grid-template-columns: repeat(auto-fill, minmax(230px, 1fr)); gap: 8px 20px; margin: 0 0 16px; }
dl.facts div { min-width: 0; }
dl.facts dt { color: var(--ink2); font-size: 12px; }
dl.facts dd { margin: 0; overflow-wrap: anywhere; }
dl.facts .wide { grid-column: 1 / -1; }
h3 { font-size: 14px; margin: 16px 0 6px; }
pre { background: var(--panel); border: 1px solid var(--line); border-radius: 8px; padding: 14px; overflow: auto; font-size: 12.5px; }
.plots { display: grid; grid-template-columns: repeat(auto-fill, minmax(420px, 1fr)); gap: 18px; }
.plots figure { margin: 0; background: #fff; border: 1px solid var(--line); border-radius: 8px; padding: 8px; }
.plots img { width: 100%; height: auto; display: block; }
.plots figcaption { color: #57606a; font-size: 12px; margin-top: 4px; }
#tip { position: fixed; pointer-events: none; background: var(--ink); color: var(--bg); font-size: 12px; padding: 5px 8px; border-radius: 6px; max-width: 360px; z-index: 10; }
#tip .seq { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }
#tip .muted { opacity: 0.75; }
.empty { color: var(--ink2); padding: 20px 0; }
</style>
</head>
<body>
<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs>
  <pattern id="unanalysed" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
    <line class="hatch-light" x1="0" y1="0" x2="0" y2="5"/></pattern>
  <pattern id="not_assayable" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(135)">
    <line class="hatch-dark" x1="0" y1="0" x2="0" y2="4"/></pattern>
</defs></svg>
<header>
  <h1 id="title"></h1>
  <nav role="tablist">
    <button role="tab" data-tab="features">Features</button>
    <button role="tab" data-tab="report">Report</button>
    <button role="tab" data-tab="plots">Plots</button>
  </nav>
  <div class="summary" id="summary"></div>
</header>
<main>
  <div class="error" id="error" hidden></div>
  <section id="tab-features" hidden>
    <div class="controls">
      <input type="search" id="search" placeholder="Search ID, name or product">
      <select id="call"><option value="">All calls</option></select>
      <select id="kind">
        <option value="">Genes and intergenic regions</option>
        <option value="genes">Genes</option>
        <option value="regions">Intergenic regions</option>
      </select>
      <label><input type="checkbox" id="noted"> With notes</label>
      <span class="count" id="count"></span>
    </div>
    <div class="tablewrap"><table id="table"><thead></thead><tbody></tbody></table></div>
    <div id="detail-head"></div>
    <div id="view">
      <div class="controls">
        <select id="g-contig" title="Contig"></select>
        <input type="search" id="g-range" placeholder="start-end, position or gene">
        <button class="btn" id="g-out" title="Zoom out">−</button>
        <button class="btn" id="g-in" title="Zoom in">+</button>
        <button class="btn" id="g-fit">fit feature</button>
        <button class="btn" id="g-all">whole contig</button>
        <span class="count" id="g-info"></span>
      </div>
      <div class="map" id="g-overview"></div>
      <div class="map" id="g-main"></div>
      <div class="legend"><span class="plus">forward strand insertion</span><span class="minus">reverse strand insertion</span>
        <span class="band">selected feature</span><span class="unanalysed">not analysed</span>
        <span class="called">Essential / Depleted</span><span class="other">Non-Essential / Not depleted</span>
        <span class="untestable">Untestable</span><span class="not_assayable">Not assayable</span></div>
      <p class="hint">Drag to move, scroll to zoom, click the overview to jump; click a feature or a stretch to select it.
        Insertions vs expected: each tested stretch, up when it has more insertions than expected, down when fewer
        (log scale); zoomed in, labelled insertions / expected.</p>
    </div>
    <div id="detail-body"></div>
  </section>
  <section id="tab-report" hidden><pre id="report"></pre></section>
  <section id="tab-plots" hidden><div class="plots" id="plots"></div></section>
</main>
<div id="tip" hidden></div>
<script id="data" type="application/json">__DATA__</script>
<script>
"use strict";
window.addEventListener("error", e => { const box = document.getElementById("error"); box.hidden = false; box.textContent = "Page error: " + e.message; });
const D = JSON.parse(document.getElementById("data").textContent);
const N = D.names, F = D.features, V = D.verbose;
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
const num = v => (v === "" || v === "N/A" || v === undefined || v === null) ? NaN : Number(v);
const thousands = n => Number(n).toLocaleString("en-US");
const strandName = s => ({"+": "forward strand", "-": "reverse strand"})[s] || "no strand";
const expected = v => isNaN(v) ? "N/A" : v.toFixed(1);
const PAGE = 400;

function show(value) {  // long decimals shortened for display
  const n = num(value);
  if (!isNaN(n) && /\.\d{5,}|e-/i.test(value)) return n === 0 ? "0" : (Math.abs(n) < 1e-3 ? n.toExponential(2) : n.toPrecision(3));
  return value;
}
function style(label) {
  if (N.called.includes(label)) return "called";
  if (label === N.untestable) return "untestable";
  if (label === N.not_assayable) return "not_assayable";
  return "other";
}

// ---- header and tabs
$("title").innerHTML = `tnseeker · ${esc(D.name)}<small>${esc(D.version)}</small>`;
const tabs = [...document.querySelectorAll("nav button")], onShow = {};
let activeTab = null;
function openTab(name) {
  activeTab = name;
  tabs.forEach(b => b.setAttribute("aria-selected", b.dataset.tab === name));
  for (const t of ["features", "report", "plots"]) $("tab-" + t).hidden = t !== name;
  if (onShow[name]) onShow[name]();
}
tabs.forEach(b => b.addEventListener("click", () => openTab(b.dataset.tab)));
$("report").textContent = D.report || "No final_report.txt in the output folder.";
$("plots").innerHTML = D.plots.length ? D.plots.map(p =>
  `<figure><img src="${p.src}" alt="${esc(p.name)}" loading="lazy"><figcaption>${esc(p.name)}</figcaption></figure>`).join("")
  : '<p class="empty">No plots in the output folder.</p>';

// ---- insertions: positions decoded once per contig
const INS = {};
for (const [contig, v] of Object.entries(D.insertions)) {
  const pos = new Float64Array(v.step.length);
  let p = 0;
  for (let k = 0; k < v.step.length; k++) { p += v.step[k]; pos[k] = p; }
  INS[contig] = {pos, reads: v.reads, strand: v.strand,  // the barcode values only for runs with --barcodes
                 barcodes: v.barcodes, bcReads: v.barcode_reads, main: v.main, mainReads: v.main_reads,
                 mainSites: v.main_sites};
}
function lowerBound(a, x) { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (a[m] < x) lo = m + 1; else hi = m; } return lo; }

// ---- tooltip
const tip = $("tip");
function tipAt(e, html) {
  if (!html) { tip.hidden = true; return; }
  tip.innerHTML = html; tip.hidden = false;
  tip.style.left = Math.min(e.clientX + 14, window.innerWidth - tip.offsetWidth - 8) + "px";
  tip.style.top = (e.clientY + 14) + "px";
}

if (!F) {
  tabs[0].hidden = true;
  openTab("report");
  $("summary").textContent = "No essentiality results in the output folder.";
} else {
  setUp();
}

function setUp() {
  const col = name => F.columns.indexOf(name);
  const C = {id: col(N.id), name: col(N.name), strand: col(N.strand), contig: col(N.contig), start: col(N.start),
             end: col(N.end), length: col(N.length), product: col(N.product), call: col(N.call), q: col(N.q),
             notes: col(N.notes)};
  const rows = F.rows, isRegion = r => r[C.id].startsWith("IR_");
  const index = new Map(rows.map((r, i) => [r[C.id], i]));
  const byName = new Map();
  rows.forEach((r, i) => { for (const k of [r[C.id], r[C.name]]) if (k && !byName.has(k.toLowerCase())) byName.set(k.toLowerCase(), i); });
  const vcol = name => V ? V.columns.indexOf(name) : -1;
  const S = {start: vcol(N.stretch_start), end: vcol(N.stretch_end), call: vcol(N.stretch_call),
             ins: vcol(N.stretch_insertions), exp: vcol(N.stretch_expected)};
  const mapped = C.start >= 0 && C.end >= 0 && C.contig >= 0;

  // features and stretches per contig, by position; contig lengths
  const BY_CONTIG = {}, STRETCHES = {}, LEN = {};
  function stretchesOf(j) {
    if (!V || S.start < 0) return [];
    return (V.rows[rows[j][C.id]] || []).map(s => ({s: +s[S.start], e: +s[S.end], ins: num(s[S.ins]), exp: num(s[S.exp]),
      call: s[S.call], j})).filter(s => !isNaN(s.s) && !isNaN(s.e));
  }
  if (mapped) {
    rows.forEach((r, j) => {
      (BY_CONTIG[r[C.contig]] = BY_CONTIG[r[C.contig]] || []).push(j);
      (STRETCHES[r[C.contig]] = STRETCHES[r[C.contig]] || []).push(...stretchesOf(j));
    });
    for (const c of Object.keys(BY_CONTIG)) {
      BY_CONTIG[c].sort((x, y) => +rows[x][C.start] - +rows[y][C.start]);
      STRETCHES[c].sort((x, y) => x.s - y.s);
      const last = INS[c] ? INS[c].pos[INS[c].pos.length - 1] : 1;
      LEN[c] = D.contigs[c] || Math.max(last, ...BY_CONTIG[c].map(j => +rows[j][C.end]));
    }
  }
  $("view").hidden = !mapped;

  // summary and call filter
  const counts = Object.fromEntries(N.calls.map(k => [k, 0]));
  rows.forEach(r => counts[r[C.call]] = (counts[r[C.call]] || 0) + 1);
  for (const k of N.calls) if (!counts[k]) delete counts[k];
  $("summary").innerHTML = `${thousands(rows.length)} features: ` +
    Object.entries(counts).map(([k, n]) => `<b>${thousands(n)}</b> ${esc(k)}`).join(" · ");
  $("call").innerHTML += Object.keys(counts).map(k => `<option>${esc(k)}</option>`).join("");

  // ================================================================ table
  let sortCol = -1, sortDir = 1, limit = PAGE, current = -1, order = [];
  const numeric = F.columns.map((_, j) => rows.slice(0, 200).some(r => r[j] !== "" && r[j] !== "N/A")
    && rows.slice(0, 200).every(r => r[j] === "" || r[j] === "N/A" || !isNaN(num(r[j]))));
  function compare(a, b, j) {
    const missA = a === "" || a === "N/A", missB = b === "" || b === "N/A";
    if (missA || missB) return missA === missB ? 0 : missA ? 1 : -1;  // empty always last
    return sortDir * (numeric[j] ? num(a) - num(b) : a.localeCompare(b));
  }
  function filter() {
    const text = $("search").value.trim().toLowerCase(), call = $("call").value, kind = $("kind").value,
          noted = $("noted").checked;
    order = [];
    rows.forEach((r, i) => {
      if (call && r[C.call] !== call) return;
      if (kind === "genes" && isRegion(r) || kind === "regions" && !isRegion(r)) return;
      if (noted && !r[C.notes]) return;
      if (text && !`${r[C.id]} ${r[C.name]} ${r[C.product]}`.toLowerCase().includes(text)) return;
      order.push(i);
    });
    if (sortCol >= 0) order.sort((a, b) => compare(rows[a][sortCol], rows[b][sortCol], sortCol));
    limit = PAGE;
    drawTable();
  }
  function drawTable() {
    $("table").tHead.innerHTML = "<tr>" + F.columns.map((c, j) =>
      `<th data-j="${j}">${esc(c)}${j === sortCol ? ` <span class="dir">${sortDir > 0 ? "▲" : "▼"}</span>` : ""}` +
      `<span class="grip" data-j="${j}" title="Drag to resize the column; double-click: automatic widths"></span></th>`).join("") + "</tr>";
    $("table").tBodies[0].innerHTML = order.slice(0, limit).map(i =>
      `<tr data-i="${i}"${i === current ? ' class="selected"' : ""}>` + rows[i].map((v, j) => {
        const cls = numeric[j] ? "num" : (j === C.notes || j === C.product) ? "long" : "";
        const text = j === C.call ? `<span class="badge ${style(v)}">${esc(v)}</span>` : esc(show(v));
        return `<td class="${cls}" title="${esc(v)}">${text}</td>`;
      }).join("") + "</tr>").join("");
    $("count").innerHTML = `${thousands(order.length)} of ${thousands(rows.length)} features` +
      (order.length > limit ? ` · showing ${thousands(limit)} <button class="link" id="more">show all</button>` : "");
    if ($("more")) $("more").onclick = () => { limit = Infinity; drawTable(); };
  }
  // column widths: drag the grip at the right edge of a header (the table then keeps fixed widths, starting from
  // the automatic ones); double-click a grip for automatic widths again
  let columnWidths = null, columnDrag = null;
  function applyColumnWidths() {
    const table = $("table");
    let group = table.querySelector("colgroup");
    if (!columnWidths) {
      if (group) group.remove();
      table.classList.remove("fixed");
      table.style.width = "";
      return;
    }
    if (!group) { group = document.createElement("colgroup"); table.insertBefore(group, table.tHead); }
    group.innerHTML = columnWidths.map(w => `<col style="width:${w.toFixed(1)}px">`).join("");
    table.style.width = columnWidths.reduce((a, b) => a + b, 0).toFixed(1) + "px";
    table.classList.add("fixed");
  }
  $("table").tHead.addEventListener("pointerdown", e => {
    const grip = e.target.closest(".grip"); if (!grip) return;
    e.preventDefault(); e.stopPropagation();
    if (!columnWidths) { columnWidths = [...$("table").tHead.rows[0].cells].map(th => th.getBoundingClientRect().width); applyColumnWidths(); }
    columnDrag = {j: +grip.dataset.j, x: e.clientX, w: columnWidths[+grip.dataset.j], grip};
    grip.classList.add("active");
    try { grip.setPointerCapture(e.pointerId); } catch (_) { /* no active pointer (e.g. a synthetic event) */ }
  });
  $("table").tHead.addEventListener("pointermove", e => {
    if (!columnDrag) return;
    columnWidths[columnDrag.j] = Math.max(36, columnDrag.w + e.clientX - columnDrag.x);
    applyColumnWidths();
  });
  const endColumnDrag = () => { if (columnDrag) { columnDrag.grip.classList.remove("active"); columnDrag = null; } };
  $("table").tHead.addEventListener("pointerup", endColumnDrag);
  $("table").tHead.addEventListener("pointercancel", endColumnDrag);
  $("table").tHead.addEventListener("dblclick", e => { if (e.target.closest(".grip")) { columnWidths = null; applyColumnWidths(); } });

  $("table").tHead.addEventListener("click", e => {
    if (e.target.closest(".grip")) return;  // the end of a resize, not a sort
    const th = e.target.closest("th"); if (!th) return;
    const j = +th.dataset.j;
    sortDir = sortCol === j ? -sortDir : 1; sortCol = j;
    filter();
  });
  $("table").tBodies[0].addEventListener("click", e => {
    const tr = e.target.closest("tr"); if (tr) select(+tr.dataset.i, {scroll: false});
  });
  for (const id of ["search", "call", "kind", "noted"]) $(id).addEventListener("input", filter);

  // ================================================================ the selected feature
  // fit: zoom the view to the feature (from the table, previous / next); a click in the view keeps the view
  function select(i, {fit = true, scroll = true} = {}) {
    current = i;
    const at = order.indexOf(i);
    if (at >= limit) { limit = at + PAGE; drawTable(); }
    document.querySelectorAll("#table tr.selected").forEach(tr => tr.classList.remove("selected"));
    const tr = document.querySelector(`#table tr[data-i="${i}"]`);
    if (tr) { tr.classList.add("selected"); if (scroll) centerRow(tr); }
    history.replaceState(null, "", "#" + encodeURIComponent(rows[i][C.id]));
    drawDetail();
    if (!mapped) return;
    if (fit) fitFeature(); else requestDraw();
  }
  // the table row in the middle of the table's visible part, below its sticky header; only the table scrolls
  function centerRow(tr) {
    const box = tr.closest(".tablewrap"), header = box.querySelector("thead").getBoundingClientRect().height;
    const row = tr.getBoundingClientRect(), middle = box.getBoundingClientRect().top + header + (box.clientHeight - header) / 2;
    box.scrollTop += row.top + row.height / 2 - middle;
  }
  function step(by) {  // through the filtered, sorted list; in genome order when the feature is not in it
    if (current < 0) return;
    const at = order.indexOf(current);
    if (at >= 0) { const next = order[at + by]; if (next !== undefined) select(next); }
    else select(Math.min(rows.length - 1, Math.max(0, current + by)));
  }
  function drawDetail() {
    const r = rows[current], stretches = V && V.rows[r[C.id]] || [];
    $("detail-head").innerHTML = `
      <div class="dhead"><h2>${esc(r[C.name] || r[C.id])}</h2>
        <span class="badge ${style(r[C.call])}">${esc(r[C.call])}</span>
        <span>q-value ${esc(show(r[C.q]))}</span>
        <div class="dnav"><button class="btn" id="prev" title="Previous feature (←)">← previous</button>
          <button class="btn" id="next" title="Next feature (→)">next →</button></div></div>
      <div class="dsub">${esc(r[C.id])}${r[C.product] ? " · " + esc(r[C.product]) : ""} · ${esc(r[C.contig])}:
        ${thousands(r[C.start])}–${thousands(r[C.end])} (${strandName(r[C.strand])}, ${thousands(r[C.length])} bp)</div>`;
    $("prev").onclick = () => step(-1);
    $("next").onclick = () => step(1);

    const header = new Set([N.id, N.name, N.strand, N.contig, N.start, N.end, N.length, N.product, N.call, N.q]);
    const stretchColumns = new Set(N.stretch);
    const columns = (V ? V.order : F.columns).filter(c => !header.has(c) && !stretchColumns.has(c) && c !== N.notes)
      .concat(F.columns.includes(N.notes) ? [N.notes] : []);
    const value = c => F.columns.includes(c) ? r[F.columns.indexOf(c)] : (stretches[0] || [])[V.columns.indexOf(c)];
    const facts = columns.map(c => `<div class="${c === N.notes ? "wide" : ""}"><dt>${esc(c)}</dt><dd>${esc(show(value(c) || "—"))}</dd></div>`).join("");
    const shownStretch = V ? V.columns.filter(c => stretchColumns.has(c)) : [];
    const stretchTable = stretches.length ? `<h3>Tested stretches</h3><div class="tablewrap" style="max-height:none"><table><thead><tr>` +
      shownStretch.map(c => `<th style="cursor:default">${esc(c)}</th>`).join("") + "</tr></thead><tbody>" +
      stretches.map(s => "<tr>" + shownStretch.map(c => {
        const v = s[V.columns.indexOf(c)];
        return c === N.stretch_call ? `<td><span class="badge ${style(v)}">${esc(v)}</span></td>`
          : `<td class="${isNaN(num(v)) ? "" : "num"}" title="${esc(v)}">${esc(show(v))}</td>`;
      }).join("") + "</tr>").join("") + "</tbody></table></div>" : "";
    $("detail-body").innerHTML = `<dl class="facts">${facts}</dl>${stretchTable}`;
  }
  document.addEventListener("keydown", e => {
    if (e.target.closest("input, select, textarea") || activeTab !== "features") return;
    if (e.key === "ArrowRight") { step(1); e.preventDefault(); }
    if (e.key === "ArrowLeft") { step(-1); e.preventDefault(); }
  });

  // ================================================================ the view: tracks
  const GL = 96;  // left margin, for the track names
  const Y = {mid: 92, h: 62, oe: 196, oeH: 26, feat: 238, featH: 14, label: 266, axis: 276, height: 298};
  function scaleOf(a, b, PW) { const n = b - a + 1; return {a, b, n, L: GL, PW, bp: n / PW, edge: p => GL + (p - a) / n * PW}; }
  function axis(sc, y) {
    const raw = sc.n / (sc.PW / 110), mag = 10 ** Math.floor(Math.log10(raw));
    const step = [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw);
    let svg = `<line class="rule" x1="${sc.L}" x2="${sc.L + sc.PW}" y1="${y}" y2="${y}"/>`;
    for (let t = Math.ceil(sc.a / step) * step; t <= sc.b; t += step) {
      const x = (sc.edge(t) + sc.edge(t + 1)) / 2, label = thousands(t);
      svg += `<line class="rule" x1="${x.toFixed(1)}" x2="${x.toFixed(1)}" y1="${y}" y2="${y + 4}"/>`;
      if (x + label.length * 3.3 <= sc.L + sc.PW + 12)  // labels that would be cut at the right edge are left out
        svg += `<text x="${x.toFixed(1)}" y="${y + 16}" text-anchor="middle">${label}</text>`;
    }
    return svg;
  }
  // insertions in view: forward strand up, reverse strand down; one tick per insertion (height: log reads)
  // or, zoomed out, bars of unique insertions per bin
  function insertionTrack(sc, contig, binned) {
    const ins = INS[contig], out = {svg: "", binned, count: 0, note: "no insertions in view"}, mid = Y.mid, h = Y.h;
    if (!ins) return out;
    const first = lowerBound(ins.pos, sc.a), last = lowerBound(ins.pos, sc.b + 1);
    Object.assign(out, {ins, first, last, count: last - first});
    if (!binned) {
      let maxLog = 1, up = "", down = "";
      for (let k = first; k < last; k++) maxLog = Math.max(maxLog, Math.log10(ins.reads[k] + 1));
      for (let k = first; k < last; k++) {
        const x = ((sc.edge(ins.pos[k]) + sc.edge(ins.pos[k] + 1)) / 2).toFixed(1);
        const t = Math.max(2, h * Math.log10(ins.reads[k] + 1) / maxLog).toFixed(1);
        if (ins.strand[k] === "-") down += `M${x} ${mid + 1}v${t}`; else up += `M${x} ${mid - 1}v-${t}`;
      }
      out.svg = `<path class="plus" d="${up}"/><path class="minus" d="${down}"/>`;
      out.note = `height: reads (log scale), largest ${thousands(Math.round(10 ** maxLog - 1))}`;
      return out;
    }
    const binBp = Math.max(1, Math.ceil(sc.bp * 2)), bins = Math.ceil(sc.n / binBp);
    const plus = new Int32Array(bins), minus = new Int32Array(bins);
    // with barcodes: barcodes per bin, summed over its insertions
    const plusB = ins.barcodes ? new Float64Array(bins) : null, minusB = ins.barcodes ? new Float64Array(bins) : null;
    for (let k = first; k < last; k++) {
      const i = Math.floor((ins.pos[k] - sc.a) / binBp), reverse = ins.strand[k] === "-";
      (reverse ? minus : plus)[i]++;
      if (plusB) (reverse ? minusB : plusB)[i] += ins.barcodes[k];
    }
    let top = 1;
    for (let i = 0; i < bins; i++) top = Math.max(top, plus[i], minus[i]);
    let up = "", down = "";
    for (let i = 0; i < bins; i++) {
      const x1 = sc.edge(sc.a + i * binBp), w = Math.max(0.6, sc.edge(Math.min(sc.b + 1, sc.a + (i + 1) * binBp)) - x1 - 0.3).toFixed(1);
      if (plus[i]) up += `M${x1.toFixed(1)} ${mid - 1}h${w}v-${(h * plus[i] / top).toFixed(1)}h-${w}z`;
      if (minus[i]) down += `M${x1.toFixed(1)} ${mid + 1}h${w}v${(h * minus[i] / top).toFixed(1)}h-${w}z`;
    }
    out.svg = `<path class="bar-plus" d="${up}"/><path class="bar-minus" d="${down}"/>`;
    Object.assign(out, {binBp, plus, minus, plusB, minusB});
    out.note = `bars: unique insertions per ${thousands(binBp)} bp, largest ${thousands(top)}`;
    return out;
  }
  // bars of a track, coloured by call: one by one when zoomed in (with labels), merged when zoomed out;
  // the selected feature's always one by one, outlined, on top
  function bars(sc, items, y, h, detailed, label) {
    const merged = {};
    let svg = "", onTop = "";
    for (const it of items) {
      const x1 = sc.edge(Math.max(it.s, sc.a)), x2 = sc.edge(Math.min(it.e, sc.b) + 1), w = x2 - x1, kind = style(it.call);
      const yy = it.thin ? y + 4 : y, hh = it.thin ? h - 8 : h, selected = it.j === current;
      if (!detailed && !selected) {
        const ww = Math.max(0.6, w).toFixed(1);
        merged[kind] = (merged[kind] || "") + `M${x1.toFixed(1)} ${yy}h${ww}v${hh}h-${ww}z`;
        continue;
      }
      let shape;
      if (it.arrow && w > 4) {
        const head = Math.min(8, w / 2), y1 = y + h, ym = y + h / 2;
        const points = it.arrow === "-" ? [[x2, y], [x1 + head, y], [x1, ym], [x1 + head, y1], [x2, y1]]
                                        : [[x1, y], [x2 - head, y], [x2, ym], [x2 - head, y1], [x1, y1]];
        shape = `<polygon class="${kind}${selected ? " selected" : ""}" points="${points.map(p => p[0].toFixed(1) + "," + p[1].toFixed(1)).join(" ")}"/>`;
      } else {
        const gap = w > 3 ? 0.5 : 0;
        shape = `<rect class="${kind}${selected ? " selected" : ""}" x="${(x1 + gap).toFixed(1)}" y="${yy}" width="${Math.max(0.6, w - 2 * gap).toFixed(1)}" height="${hh}" rx="${it.thin ? 0 : 2}"/>`;
      }
      shape += label(it, x1, w, kind);
      if (selected) onTop += shape; else svg += shape;
    }
    for (const [kind, d] of Object.entries(merged)) svg = `<path class="${kind}" d="${d}"/>` + svg;
    return svg + onTop;
  }
  // every tested stretch in view, coloured by call: insertions against expected insertions (log2, clipped
  // at 16-fold), up when more, down when fewer; zoomed in, labelled "insertions / expected" on the free side;
  // the selected feature's stretches outlined
  function ratioTrack(sc, contig) {
    const shown = (STRETCHES[contig] || []).filter(s => s.e >= sc.a && s.s <= sc.b);
    const detailed = sc.bp <= 40, mid = Y.oe, h = Y.oeH, merged = {};
    let onTop = "", labels = "";
    for (const s of shown) {
      const x1 = sc.edge(Math.max(s.s, sc.a)), w = sc.edge(Math.min(s.e, sc.b) + 1) - x1, kind = style(s.call);
      const gap = detailed && w > 3 ? 0.5 : 0, ww = Math.max(0.6, w - 2 * gap).toFixed(1);
      let y, t, v = 0;
      if (kind === "not_assayable" || isNaN(s.exp) || isNaN(s.ins)) { y = mid - 4; t = 8; }
      else {
        v = Math.max(-4, Math.min(4, Math.log2((s.ins + 0.5) / (s.exp + 0.5))));
        t = Math.max(1, Math.abs(v) / 4 * h); y = v >= 0 ? mid - t : mid;
      }
      const d = `M${(x1 + gap).toFixed(1)} ${y.toFixed(1)}h${ww}v${t.toFixed(1)}h-${ww}z`;
      if (s.j === current) onTop += `<path class="${kind} selected" d="${d}"/>`;
      else merged[kind] = (merged[kind] || "") + d;
      if (detailed && kind !== "not_assayable") {
        let text = `${s.ins} / ${expected(s.exp)}`;
        if (w > (text.length + 11) * 6 + 10) text += " insertions";
        if (w > text.length * 6 + 10)
          labels += `<text class="label" x="${(x1 + w / 2).toFixed(1)}" y="${v < 0 ? mid - 5 : mid + 13}" text-anchor="middle">${esc(text)}</text>`;
      }
    }
    let svg = `<line class="rule" x1="${sc.L}" x2="${sc.L + sc.PW}" y1="${mid}" y2="${mid}"/>`;
    for (const [kind, d] of Object.entries(merged)) svg += `<path class="${kind}" d="${d}"/>`;
    return {svg: svg + onTop + labels, shown};
  }
  function featureTrack(sc, contig) {
    const near = (BY_CONTIG[contig] || []).filter(j => +rows[j][C.end] >= sc.a && +rows[j][C.start] <= sc.b);
    const items = near.map(j => ({s: +rows[j][C.start], e: +rows[j][C.end], call: rows[j][C.call], j, thin: isRegion(rows[j]),
                                  arrow: isRegion(rows[j]) ? null : rows[j][C.strand]}));
    const svg = bars(sc, items, Y.feat, Y.featH, sc.bp <= 40, (it, x1, w) => {
      const name = rows[it.j][C.name] || "";
      return !it.thin && name && w > name.length * 6.5 + 6 ? `<text class="label" x="${(x1 + w / 2).toFixed(1)}" y="${Y.label}" text-anchor="middle">${esc(name)}</text>` : "";
    });
    return {svg, near};
  }

  // barcodes of insertion k, for its tooltip (runs with --barcodes): how many, reads with and without one,
  // and the barcode with most reads
  function barcodeLines(ins, k) {
    if (!ins.barcodes) return "";
    const n = ins.barcodes[k], plural = (x, word) => `${thousands(x)} ${word}${x === 1 ? "" : "s"}`;
    let html = ` · ${plural(n, "barcode")}<br>${thousands(ins.bcReads[k])} with a barcode, ${thousands(ins.reads[k] - ins.bcReads[k])} without`;
    if (n) {
      const sites = ins.mainSites[k];
      html += `<br>main: <span class="seq">${esc(ins.main[k])}</span> (${plural(ins.mainReads[k], "read")})` +
        `<br>main barcode found ${sites > 1 ? `at ${thousands(sites)} sites (this one included)` : "at this site only"}`;
    }
    return html;
  }

  // what is under the pointer: html for the tooltip, and the feature a click selects (j)
  function describe(view, mx, my) {
    const sc = view.sc;
    if (mx < sc.L || mx > sc.L + sc.PW) return null;
    const pos = Math.min(sc.b, Math.floor(sc.a + (mx - sc.L) * sc.bp)), here = {pos, html: `position ${thousands(pos)}`};
    const named = f => esc(f[C.name] || f[C.id]);
    const at = p => view.near.filter(j => +rows[j][C.start] <= p && p <= +rows[j][C.end]);
    if (my < Y.mid + Y.h + 8) {
      const t = view.ins;
      if (!t.ins) return here;
      if (t.binned) {
        const i = Math.floor((pos - sc.a) / t.binBp), s = sc.a + i * t.binBp, e = Math.min(sc.b, s + t.binBp - 1);
        const bc = sums => sums ? `, ${thousands(sums[i] || 0)} barcodes` : "";
        return {pos, html: `<b>${thousands(s)}–${thousands(e)}</b><br>${thousands(t.plus[i] || 0)} insertions on the forward strand${bc(t.plusB)}` +
          `<br>${thousands(t.minus[i] || 0)} on the reverse strand${bc(t.minusB)}` +
          (t.plusB ? `<br><span class="muted">barcodes summed over the insertions</span>` : "")};
      }
      const strand = my < Y.mid ? "+" : "-", reach = 5 * sc.bp;
      let best = -1;
      for (let k = t.first; k < t.last; k++) if (t.ins.strand[k] === strand && Math.abs(t.ins.pos[k] - pos) <= reach &&
        (best < 0 || Math.abs(t.ins.pos[k] - pos) < Math.abs(t.ins.pos[best] - pos))) best = k;
      if (best < 0) return here;
      const p = t.ins.pos[best], s = t.ins.strand[best];
      const gene = at(p).find(j => !isRegion(rows[j]) && (rows[j][C.strand] === "+" || rows[j][C.strand] === "-"));
      const relation = gene === undefined ? "" : `<br>${s === rows[gene][C.strand] ? "sense" : "antisense"} in ${named(rows[gene])}`;
      return {pos, html: `<b>${thousands(p)}</b> · ${strandName(s)}${relation}<br>${thousands(t.ins.reads[best])} reads` +
        barcodeLines(t.ins, best)};
    }
    if (my >= Y.oe - Y.oeH - 2 && my <= Y.oe + Y.oeH + 2) {
      const s = view.stretches.find(s => s.s <= pos && pos <= s.e);
      if (s) return {pos, j: s.j, html: `<b>${named(rows[s.j])}</b> · ${esc(s.call)}<br>${thousands(s.s)}–${thousands(s.e)}<br>` +
        `${isNaN(s.ins) ? "N/A" : s.ins} insertions, ${expected(s.exp)} expected` + (s.j !== current ? "<br>click to select" : "")};
    }
    if (my >= Y.feat - 2 && my <= Y.label + 4) {
      const hits = at(pos), j = hits.find(j => !isRegion(rows[j])) ?? hits[0];
      if (j !== undefined) {
        const f = rows[j];
        return {pos, j, html: `<b>${named(f)}</b> · ${esc(f[C.call])}<br>${thousands(f[C.start])}–${thousands(f[C.end])}, ${strandName(f[C.strand])}` +
          (j !== current ? "<br>click to select" : "")};
      }
    }
    return here;
  }
  function pointerIn(box, e) {
    const svg = box.querySelector("svg");
    if (!svg) return null;
    const r = svg.getBoundingClientRect();
    return {mx: e.clientX - r.left, my: e.clientY - r.top};
  }
  function hit(box, view, e) {
    const p = view && pointerIn(box, e), d = p && describe(view, p.mx, p.my);
    return d ? Object.assign(d, p) : null;
  }

  // ================================================================ the view: position, drawing, interaction
  const contigs = Object.keys(BY_CONTIG), G = {contig: null, a: 1, b: 1};
  const OY = {base: 40, h: 32, tick: 46, tickH: 10, axis: 62, height: 82};
  let view = null, overview = null, overviewKey = null, pending = false;
  $("g-contig").innerHTML = contigs.map(c => `<option>${esc(c)}</option>`).join("");

  function setRange(a, b) {
    const len = LEN[G.contig], span = Math.min(len, Math.max(100, Math.round(b - a + 1)));
    G.a = Math.min(Math.max(1, Math.round(a)), len - span + 1);
    G.b = G.a + span - 1;
  }
  function setContig(contig) { if (contig !== G.contig) { G.contig = contig; $("g-contig").value = contig; overviewKey = null; } }
  function requestDraw() {
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => { pending = false; if (activeTab === "features" && G.contig) drawView(); });
  }
  onShow.features = requestDraw;
  function fitFeature() {
    const r = rows[current], s = +r[C.start], e = +r[C.end], flank = Math.max(300, Math.round((e - s + 1) / 4));
    setContig(r[C.contig]);
    setRange(s - flank, e + flank);
    requestDraw();
  }
  function zoom(factor, centre) {
    const span = (G.b - G.a + 1) * factor, at = centre === undefined ? (G.a + G.b) / 2 : centre;
    const left = centre === undefined ? 0.5 : (at - G.a) / (G.b - G.a + 1);
    setRange(at - left * span, at - left * span + span - 1);
    requestDraw();
  }

  function drawView() {
    const box = $("g-main"), W = Math.max(560, box.clientWidth), sc = scaleOf(G.a, G.b, W - GL - 14), contig = G.contig;
    const top = Y.mid - Y.h - 6, tall = 2 * Y.h + 12, clip = p => sc.edge(Math.min(Math.max(p, sc.a), sc.b + 1));
    let marks = "";
    if (current >= 0 && rows[current][C.contig] === contig) {  // the selected feature and its parts that were not analysed
      const r = rows[current], start = +r[C.start], end = +r[C.end], own = stretchesOf(current);
      if (end >= sc.a && start <= sc.b) {
        marks += `<rect class="band" x="${clip(start).toFixed(1)}" y="${top}" width="${(clip(end + 1) - clip(start)).toFixed(1)}" height="${tall}"/>`;
        if (own.length) {
          const first = Math.min(...own.map(s => s.s)), last = Math.max(...own.map(s => s.e));
          for (const [s, e] of [[start, first - 1], [last + 1, end]]) if (e >= s && e >= sc.a && s <= sc.b)
            marks += `<rect class="unanalysed" x="${clip(s).toFixed(1)}" y="${top}" width="${(clip(e + 1) - clip(s)).toFixed(1)}" height="${tall}"/>`;
        }
      }
    }
    const ins = insertionTrack(sc, contig, sc.bp > 12), stretches = ratioTrack(sc, contig), feats = featureTrack(sc, contig);
    box.innerHTML = `<svg width="${W}" height="${Y.height}" role="img" aria-label="Insertions, tested stretches and features of ${esc(contig)}">
      ${marks}${ins.svg}<line class="rule" x1="${sc.L}" x2="${sc.L + sc.PW}" y1="${Y.mid}" y2="${Y.mid}"/>
      <text x="6" y="${Y.mid - Y.h / 2}">forward strand</text><text x="6" y="${Y.mid + Y.h / 2 + 4}">reverse strand</text>
      <text x="${sc.L + sc.PW}" y="12" text-anchor="end">${thousands(ins.count)} insertions in view · ${ins.note}</text>
      <text x="6" y="${Y.oe - 3}">insertions vs</text><text x="6" y="${Y.oe + 10}">expected</text>
      <text x="${GL - 6}" y="${Y.oe - Y.oeH + 8}" text-anchor="end">16×</text>
      <text x="${GL - 6}" y="${Y.oe + Y.oeH}" text-anchor="end">1/16</text>${stretches.svg}
      <text x="6" y="${Y.feat + 11}">features</text>${feats.svg}
      ${axis(sc, Y.axis)}
      <line class="cross" x1="0" x2="0" y1="${top}" y2="${Y.feat + Y.featH}" visibility="hidden"/></svg>`;
    view = {sc, ins, stretches: stretches.shown, near: feats.near};
    $("g-range").value = `${thousands(G.a)}-${thousands(G.b)}`;
    $("g-info").textContent = `${thousands(sc.n)} bp in view`;
    drawOverview(W);
  }
  // the whole contig: insertion density, Essential features, and the part in view
  function drawOverview(W) {
    const box = $("g-overview"), contig = G.contig, len = LEN[contig];
    if (overviewKey !== contig + "|" + W) {
      overviewKey = contig + "|" + W;
      const sc = scaleOf(1, len, W - GL - 14), ins = INS[contig];
      const binBp = Math.max(1, Math.ceil(sc.bp * 2)), bins = Math.ceil(len / binBp), density = new Int32Array(bins);
      if (ins) for (let k = 0; k < ins.pos.length; k++) density[Math.min(bins - 1, Math.floor((ins.pos[k] - 1) / binBp))]++;
      let top = 1, columns = "", ticks = "";
      for (let i = 0; i < bins; i++) top = Math.max(top, density[i]);
      for (let i = 0; i < bins; i++) if (density[i]) {
        const x1 = sc.edge(1 + i * binBp), w = Math.max(0.6, sc.edge(Math.min(len + 1, 1 + (i + 1) * binBp)) - x1).toFixed(1);
        columns += `M${x1.toFixed(1)} ${OY.base}h${w}v-${(OY.h * density[i] / top).toFixed(1)}h-${w}z`;
      }
      for (const j of BY_CONTIG[contig]) if (style(rows[j][C.call]) === "called")
        ticks += `M${((sc.edge(+rows[j][C.start]) + sc.edge(+rows[j][C.end] + 1)) / 2).toFixed(1)} ${OY.tick}v${OY.tickH}`;
      box.innerHTML = `<svg width="${W}" height="${OY.height}" role="img" aria-label="Overview of ${esc(contig)}">
        <text x="6" y="${OY.base - 8}">insertions</text><text x="6" y="${OY.tick + 9}">Essential</text>
        <path class="bar-all" d="${columns}"/><path class="tick-called" d="${ticks}"/>${axis(sc, OY.axis)}
        <rect class="viewport" id="g-viewport" x="0" width="0" y="2" height="${OY.tick + OY.tickH}"/></svg>`;
      overview = sc;
    }
    const x1 = overview.edge(G.a), x2 = overview.edge(G.b + 1), v = $("g-viewport");
    v.setAttribute("x", x1.toFixed(1)); v.setAttribute("width", Math.max(2, x2 - x1).toFixed(1));
  }

  // drag to move, wheel to zoom, hover for details, click to select; the overview jumps
  const main = $("g-main");
  let drag = null, overviewDrag = false;
  main.addEventListener("pointerdown", e => {
    if (e.button !== 0) return;
    drag = {x: e.clientX, a: G.a, b: G.b, moved: false};
    main.setPointerCapture(e.pointerId);
  });
  main.addEventListener("pointermove", e => {
    if (!drag) {
      const h = hit(main, view, e), cross = main.querySelector(".cross");
      tipAt(e, h && h.html);
      if (cross) {
        cross.setAttribute("visibility", h ? "visible" : "hidden");
        if (h) { cross.setAttribute("x1", h.mx); cross.setAttribute("x2", h.mx); }
      }
      return;
    }
    const dx = e.clientX - drag.x;
    if (Math.abs(dx) > 3 && !drag.moved) { drag.moved = true; main.classList.add("grabbing"); }
    if (drag.moved) {
      const shift = -dx * view.sc.bp;
      setRange(drag.a + shift, drag.b + shift);
      tip.hidden = true;
      requestDraw();
    }
  });
  main.addEventListener("pointerup", e => {
    main.classList.remove("grabbing");
    const d = drag;
    drag = null;
    if (d && !d.moved) { const h = hit(main, view, e); if (h && h.j !== undefined && h.j !== current) select(h.j, {fit: false}); }
  });
  main.addEventListener("pointerleave", () => { tip.hidden = true; });
  main.addEventListener("wheel", e => {
    if (!view) return;
    e.preventDefault();
    const p = pointerIn(main, e), sc = view.sc;
    const at = sc.a + (Math.min(Math.max(p.mx, sc.L), sc.L + sc.PW) - sc.L) * sc.bp;
    zoom(Math.min(2, Math.max(0.5, Math.exp(e.deltaY * 0.002))), at);
  }, {passive: false});
  function jump(e) {
    const p = pointerIn($("g-overview"), e);
    if (!p || !overview) return;
    const at = overview.a + (p.mx - overview.L) * overview.bp, span = G.b - G.a + 1;
    setRange(at - span / 2, at + span / 2);
    requestDraw();
  }
  $("g-overview").addEventListener("pointerdown", e => { overviewDrag = true; $("g-overview").setPointerCapture(e.pointerId); jump(e); });
  $("g-overview").addEventListener("pointermove", e => { if (overviewDrag) jump(e); });
  $("g-overview").addEventListener("pointerup", () => { overviewDrag = false; });
  $("g-in").onclick = () => zoom(0.5);
  $("g-out").onclick = () => zoom(2);
  $("g-fit").onclick = () => { if (current >= 0) fitFeature(); };
  $("g-all").onclick = () => { setRange(1, LEN[G.contig]); requestDraw(); };
  $("g-contig").onchange = e => { setContig(e.target.value); setRange(1, LEN[G.contig]); requestDraw(); };
  // a range ("2,180,000-2,330,000"), a position (10 kb around it) or a gene name or ID (selected)
  function goToText(text) {
    const t = text.trim(), plain = t.replace(/,/g, "");
    let m = plain.match(/^(\d+)\s*(?:-|–|\.\.)\s*(\d+)$/);
    if (m) { setRange(Math.min(+m[1], +m[2]), Math.max(+m[1], +m[2])); return requestDraw(); }
    m = plain.match(/^\d+$/);
    if (m) { setRange(+plain - 5000, +plain + 5000); return requestDraw(); }
    const j = byName.get(t.toLowerCase());
    if (j !== undefined) select(j);
  }
  $("g-range").addEventListener("keydown", e => { if (e.key === "Enter") goToText(e.target.value); });
  let resizing;
  window.addEventListener("resize", () => { clearTimeout(resizing); resizing = setTimeout(requestDraw, 150); });

  // ---- start: the feature of the address (#ID), otherwise the first one
  filter();
  openTab("features");
  const wanted = index.get(decodeURIComponent(location.hash.slice(1)));
  select(wanted !== undefined ? wanted : 0);
}
</script>
</body>
</html>
"""


if __name__ == "__main__":
    print(build(os.path.abspath(sys.argv[1])))

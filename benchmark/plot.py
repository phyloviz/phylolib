#!/usr/bin/env python3
"""Draws the benchmark's results: time and peak memory against the number of samples, and the smallest Java heap.

Reads times.csv and heap.csv from the results folder and writes time, memory and heap figures there, each as PDF
(for the paper) and PNG. Runs that did not finish (timeout, out of memory, error) have no point; times.csv says why.
Needs matplotlib.
"""

import argparse
import csv
import os
import textwrap
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter  # noqa: E402

# categorical colours in a fixed order, one per series, checked for colour-blind readers
COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", "#0b9fbf",
           "#9a5b1e"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">"]
TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"

# panel titles: what each case runs
TITLES = {
    "mstreev2": "MSTree V2 (allelic profiles)",
    "goeburst": "goeBURST (allelic profiles)",
    "nj_profiles": "Neighbour-joining (allelic profiles)",
    "upgma_matrix": "UPGMA (distance matrix from a file)",
    "cluster_bounds_profiles": "cluster bounds, cutoff 10 (profiles)",
    "nj_sequences": "Neighbour-joining (sequences, TN93)",
    "nj_sequences_jc": "Neighbour-joining (sequences, Jukes-Cantor)",
    "me_nni_spr": "NJ + NNI + SPR (sequences)",
    "cluster_bounds_sequences": "cluster bounds, cutoff 12 (sequences)",
}


def style(ax):
    ax.set_xscale("log")
    ax.set_yscale("log")
    plain = FuncFormatter(lambda v, _: f"{v:g}")
    for axis, (low, high) in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
        # 1, 2 and 5 in each power of ten, or only the powers of ten when the axis spans more than four of them
        subs = (1, 2, 5) if high / low <= 1e4 else (1,)
        axis.set_major_locator(LogLocator(base=10, subs=subs))
        axis.set_major_formatter(plain)
        axis.set_minor_formatter(NullFormatter())
    ax.grid(True, which="major", color=GRID, linewidth=0.6)
    ax.tick_params(colors=MUTED, labelsize=7)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)


# each tool and number of threads keeps its colour in every figure; others take the colours after these
FIXED = [("PhyloLib", 1), ("PhyloLib", 2), ("PhyloLib", 4), ("GrapeTree", 1), ("GrapeTree", 2), ("FastME", 1),
         ("FastME", 2), ("SciPy", 1), ("DecentTree", 1), ("DecentTree", 2)]


def colour_index(key, order):
    if key in FIXED:
        return FIXED.index(key)
    others = [k for k in order if k not in FIXED]
    return len(FIXED) + others.index(key)


def series_order(rows):
    """PhyloLib first, then the reference tools, each by number of threads, so every panel uses the same colours."""
    keys = {(r["tool"], int(r["threads"])) for r in rows}
    return sorted(keys, key=lambda k: (k[0] != "PhyloLib", k[0], k[1]))


def small_multiples(rows, value, label, title, path, caption=""):
    cases = list(dict.fromkeys(r["case"] for r in rows))
    cases.sort(key=lambda c: list(TITLES).index(c) if c in TITLES else len(TITLES))  # the order of TITLES
    order = series_order(rows)
    columns = min(4, len(cases))
    if len(cases) % columns and len(cases) % 3 == 0:
        columns = 3  # full rows of three rather than a last row nearly empty
    lines = (len(cases) + columns - 1) // columns
    height = 2.3 * lines + 0.9
    fig, axes = plt.subplots(lines, columns, figsize=(2.6 * columns, height), squeeze=False)
    handles = {}
    for ax, case in zip(axes.flat, cases):
        points = defaultdict(list)
        for r in rows:
            if r["case"] == case and r["status"] == "ok":
                points[(r["tool"], int(r["threads"]))].append((int(r["n"]), float(r[value])))
        for key, pts in points.items():
            i = colour_index(key, order)
            xs, ys = zip(*sorted(pts))
            (line,) = ax.plot(xs, ys, color=COLOURS[i % len(COLOURS)], marker=MARKERS[i % len(MARKERS)],
                              markersize=4, linewidth=1.5)
            handles[key] = line
        style(ax)
        ax.set_title(TITLES.get(case, case.replace("_", " ")), fontsize=8, color=TEXT)
        ax.set_xlabel("samples", fontsize=7, color=MUTED)
        ax.set_ylabel(label, fontsize=7, color=MUTED)
    for ax in list(axes.flat)[len(cases):]:
        ax.set_visible(False)
    names = [f"{tool}, {threads} thread{'s' if threads > 1 else ''}" for tool, threads in order if (tool, threads)
             in handles]
    ncol = min(6 if columns == 4 else 4, len(names))  # about 1.6 inches per entry
    legend_rows = (len(names) + ncol - 1) // ncol
    fig.legend([handles[k] for k in order if k in handles], names, loc="lower center", ncol=ncol,
               fontsize=7, frameon=False)
    fig.suptitle(title, fontsize=10, color=TEXT, y=1 - 0.08 / height)
    lines = textwrap.wrap(caption, 37 * columns + 2) if caption else []
    lines.append("Both axes logarithmic. Runs that did not finish have no point; times.csv says why.")
    fig.text(0.5, 1 - 0.35 / height, "\n".join(lines), ha="center", va="top", fontsize=7, color=MUTED, linespacing=1.5)
    top = 1 - (0.30 + 0.15 * len(lines)) / height  # room for the title and the caption lines, in inches
    fig.tight_layout(rect=(0, (0.15 + 0.2 * legend_rows) / height, 1, top))
    for extension in ("pdf", "png"):
        fig.savefig(f"{path}.{extension}", dpi=200)
    plt.close(fig)


def heap_figure(rows, path, suffix="", caption=""):
    fig, ax = plt.subplots(figsize=(7.6, 3.8))
    cases = list(dict.fromkeys(r["case"] for r in rows))
    for i, case in enumerate(cases):
        pts = sorted((int(r["n"]), float(r["smallest_heap_mb"])) for r in rows if r["case"] == case)
        xs, ys = zip(*pts)
        ax.plot(xs, ys, color=COLOURS[i % len(COLOURS)], marker=MARKERS[i % len(MARKERS)], markersize=4,
                linewidth=1.5, label=TITLES.get(case, case.replace("_", " ")))
    style(ax)
    ax.set_xlabel("samples", fontsize=8, color=MUTED)
    ax.set_ylabel("smallest Java heap (MB)", fontsize=8, color=MUTED)
    ax.set_title("Smallest Java heap with which PhyloLib gives the same output" + suffix, fontsize=9, color=TEXT)
    ax.legend(fontsize=7, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5))
    if caption:
        lines = textwrap.wrap(caption + " One search per point, with 1 thread.", 130)
        fig.text(0.5, 0.01, "\n".join(lines), ha="center", va="bottom", fontsize=6.5, color=MUTED)
        fig.tight_layout(rect=(0, 0.04 + 0.035 * len(lines), 1, 1))
    else:
        fig.tight_layout()
    for extension in ("pdf", "png"):
        fig.savefig(f"{path}.{extension}", dpi=200)
    plt.close(fig)


def read(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--results", default=os.path.join(here, "results"),
                        help="folder of run.py's CSV files, where the figures go (default: %(default)s)")
    parser.add_argument("--label", default="",
                        help="text added to each figure's title, such as the name of the data (default: none)")
    parser.add_argument("--runs", default="",
                        help="line on how many times each point was run, for the time and memory figures "
                             "(default: none)")
    parser.add_argument("--caption", default="",
                        help="line under each title describing the data, such as where they come from and how the "
                             "samples were drawn (default: none)")
    args = parser.parse_args()
    suffix = f" ({args.label})" if args.label else ""
    times = read(os.path.join(args.results, "times.csv"))
    heap = read(os.path.join(args.results, "heap.csv"))
    if times:
        small_multiples(times, "seconds", "seconds", "Running time against the number of samples" + suffix,
                        os.path.join(args.results, "time"), " ".join(filter(None, [args.caption, args.runs])))
        small_multiples(times, "peak_memory_mb", "peak memory (MB)", "Peak memory against the number of samples" + suffix,
                        os.path.join(args.results, "memory"), " ".join(filter(None, [args.caption, args.runs])))
    if heap:
        heap_figure(heap, os.path.join(args.results, "heap"), suffix, args.caption)
    print(f"Wrote the figures to {args.results}")


if __name__ == "__main__":
    main()

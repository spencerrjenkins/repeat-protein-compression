#!/usr/bin/env python3
"""Draw the report figures from the benchmark result tables.

Every plotted value is read from results/analysis.json or from the size tables; nothing
is typed in by hand, so the figures can be regenerated exactly.  Colours follow one fixed
assignment: a method keeps its colour in every figure, and text stays in neutral inks.

Usage: python3 scripts/make_figures.py results/analysis.json SIZES.tsv [...] --out DIR
"""
import argparse
import collections
import csv
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK = "#1f2328"
MUTED = "#5c6470"
GRID = "#e4e7eb"
COLOUR = {"xz9e": "#257de0", "dict": "#f47230", "s2": "#00b894", "s3": "#f2a600",
          "s1": "#ee7fac", "delta": "#008a17"}
LABEL = {"delta": "Previous-atom delta", "s1": "S1 sequence-copy", "dict": "Control (no repeats)",
         "s2": "S2 rigid templates", "s3": "S3 local-frame templates", "xz9e": "xz -9e"}
MARKER = {"delta": "v", "s1": "D", "dict": "o", "s2": "s", "s3": "^", "xz9e": "P"}
STRATUM = {"assembly": "Large assemblies", "giant": "Giant entries",
           "repeat_curated": "Curated repeats", "control": "Non-repeat controls",
           "repeatsdb_random_pdb": "RepeatsDB random (PDB)",
           "repeatsdb_random_afdb": "RepeatsDB random (AlphaFold)",
           "pdb_random_monomer": "Random PDB monomers",
           "pdb_random_oligomer": "Random PDB oligomers"}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.7, "axes.axisbelow": True,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight"})


def load_rows(paths):
    rows = []
    for path in paths:
        with open(path) as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    return rows


def save(fig, out, name):
    for extension in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{extension}"))
    plt.close(fig)


def figure_strata(report, out):
    """Family-median coordinate rate for each coder within each stratum."""
    table = report["coord_by_stratum"]
    strata = [s for s in STRATUM if s in table and "s3" in table[s]]
    coders = ["delta", "s1", "dict", "s2", "s3"]
    fig, ax = plt.subplots(figsize=(7.0, 0.5 * len(strata) + 1.5))
    for position, stratum in enumerate(strata):
        y = len(strata) - 1 - position
        values = [table[stratum][c] for c in coders if c in table[stratum]]
        ax.plot([min(values), max(values)], [y, y], color=GRID, lw=2, zorder=1)
        for coder in coders:
            if coder in table[stratum]:
                ax.scatter(table[stratum][coder], y, s=44, color=COLOUR[coder],
                           marker=MARKER[coder], edgecolors="white", linewidths=0.8, zorder=2,
                           label=LABEL[coder] if position == 0 else None)
    ax.set_yticks(range(len(strata)))
    ax.set_yticklabels([f"{STRATUM[s]} ({table[s]['families']} fam.)" for s in reversed(strata)],
                       color=INK)
    ax.set_xlabel("Coordinate stream, bits per atom (family median; lower is smaller)")
    ax.set_xlim(left=0)
    ax.grid(axis="y", visible=False)
    ax.set_title("Lossless coordinate rate by coder and stratum", loc="left", fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.14), ncol=3, fontsize=8)
    save(fig, out, "fig1_coordinate_rate_by_stratum")


def figure_gain_vs_chains(report, out):
    """Per-sample rate relative to the control, against the polymer chain count."""
    samples = [r for r in report["per_sample"] if r["kind"] == "structure" and r.get("dict.coord")]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharey=True, sharex=True)
    for ax, coder in zip(axes, ("s2", "s3")):
        x = np.array([max(1, r["chains"]) for r in samples if r.get(f"{coder}.coord")], float)
        y = np.array([100 * (r[f"{coder}.coord"] / r["dict.coord"] - 1) for r in samples
                      if r.get(f"{coder}.coord")])
        jitter = np.random.default_rng(1).uniform(0.94, 1.06, len(x))
        ax.scatter(x * jitter, y, s=11, color=COLOUR[coder], alpha=0.65, linewidths=0)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_xscale("log")
        ax.set_title(LABEL[coder], loc="left", fontsize=9)
        ax.set_xlabel("Polymer chains in the entry (log scale)")
    axes[0].set_ylabel("Coordinate size relative to control, %")
    fig.suptitle("Per-sample change in coordinate size against the no-repeat control",
                 x=0.07, y=1.03, ha="left", fontsize=10)
    save(fig, out, "fig2_gain_against_chain_count")


def figure_general(rows, out):
    """Whole-file bits per atom, the proposed coders against xz, as a per-sample scatter."""
    atoms = {r["id"]: float(r["n_atoms"]) for r in rows if r.get("n_atoms")}
    size = collections.defaultdict(dict)
    for row in rows:
        if row["kind"] == "structure" and row["id"] in atoms:
            size[row["id"]][row["method"]] = 8 * float(row["output_bytes"]) / atoms[row["id"]]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4), sharex=True, sharey=True)
    for ax, coder in zip(axes, ("s2", "s3")):
        pairs = np.array([(m["xz9e"], m[coder]) for m in size.values() if "xz9e" in m and coder in m])
        ax.scatter(pairs[:, 0], pairs[:, 1], s=11, color=COLOUR[coder], alpha=0.65, linewidths=0)
        limits = [5, pairs.max() * 1.2]
        ax.plot(limits, limits, color=MUTED, lw=0.8)
        ax.annotate("equal size", xy=(12, 16), rotation=40, color=MUTED, fontsize=7.5)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("xz -9e, bits per atom")
        ax.set_title(LABEL[coder], loc="left", fontsize=9)
    axes[0].set_ylabel("This work, whole file, bits per atom")
    fig.suptitle("Whole-file size per sample against xz -9e", x=0.07, y=1.03, ha="left", fontsize=10)
    save(fig, out, "fig3_whole_file_vs_xz")


def figure_rate_distortion(rows, out):
    """Rate against bound for samples that have every lossy setting of every coder."""
    settings = {"dict": ["dict", "dict_e50", "dict_e100", "dict_e500"],
                "s2": ["s2", "s2_e50", "s2_e100", "s2_e500"],
                "s3": ["s3", "s3_e50", "s3_e100", "s3_e500"]}
    needed = [m for v in settings.values() for m in v]
    by_sample = collections.defaultdict(dict)
    for row in rows:
        if row["kind"] == "structure" and row.get("n_atoms"):
            rate = 8 * (float(row["coord_bytes"]) + float(row["segment_bytes"])) / float(row["n_atoms"])
            by_sample[row["id"]][row["method"]] = (rate, float(row.get("rmsd_angstrom") or 0))
    usable = [s for s, m in by_sample.items() if all(k in m for k in needed)]
    fig, ax = plt.subplots(figsize=(5.4, 3.3))
    bounds = [0, 50, 100, 500]
    ends = []
    for coder, methods in settings.items():
        medians = [float(np.median([by_sample[s][m][0] for s in usable])) for m in methods]
        ax.plot(bounds, medians, color=COLOUR[coder], lw=2, marker=MARKER[coder], ms=7,
                markeredgecolor="white", label=LABEL[coder])
        ends.append((medians[-1], LABEL[coder]))
    ax.set_xscale("symlog", linthresh=50)
    ax.set_xticks(bounds)
    ax.set_xticklabels(["0\n(lossless)", "50", "100", "500"])
    ax.set_xlabel("Per-axis error bound, mÅ")
    ax.set_ylabel("Coordinate bits per atom (median)")
    ax.set_ylim(bottom=0)
    ax.set_title(f"Rate against error bound, same {len(usable)} structures throughout",
                 loc="left", fontsize=10)
    ax.legend(fontsize=8)
    save(fig, out, "fig4_rate_distortion")
    return len(usable)


def figure_sequence(report, out):
    """Paired family-level contribution of each sequence-model component."""
    methods = [("seq_low_order", "Orders 0-3 only"), ("seq_no_copy", "No copy experts"),
               ("seq_no_subst", "No substitution-aware prediction"),
               ("seq_no_reduced", "No reduced-alphabet seeds"), ("seq_no_tolerant", "No tolerant model")]
    results = {r["b"]: r for r in report["sequence_all"] if r["metric"] == "bps"}
    fig, ax = plt.subplots(figsize=(6.2, 2.6))
    names = []
    for index, (method, name) in enumerate(reversed(methods)):
        if method not in results:
            continue
        r = results[method]
        # hl is full minus ablated; negative means that the component helps.
        gain, low, high = -r["hl"], -r["ci_high"], -r["ci_low"]
        ax.plot([low, high], [index, index], color=COLOUR["xz9e"], lw=2)
        ax.scatter(gain, index, s=40, color=COLOUR["xz9e"], edgecolors="white", zorder=3)
        names.append((index, f"{name} (n={r['families']})"))
    ax.set_yticks([i for i, _ in names])
    ax.set_yticklabels([n for _, n in names], color=INK)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Bits per residue saved by the full model\n(Hodges-Lehmann estimate, 95% bootstrap interval)")
    ax.set_title("Sequence model against each ablated variant", loc="left", fontsize=10)
    save(fig, out, "fig5_sequence_ablation")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("analysis")
    parser.add_argument("sizes", nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    with open(args.analysis) as handle:
        report = json.load(handle)
    rows = load_rows(args.sizes)
    figure_strata(report, args.out)
    figure_gain_vs_chains(report, args.out)
    figure_general(rows, args.out)
    print("rate-distortion samples:", figure_rate_distortion(rows, args.out))
    figure_sequence(report, args.out)


if __name__ == "__main__":
    main()

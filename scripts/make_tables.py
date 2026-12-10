#!/usr/bin/env python3
"""Write every results table of the report as Markdown, directly from result files.

Tables are generated rather than typed so that they cannot drift from the measurements.
paper/build.sh substitutes them into paper/report.src.md.

Usage: python3 -I scripts/make_tables.py RESULTS_DIR OUT_DIR
"""
import argparse
import collections
import csv
import glob
import json
import os

import numpy as np

STRATA = [("assembly", "Large assemblies"), ("giant", "Giant entries"),
          ("repeat_curated", "Curated repeats"), ("repeatsdb_random_pdb", "RepeatsDB random, PDB"),
          ("repeatsdb_random_afdb", "RepeatsDB random, AlphaFold"),
          ("pdb_random_oligomer", "Random PDB oligomers"),
          ("pdb_random_monomer", "Random PDB monomers"), ("control", "Non-repeat controls")]
NAMES = {"delta": "Delta", "s1": "S1", "dict": "Control", "s2": "S2", "s3": "S3", "xz9e": "xz -9e",
         "seq_full": "Full model", "seq_low_order": "Orders 0-3 only", "seq_no_copy": "No copy experts",
         "seq_no_subst": "No substitution-aware prediction", "seq_no_reduced": "No reduced-alphabet seeds",
         "seq_no_tolerant": "No tolerant model"}


def table(header, rows, align=None):
    align = align or ["l"] + ["r"] * (len(header) - 1)
    # Pandoc sets relative column widths from the dash counts, so they follow the content.
    widths = [max(3, *(len(str(row[i])) for row in rows), len(max(header[i].split(), key=len)))
              for i in range(len(header))]
    marks = ["-" * w + (":" if a == "r" else "") for w, a in zip(widths, align)]
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join(marks) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def p_text(p):
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def short_label(r):
    names = {**NAMES, "dict": "control", "delta": "delta", "xz9e": "xz", "seq_full": "Full",
             "seq_low_order": "orders 0-3", "seq_no_copy": "no copy", "seq_no_subst": "no subst.",
             "seq_no_reduced": "no reduced", "seq_no_tolerant": "no tolerant"}
    suffix = ", whole file" if r["metric"] in ("total", "seqtotal") else ""
    return f"{names[r['a']]} vs {names[r['b']]}{suffix}"


def planned(report, key):
    rows = []
    for r in report[key]:
        rows.append([short_label(r), r["families"], f"{r['median_a']:.2f}", f"{r['median_b']:.2f}",
                     f"{r['hl']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}]",
                     f"{r['median_percent']:+.1f}", f"{r['r']:+.2f}", p_text(r["p_holm"])])
    return table(["Comparison (A vs B)", "Families", "Median A", "Median B", "HL of A-B [95% CI]",
                  "Median %", "r", "Holm p"], rows)


def load_rows(results):
    rows = []
    for name in ("sizes_test_struct.tsv", "sizes_test_rerun.tsv", "sizes_test_seq.tsv"):
        with open(os.path.join(results, name)) as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("results")
    parser.add_argument("out")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.results, "analysis.json")) as handle:
        report = json.load(handle)
    with open(os.path.join(args.results, "specificity.json")) as handle:
        spec = json.load(handle)
    rows = load_rows(args.results)
    by_id = collections.defaultdict(dict)
    meta = {}
    for row in rows:
        by_id[row["id"]][row["method"]] = row
        meta[row["id"]] = row
    structures = [i for i in by_id if meta[i]["kind"] == "structure"]
    sequences = [i for i in by_id if meta[i]["kind"] == "sequence"]
    output = {}

    output["planned_all"] = planned(report, "structure_all")
    output["planned_single"] = planned(report, "structure_single_chain")
    output["planned_multi"] = planned(report, "structure_multi_chain")
    output["planned_seq"] = planned(report, "sequence_all")

    coord = report["coord_by_stratum"]
    total = report["total_by_stratum"]
    output["strata"] = table(
        ["Stratum", "Samples", "Families", "Delta", "S1", "Control", "S2", "S3", "xz -9e, whole", "S3, whole"],
        [[label, coord[s]["samples"], coord[s]["families"]] +
         [f"{coord[s][m]:.2f}" for m in ("delta", "s1", "dict", "s2", "s3")] +
         [f"{total[s]['xz9e']:.1f}", f"{total[s]['s3']:.1f}"] for s, label in STRATA])

    methods = ["gzip9", "bzip2", "zstd19", "xz9e", "delta", "s1", "dict", "s2", "s3"]
    pretty = {"gzip9": "gzip -9", "bzip2": "bzip2 -9", "zstd19": "zstd -19", **NAMES}

    def totals(ids):
        sums = {m: sum(int(by_id[i][m]["output_bytes"]) for i in ids) for m in methods}
        sums["best"] = sum(min(int(by_id[i]["s2"]["output_bytes"]), int(by_id[i]["s3"]["output_bytes"]))
                           for i in ids)
        sums["input"] = sum(int(by_id[i]["s3"]["file_bytes"]) for i in ids)
        return sums
    everything = totals(structures)
    no_giants = totals([i for i in structures if meta[i]["stratum"] != "giant"])
    giants = totals([i for i in structures if meta[i]["stratum"] == "giant"])
    rows_out = []
    for method in methods + ["best"]:
        label = pretty.get(method, "Better of S2 and S3, per file (derived)")
        rows_out.append([label] + [f"{group[method] / 1e6:,.1f} ({group['input'] / group[method]:.1f}x)"
                                   for group in (everything, no_giants, giants)])
    rows_out.insert(0, ["Input"] + [f"{g['input'] / 1e6:,.1f}" for g in (everything, no_giants, giants)])
    output["totals"] = table(["Method", "All 371 structures, MB (ratio)", "363 without giants", "8 giants"],
                             rows_out)

    large = []
    for r in spec["per_sample_large"]:
        i = r["id"]
        large.append([i, r["method"], int(r["chains"]), f"{r['atoms'] / 1e6:.2f}", r["delta"], r["dict"],
                      r["s2"], r["s3"], f"{int(by_id[i]['xz9e']['output_bytes']) / 1e6:.1f}",
                      f"{min(int(by_id[i]['s2']['output_bytes']), int(by_id[i]['s3']['output_bytes'])) / 1e6:.1f}"])
    output["large"] = table(["Entry", "Method", "Chains", "M atoms", "Delta", "Control", "S2", "S3",
                             "xz, MB", "Best, MB"], large)

    def cell(block):
        return f"{block['median']:.2f} [{block['ci_low']:.2f}, {block['ci_high']:.2f}]"
    output["single"] = table(["Stratum (single-chain entries)", "Samples", "Families", "S2 gain, %", "S3 gain, %"],
                             [[dict(STRATA)[s], v["samples"], v["s3"]["families"], cell(v["s2"]), cell(v["s3"])]
                              for s, v in spec["single_chain_by_stratum"].items()])
    output["specificity"] = table(
        ["Coder", "Repeat families", "Other families", "Repeat median, %", "Other median, %", "AUC", "p"],
        [[t["coder"].upper(), t["repeat_families"], t["other_families"], f"{t['repeat_median']:.2f}",
          f"{t['other_median']:.2f}", f"{t['auc']:.2f}", f"{t['p']:.3f}"]
         for t in spec["repeat_vs_nonrepeat_single_chain"]])
    output["curated"] = table(["Family", "Samples", "Median chains", "Control, bits/atom", "S2 gain, %", "S3 gain, %"],
                              [[f.replace("_", " "), v["samples"], f"{v['median_chains']:.1f}", f"{v['dict']:.2f}",
                                f"{v['s2_gain']:.2f}", f"{v['s3_gain']:.2f}"]
                               for f, v in spec["curated_families"].items()])
    output["method"] = table(["Method (2+ chains)", "Samples", "Families", "Control, bits/atom", "S2 gain, %", "S3 gain, %"],
                             [[m, v["samples"], v["s3"]["families"], f"{v['dict']:.2f}", cell(v["s2"]), cell(v["s3"])]
                              for m, v in spec["multi_chain_by_method"].items()])
    output["count"] = table(["Polymer chains", "Samples", "Control, bits/atom", "S2 gain, %", "S3 gain, %"],
                            [[c.replace("-1000000000", " or more"), v["samples"], f"{v['dict']:.2f}",
                              f"{v['s2_gain']:.2f}", f"{v['s3_gain']:.2f}"]
                             for c, v in spec["multi_chain_by_count"].items()])

    seq_rows = []
    for i in sorted(sequences, key=lambda k: (meta[k]["stratum"], meta[k]["family"], k)):
        methods_i = by_id[i]
        residues = float(methods_i["seq_full"]["seq_residues"])

        def bps(method):
            if method not in methods_i:
                return "n/r"
            return f"{8 * float(methods_i[method]['seq_residue_bytes']) / residues:.3f}"
        seq_rows.append([i, meta[i]["family"].replace("coll_", "").replace("_", " "), f"{int(residues):,}",
                         bps("seq_full"), bps("seq_no_copy"), bps("seq_no_subst"), bps("seq_low_order"),
                         f"{8 * int(methods_i['xz9e']['output_bytes']) / residues:.2f}",
                         f"{8 * int(methods_i['seq_full']['output_bytes']) / residues:.2f}"])
    output["sequences"] = table(["Sample", "Family", "Residues", "Full", "No copy", "No subst.", "Orders 0-3",
                                 "xz, whole", "Full, whole"], seq_rows, ["l", "l"] + ["r"] * 7)

    # Rate against bound, same samples for every setting, relative to the control.
    points = []
    usable = [i for i in structures
              if all(f"{c}_e{e}" in by_id[i] for c in ("dict", "s2", "s3") for e in (50, 100, 500))]

    def rate(i, method):
        r = by_id[i][method]
        return 8 * (float(r["coord_bytes"]) + float(r["segment_bytes"])) / float(r["n_atoms"])
    for bound in (0, 50, 100, 500):
        suffix = "" if bound == 0 else f"_e{bound}"
        rates = {c: [rate(i, c + suffix) for i in usable] for c in ("dict", "s2", "s3")}
        if bound:
            rms = [float(by_id[i]["s3" + suffix]["rmsd_angstrom"]) for i in usable]
            worst = max(float(by_id[i][c + suffix]["max_axis_angstrom"]) for i in usable for c in rates)
        else:
            rms, worst = [0.0], 0.0
        points.append([bound] + [f"{np.median(rates[c]):.2f}" for c in rates] +
                      [f"{np.median(100 * (1 - np.array(rates[c]) / np.array(rates['dict']))):.2f}" for c in ("s2", "s3")] +
                      [f"{np.median(rms):.3f}", f"{worst:.3f}"])
    output["rd"] = table(["Bound, mÅ", "Control", "S2", "S3", "S2 gain, %", "S3 gain, %", "Median RMSD, Å", "Worst axis, Å"],
                         points)

    # Stream budget under S3.
    keys = [("text_bytes", "Text"), ("dict_bytes", "Column dictionaries"), ("meta_bytes", "Row metadata"),
            ("bfactor_bytes", "B-factors"), ("segment_bytes", "Templates"), ("coord_bytes", "Coordinates")]
    budget = []
    for stratum, label in STRATA:
        ids = [i for i in structures if meta[i]["stratum"] == stratum]
        cells = [f"{np.median([8 * float(by_id[i]['s3'][k] or 0) / float(by_id[i]['s3']['n_atoms']) for i in ids]):.2f}"
                 for k, _ in keys]
        cover = np.median([100 * float(by_id[i]["s3"]["templated_residues"] or 0) / max(1.0, float(by_id[i]["s3"]["n_residues"]))
                           for i in ids])
        budget.append([label] + cells + [f"{cover:.0f}"])
    output["budget"] = table(["Stratum"] + [n for _, n in keys] + ["Templated residues, %"], budget)

    # Timing.
    timing = []
    for path in sorted(glob.glob(os.path.join(args.results, "timing_*.tsv"))):
        with open(path) as handle:
            timing.extend(csv.DictReader(handle, delimiter="\t"))
    grouped = collections.defaultdict(dict)
    for row in timing:
        grouped[(row["id"], int(row["file_bytes"]), row["method"])][row["direction"]] = row
    timing_rows = []
    for (sample, size, method), d in sorted(grouped.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        if len(d) == 2:
            timing_rows.append([sample, f"{size / 1e6:.1f}", pretty.get(method, method if method != "seq" else "Full model"),
                                f"{float(d['compress']['cpu_s_median']):.2f}", f"{float(d['decompress']['cpu_s_median']):.2f}",
                                f"{int(d['compress']['peak_rss_bytes']) / 1e6:,.0f}",
                                f"{int(d['decompress']['peak_rss_bytes']) / 1e6:,.0f}"])
    output["timing"] = table(["Sample", "MB", "Method", "Compress, CPU s", "Decompress, CPU s", "Compress RSS, MB", "Decompress RSS, MB"],
                             timing_rows, ["l", "r", "l", "r", "r", "r", "r"])

    # BinaryCIF, for orientation only.
    with open(os.path.join(args.results, "bcif_test.tsv")) as handle:
        bcif = {r["id"]: r for r in csv.DictReader(handle, delimiter="\t") if r["status"] == "ok"}
    shared = [i for i in bcif if i in by_id]
    sums = {"BinaryCIF": sum(int(bcif[i]["bcif_bytes"]) for i in shared),
            "BinaryCIF + gzip": sum(int(bcif[i]["bcif_gzip_bytes"]) for i in shared),
            "xz -9e": sum(int(by_id[i]["xz9e"]["output_bytes"]) for i in shared),
            "S3": sum(int(by_id[i]["s3"]["output_bytes"]) for i in shared)}
    output["bcif"] = table([f"Format ({len(shared)} structures)", "MB"], [[k, f"{v / 1e6:,.1f}"] for k, v in sums.items()])

    for name, text in output.items():
        with open(os.path.join(args.out, name + ".md"), "w") as handle:
            handle.write(text)
    print(sorted(output))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Statistical analysis of the benchmark results.

The design follows the literature review (research_notes/, evaluation_methodology.md):

* The unit of inference is the protein family, because structures of one family are
  not independent. Sample values are averaged within each family before testing.
* Each planned comparison uses a two-sided Wilcoxon signed-rank test on family-level
  paired differences (Demsar, 2006), with Holm correction across the comparisons in a
  family of tests (Holm, 1979).
* Effect sizes are the Hodges-Lehmann estimate with a percentile bootstrap interval
  over families, and the matched-pairs rank-biserial correlation (Kerby, 2014).
* Aggregate tables report per-family medians and corpus totals together, because
  totals are dominated by the largest files.

The script stops if any archive failed verification.

Usage: python3 -I scripts/analyze.py SIZES.tsv [SIZES.tsv ...] --out PREFIX
"""
import argparse
import collections
import csv
import json
import math
import sys

import numpy as np
from scipy import stats

BOOTSTRAP = 5000
SEED = 20261209

STRUCTURE_TESTS = [
    ("coord", "s1", "delta", "S1 sequence-copy prediction vs previous-atom delta"),
    ("coord", "dict", "delta", "No-repeat local-frame control vs previous-atom delta"),
    ("coord", "s2", "dict", "S2 rigid-body templates vs no-repeat control"),
    ("coord", "s3", "dict", "S3 local-frame templates vs no-repeat control"),
    ("coord", "s2", "s3", "S2 vs S3"),
    ("total", "s2", "xz9e", "S2 whole file vs xz -9e"),
    ("total", "s3", "xz9e", "S3 whole file vs xz -9e"),
]
SEQUENCE_TESTS = [
    ("bps", "seq_full", "seq_low_order", "Full model vs orders 0-3 only"),
    ("bps", "seq_full", "seq_no_copy", "Full model vs no copy experts"),
    ("bps", "seq_full", "seq_no_subst", "Full model vs no substitution-aware prediction"),
    ("bps", "seq_full", "seq_no_reduced", "Full model vs no reduced-alphabet seeds"),
    ("bps", "seq_full", "seq_no_tolerant", "Full model vs no tolerant context model"),
    ("seqtotal", "seq_full", "xz9e", "Full model whole file vs xz -9e"),
]


def load(paths):
    rows = []
    for path in paths:
        with open(path) as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    bad = [r for r in rows if r["verified"] in ("MISMATCH", "BOUND_VIOLATED")]
    if bad:
        sys.exit(f"verification failures, refusing to analyse: {bad[:5]}")
    return rows


def num(row, key):
    value = row.get(key, "")
    return float(value) if value not in ("", None) else 0.0


def metric_table(rows):
    """Metric per (sample, method), normalised by atoms or residues."""
    atoms = {}
    residues = {}
    for row in rows:
        if num(row, "n_atoms") > 0:
            atoms[row["id"]] = num(row, "n_atoms")
        if num(row, "seq_residues") > 0:
            residues[row["id"]] = num(row, "seq_residues")
    table = collections.defaultdict(dict)
    meta = {}
    for row in rows:
        sample, method = row["id"], row["method"]
        meta[sample] = row
        out = num(row, "output_bytes")
        if sample in atoms:
            table[(sample, method)]["total"] = 8.0 * out / atoms[sample]
            if num(row, "n_atoms") > 0:
                table[(sample, method)]["coord"] = \
                    8.0 * (num(row, "coord_bytes") + num(row, "segment_bytes")) / atoms[sample]
        if sample in residues:
            table[(sample, method)]["seqtotal"] = 8.0 * out / residues[sample]
            if num(row, "seq_residues") > 0:
                table[(sample, method)]["bps"] = \
                    8.0 * num(row, "seq_residue_bytes") / residues[sample]
    return table, meta


def family_pairs(table, meta, metric, a, b, keep=None):
    """Family-level (a, b) values over samples that have both methods."""
    per_family = collections.defaultdict(list)
    for sample, row in meta.items():
        if keep is not None and not keep(row):
            continue
        va = table.get((sample, a), {}).get(metric)
        vb = table.get((sample, b), {}).get(metric)
        if va is not None and vb is not None:
            per_family[row["family"]].append((va, vb))
    return {f: np.mean(v, axis=0) for f, v in per_family.items()}


def hodges_lehmann(d):
    walsh = (d[:, None] + d[None, :]) / 2.0
    return float(np.median(walsh[np.triu_indices(len(d))]))


def rank_biserial(d):
    d = d[d != 0]
    if len(d) == 0:
        return 0.0
    ranks = stats.rankdata(np.abs(d))
    return float((ranks[d > 0].sum() - ranks[d < 0].sum()) / ranks.sum())


def compare(table, meta, metric, a, b, rng, keep=None):
    pairs = family_pairs(table, meta, metric, a, b, keep)
    if len(pairs) < 2:
        return None
    values = np.array(list(pairs.values()))
    d = values[:, 0] - values[:, 1]
    nonzero = d[d != 0]
    p = float(stats.wilcoxon(nonzero, alternative="two-sided").pvalue) if len(nonzero) else 1.0
    hl = hodges_lehmann(d)
    boots = [hodges_lehmann(d[rng.integers(0, len(d), len(d))]) for _ in range(BOOTSTRAP)]
    percent = 100.0 * (values[:, 0] / values[:, 1] - 1.0)
    return {"metric": metric, "a": a, "b": b, "families": len(d), "median_a": float(np.median(values[:, 0])),
            "median_b": float(np.median(values[:, 1])), "hl": hl,
            "ci_low": float(np.percentile(boots, 2.5)), "ci_high": float(np.percentile(boots, 97.5)),
            "median_percent": float(np.median(percent)), "p": p, "r": rank_biserial(d),
            "a_better_families": int((d < 0).sum())}


def holm(results):
    order = sorted(range(len(results)), key=lambda i: results[i]["p"])
    running = 0.0
    for rank, index in enumerate(order):
        adjusted = min(1.0, results[index]["p"] * (len(results) - rank))
        running = max(running, adjusted)
        results[index]["p_holm"] = running


def strata_table(table, meta, metric, methods):
    """Per-stratum family medians, and size-weighted corpus totals."""
    out = {}
    strata = sorted({r["stratum"] for r in meta.values()})
    for stratum in strata:
        ids = [s for s, r in meta.items() if r["stratum"] == stratum]
        row = {"samples": len(ids), "families": len({meta[s]["family"] for s in ids})}
        for method in methods:
            per_family = collections.defaultdict(list)
            for s in ids:
                value = table.get((s, method), {}).get(metric)
                if value is not None:
                    per_family[meta[s]["family"]].append(value)
            if per_family:
                row[method] = float(np.median([np.mean(v) for v in per_family.values()]))
        out[stratum] = row
    return out


def corpus_totals(rows, methods, keep):
    """Size-weighted ratio over a subset, using only samples every method covers."""
    by_sample = collections.defaultdict(dict)
    size = {}
    for row in rows:
        if keep(row):
            by_sample[row["id"]][row["method"]] = num(row, "output_bytes")
            size[row["id"]] = num(row, "file_bytes")
    usable = [s for s, m in by_sample.items() if all(x in m for x in methods)]
    total_in = sum(size[s] for s in usable)
    return {"samples": len(usable), "input_bytes": total_in,
            **{m: {"bytes": sum(by_sample[s][m] for s in usable),
                   "ratio": total_in / max(1.0, sum(by_sample[s][m] for s in usable))}
               for m in methods}}


def stream_shares(rows, method):
    """Mean share of the archive taken by each information layer, by stratum."""
    keys = ["text_bytes", "dict_bytes", "exception_bytes", "meta_bytes", "bfactor_bytes",
            "segment_bytes", "coord_bytes"]
    grouped = collections.defaultdict(list)
    for row in rows:
        if row["method"] == method and num(row, "n_atoms") > 0:
            total = max(1.0, num(row, "output_bytes"))
            grouped[row["stratum"]].append([num(row, k) / total for k in keys])
    return {s: dict(zip(keys, np.mean(v, axis=0).tolist())) for s, v in grouped.items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    rows = load(args.files)
    table, meta = metric_table(rows)
    rng = np.random.default_rng(SEED)
    report = {"n_rows": len(rows), "verified": collections.Counter(r["verified"] for r in rows)}

    is_struct = lambda r: r["kind"] == "structure"
    is_seq = lambda r: r["kind"] == "sequence"
    one_chain = lambda r: is_struct(r) and chains.get(r["id"], 0) == 1
    many_chain = lambda r: is_struct(r) and chains.get(r["id"], 0) >= 2
    chains = {r["id"]: num(r, "n_polymer_chains") for r in rows if num(r, "n_atoms") > 0}

    def battery(tests, keep):
        results = []
        for metric, a, b, label in tests:
            result = compare(table, meta, metric, a, b, rng, keep)
            if result is not None:
                result["label"] = label
                results.append(result)
        if results:
            holm(results)
        return results

    report["structure_all"] = battery(STRUCTURE_TESTS, is_struct)
    report["structure_single_chain"] = battery(STRUCTURE_TESTS[:5], one_chain)
    report["structure_multi_chain"] = battery(STRUCTURE_TESTS[:5], many_chain)
    report["sequence_all"] = battery(SEQUENCE_TESTS, is_seq)

    methods = ["delta", "dict", "s1", "s2", "s3"]
    report["coord_by_stratum"] = strata_table(table, meta, "coord", methods)
    report["total_by_stratum"] = strata_table(
        table, meta, "total", ["gzip9", "bzip2", "zstd19", "xz9e", "brotli"] + methods)
    report["seq_by_stratum"] = strata_table(
        table, meta, "bps", ["seq_low_order", "seq_low_local", "seq_no_copy", "seq_no_tolerant",
                             "seq_no_subst", "seq_no_reduced", "seq_full"])
    report["seq_total_by_stratum"] = strata_table(
        table, meta, "seqtotal", ["gzip9", "bzip2", "zstd19", "xz9e", "brotli", "seq_full"])
    report["corpus_total_structures"] = corpus_totals(
        rows, ["gzip9", "bzip2", "zstd19", "xz9e"] + methods, is_struct)
    report["corpus_total_sequences"] = corpus_totals(
        rows, ["gzip9", "bzip2", "zstd19", "xz9e", "seq_full"], is_seq)
    report["stream_shares_s3"] = stream_shares(rows, "s3")

    # Rate-distortion: coordinate bits per atom against the achieved error.
    rate = collections.defaultdict(list)
    for row in rows:
        if "_e" in row["method"]:
            sample = row["id"]
            rate[row["method"]].append((table[(sample, row["method"])]["coord"],
                                        num(row, "rmsd_angstrom"), num(row, "max_axis_angstrom")))
    report["rate_distortion"] = {
        m: {"samples": len(v), "median_coord_bits": float(np.median([x[0] for x in v])),
            "median_rmsd": float(np.median([x[1] for x in v])),
            "max_axis": float(np.max([x[2] for x in v]))} for m, v in sorted(rate.items())}

    # Per-sample table for inspection and figures.
    per_sample = []
    for sample, row in sorted(meta.items()):
        record = {k: row[k] for k in ("id", "kind", "stratum", "family", "split")}
        record["n_atoms"] = chains and num(next(
            (r for r in rows if r["id"] == sample and num(r, "n_atoms") > 0), {}), "n_atoms")
        record["chains"] = chains.get(sample, 0)
        for method in methods + ["xz9e", "seq_full", "seq_no_copy", "seq_low_order"]:
            for metric, value in table.get((sample, method), {}).items():
                record[f"{method}.{metric}"] = value
        per_sample.append(record)
    report["per_sample"] = per_sample

    with open(args.out + ".json", "w") as handle:
        json.dump(report, handle, indent=1)

    def show(name, results):
        print(f"\n{name}")
        for r in results:
            print(f"  {r['label']:<55} n={r['families']:>3} {r['median_a']:7.3f} vs {r['median_b']:7.3f}"
                  f"  HL={r['hl']:+7.3f} [{r['ci_low']:+.3f},{r['ci_high']:+.3f}]"
                  f"  med%={r['median_percent']:+6.1f}  r={r['r']:+.2f}  p_holm={r['p_holm']:.2e}")

    show("Structures, all", report["structure_all"])
    show("Structures, single polymer chain", report["structure_single_chain"])
    show("Structures, two or more polymer chains", report["structure_multi_chain"])
    show("Sequences", report["sequence_all"])
    for key in ("coord_by_stratum", "total_by_stratum", "seq_by_stratum", "seq_total_by_stratum"):
        print(f"\n{key}")
        for stratum, row in report[key].items():
            cells = " ".join(f"{k}={v:.2f}" if isinstance(v, float) else f"{k}={v}"
                             for k, v in row.items())
            print(f"  {stratum:<24} {cells}")
    print("\ncorpus totals", json.dumps(report["corpus_total_structures"], indent=0)[:800])
    print(json.dumps(report["corpus_total_sequences"], indent=0)[:500])
    print(json.dumps(report["rate_distortion"], indent=0)[:1600])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exploratory follow-up: is the template gain specific to repeat proteins?

This analysis was added after the held-out results were seen, so its tests are labelled
exploratory in the report and are not part of the planned battery in analyze.py.  It
compares relative coordinate gains between strata, by polymer chain count and by
experimental method, always with one value per family.

Usage: python3 -I scripts/analyze_specificity.py DATA_DIR SIZES.tsv [...] --out PATH.json
"""
import argparse
import collections
import csv
import json
import os
import re

import numpy as np
from scipy import stats

SEED = 20261209
REPEAT = ("repeat_curated", "repeatsdb_random_pdb", "repeatsdb_random_afdb")
METHOD = re.compile(rb"_exptl\.method\s+(?:'([^']+)'|(\S+))")


def experimental_method(path):
    """First experimental method named in a mmCIF file, as a broad class."""
    match = None
    with open(path, "rb") as handle:
        # Large assemblies carry long headers, so the search extends through the file.
        tail = b""
        while match is None:
            chunk = handle.read(32 * 1024 * 1024)
            if not chunk:
                break
            buffer = tail + chunk
            match = METHOD.search(buffer)
            tail = buffer[-256:]
    if match is None:
        return "other"
    text = (match.group(1) or match.group(2)).decode("ascii", "replace").upper()
    if "X-RAY" in text:
        return "X-ray"
    if "ELECTRON" in text:
        return "EM"
    if "NMR" in text:
        return "NMR"
    return "other"


def family_means(samples, value):
    grouped = collections.defaultdict(list)
    for sample in samples:
        grouped[sample["family"]].append(value(sample))
    return {f: float(np.mean(v)) for f, v in grouped.items()}


def describe(values, rng):
    array = np.array(list(values))
    if len(array) == 0:
        return None
    boots = [np.median(array[rng.integers(0, len(array), len(array))]) for _ in range(5000)]
    return {"families": len(array), "median": float(np.median(array)),
            "ci_low": float(np.percentile(boots, 2.5)), "ci_high": float(np.percentile(boots, 97.5))}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data")
    parser.add_argument("sizes", nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    rng = np.random.default_rng(SEED)

    samples = {}
    for path in args.sizes:
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["kind"] != "structure":
                    continue
                entry = samples.setdefault(row["id"], {"id": row["id"], "family": row["family"],
                                                       "stratum": row["stratum"], "rates": {}})
                if row["n_atoms"]:
                    atoms = float(row["n_atoms"])
                    entry["atoms"], entry["chains"] = atoms, float(row["n_polymer_chains"])
                    entry["rates"][row["method"]] = \
                        8 * (float(row["coord_bytes"]) + float(row["segment_bytes"])) / atoms
    data = [s for s in samples.values() if all(m in s["rates"] for m in ("dict", "s2", "s3"))]
    for sample in data:
        sample["method"] = experimental_method(
            os.path.join(args.data, "structures", sample["id"] + ".cif"))
        for coder in ("s2", "s3"):
            sample[f"gain_{coder}"] = 100 * (1 - sample["rates"][coder] / sample["rates"]["dict"])

    report = {}
    # Stratum gains among single-chain entries, where only internal repeats can help.
    single = [s for s in data if s["chains"] == 1]
    report["single_chain_by_stratum"] = {}
    for stratum in sorted({s["stratum"] for s in single}):
        subset = [s for s in single if s["stratum"] == stratum]
        report["single_chain_by_stratum"][stratum] = {
            "samples": len(subset),
            "s2": describe(family_means(subset, lambda s: s["gain_s2"]).values(), rng),
            "s3": describe(family_means(subset, lambda s: s["gain_s3"]).values(), rng)}

    # Repeat strata against non-repeat strata, single chains, one value per family.
    tests = []
    pool_repeat = [s for s in single if s["stratum"] in REPEAT]
    pool_other = [s for s in single if s["stratum"] in ("control", "pdb_random_monomer")]
    for coder in ("s2", "s3"):
        a = np.array(list(family_means(pool_repeat, lambda s: s[f"gain_{coder}"]).values()))
        b = np.array(list(family_means(pool_other, lambda s: s[f"gain_{coder}"]).values()))
        test = stats.mannwhitneyu(a, b, alternative="two-sided")
        tests.append({"coder": coder, "repeat_families": len(a), "other_families": len(b),
                      "repeat_median": float(np.median(a)), "other_median": float(np.median(b)),
                      "u": float(test.statistic), "p": float(test.pvalue),
                      "auc": float(test.statistic) / (len(a) * len(b))})
    report["repeat_vs_nonrepeat_single_chain"] = tests

    # Curated families, single chains.
    curated = collections.defaultdict(list)
    for sample in data:
        if sample["stratum"] == "repeat_curated":
            curated[sample["family"]].append(sample)
    report["curated_families"] = {
        family: {"samples": len(v), "median_chains": float(np.median([s["chains"] for s in v])),
                 "dict": float(np.median([s["rates"]["dict"] for s in v])),
                 "s2_gain": float(np.median([s["gain_s2"] for s in v])),
                 "s3_gain": float(np.median([s["gain_s3"] for s in v]))}
        for family, v in sorted(curated.items())}

    # Multi-chain entries by experimental method and by chain count.
    multi = [s for s in data if s["chains"] >= 2]
    report["multi_chain_by_method"] = {}
    for method in ("X-ray", "EM", "NMR", "other"):
        subset = [s for s in multi if s["method"] == method]
        if subset:
            report["multi_chain_by_method"][method] = {
                "samples": len(subset), "dict": float(np.median([s["rates"]["dict"] for s in subset])),
                "s2": describe(family_means(subset, lambda s: s["gain_s2"]).values(), rng),
                "s3": describe(family_means(subset, lambda s: s["gain_s3"]).values(), rng)}
    bins = [(2, 3), (4, 11), (12, 59), (60, 10**9)]
    report["multi_chain_by_count"] = {}
    for low, high in bins:
        subset = [s for s in multi if low <= s["chains"] <= high]
        if subset:
            report["multi_chain_by_count"][f"{low}-{high}"] = {
                "samples": len(subset), "dict": float(np.median([s["rates"]["dict"] for s in subset])),
                "s2_gain": float(np.median([s["gain_s2"] for s in subset])),
                "s3_gain": float(np.median([s["gain_s3"] for s in subset]))}
    report["per_sample_large"] = sorted(
        ({"id": s["id"], "stratum": s["stratum"], "method": s["method"], "chains": s["chains"],
          "atoms": s["atoms"], **{k: round(s["rates"][k], 2) for k in ("delta", "dict", "s2", "s3")}}
         for s in data if s["atoms"] > 200000), key=lambda r: -r["atoms"])
    with open(args.out, "w") as handle:
        json.dump(report, handle, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "per_sample_large"}, indent=0))
    for row in report["per_sample_large"]:
        print(row)


if __name__ == "__main__":
    main()

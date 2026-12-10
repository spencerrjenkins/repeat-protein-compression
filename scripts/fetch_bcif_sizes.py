#!/usr/bin/env python3
"""Record BinaryCIF sizes for PDB samples, as a format-level baseline.

BinaryCIF files come from the RCSB ModelServer, then are measured raw and after gzip -9.
They are not like-for-like with whole mmCIF files: the ModelServer returns the model
and a subset of categories, so they carry less information. Comparisons must say so.

Usage: python3 -I scripts/fetch_bcif_sizes.py DATA_DIR RESULTS_DIR [SPLIT]
"""
import concurrent.futures
import csv
import os
import subprocess
import sys

USER_AGENT = "repeat-compression-benchmark/1.0"
MAX_INPUT_BYTES = 300_000_000


def measure(sample):
    url = f"https://models.rcsb.org/{sample}.bcif"
    pipeline = (f"curl -sS --fail -L -m 1200 -A '{USER_AGENT}' '{url}' | tee >(wc -c >&2) "
                "| gzip -9 -c | wc -c")
    proc = subprocess.run(["bash", "-c", "set -o pipefail; " + pipeline], capture_output=True,
                          text=True)
    if proc.returncode != 0:
        return sample, 0, 0, proc.stderr.strip()[:80]
    return sample, int(proc.stderr.strip().split()[-1]), int(proc.stdout.strip()), "ok"


def main():
    data, results = sys.argv[1], sys.argv[2]
    split = sys.argv[3] if len(sys.argv) > 3 else "test"
    with open(os.path.join(data, "manifest.tsv")) as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t")
                if r["split"] == split and r["kind"] == "structure" and r["url"].startswith("https://files.rcsb")]
    ids = [r["id"] for r in rows
           if os.path.getsize(os.path.join(data, "structures", r["id"] + ".cif")) <= MAX_INPUT_BYTES]
    with open(os.path.join(results, f"bcif_{split}.tsv"), "w") as out, \
            concurrent.futures.ThreadPoolExecutor(4) as pool:
        out.write("id\tbcif_bytes\tbcif_gzip_bytes\tstatus\n")
        for sample, raw, gz, status in pool.map(measure, ids):
            out.write(f"{sample}\t{raw}\t{gz}\t{status}\n")
            out.flush()


if __name__ == "__main__":
    main()

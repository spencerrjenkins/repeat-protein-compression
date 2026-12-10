#!/usr/bin/env python3
"""Measure compressed sizes for every sample and method in one split.

Every rpz archive is decompressed and compared byte for byte with its input, or, for
lossy runs, checked against its error bound. A failed check is recorded in the results
rather than dropped, and the analysis refuses to proceed if any exists. Timing is
measured separately (run_timing.py), since this script runs jobs in parallel.

Usage: python3 -I scripts/run_benchmark.py DATA_DIR RESULTS_DIR SPLIT [--jobs N] [--tag T]
           [--families a,b] [--no-baselines] [--rpz-args "..."] [--coders delta,s3]
"""
import argparse
import concurrent.futures
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

RPZ = "build/rpz"
CODERS = ("delta", "dict", "s1", "s2", "s3")
LOSSY_BOUNDS = (50, 100, 500)  # grid units: 0.05, 0.1 and 0.5 angstrom at 3 decimals
LOSSY_CODERS = ("dict", "s2", "s3")
SEQ_ABLATIONS = {"full": 63, "no_subst": 47, "no_reduced": 31, "no_tolerant": 59,
                 "no_copy": 7, "low_order": 0, "low_local": 2}
LARGE = 50_000_000          # bytes: above this, the slowest baselines are skipped
GIANT = 150_000_000         # bytes: above this, a sample runs alone to conserve memory

# name: (command, runs on files up to this size)
BASELINES = {
    "gzip9": (["gzip", "-9", "-c"], None),
    "bzip2": (["bzip2", "-9", "-c"], None),
    "xz9e": (["xz", "-9e", "-c", "-T1"], None),
    "zstd19": (["zstd", "-19", "--long=27", "-q", "-c"], None),
    "brotli": (["brotli", "-q", "11", "-w", "24", "-c"], LARGE),
}


def baseline_sizes(path):
    """Compressed size under each general-purpose tool."""
    size = os.path.getsize(path)
    rows = []
    for name, (cmd, limit) in BASELINES.items():
        if limit is not None and size > limit:
            continue
        with subprocess.Popen(cmd + [path], stdout=subprocess.PIPE) as proc:
            total = 0
            while True:
                chunk = proc.stdout.read(1 << 20)
                if not chunk:
                    break
                total += len(chunk)
        if proc.returncode != 0:
            raise RuntimeError(f"{name} failed on {path}")
        rows.append({"method": name, "output_bytes": total, "verified": "n/a"})
    return rows


def run_rpz(path, method, args, workdir, compare=None):
    """Compress, decompress and verify one sample; returns a result row."""
    archive = os.path.join(workdir, "a.rpz")
    output = os.path.join(workdir, "a.out")
    stats = os.path.join(workdir, "s.json")
    subprocess.run([RPZ, "c", *args, "--stats", stats, path, archive], check=True)
    subprocess.run([RPZ, "d", archive, output], check=True)
    with open(stats) as handle:
        row = json.load(handle)
    row["method"] = method
    if compare is None:
        same = subprocess.run(["cmp", "-s", path, output]).returncode == 0
        row["verified"] = "exact" if same else "MISMATCH"
    else:
        out = subprocess.run([RPZ, "compare", path, output], check=True,
                             stdout=subprocess.PIPE, text=True).stdout
        measured = json.loads(out)
        row["rmsd_angstrom"] = measured["rmsd_angstrom"]
        row["max_axis_angstrom"] = measured["max_axis_angstrom"]
        ok = measured["max_axis_angstrom"] <= compare / 1000.0 + 1e-9
        row["verified"] = "bound_ok" if ok else "BOUND_VIOLATED"
    return row


def process(sample, args):
    """Run all methods on one sample."""
    is_structure = sample["kind"] == "structure"
    folder = "structures" if is_structure else "sequences"
    suffix = ".cif" if is_structure else ".fa"
    path = os.path.join(args.data, folder, sample["id"] + suffix)
    if not os.path.exists(path):
        return []
    size = os.path.getsize(path)
    rows = [] if args.no_baselines else baseline_sizes(path)
    workdir = tempfile.mkdtemp(prefix="rpzbench")
    extra = args.rpz_args.split() if args.rpz_args else []
    try:
        if is_structure:
            for coder in args.coders:
                rows.append(run_rpz(path, coder, ["-s", coder, *extra], workdir))
            if args.lossy and size <= GIANT:
                for coder in LOSSY_CODERS:
                    for bound in LOSSY_BOUNDS:
                        rows.append(run_rpz(path, f"{coder}_e{bound}",
                                            ["-s", coder, "-e", str(bound), *extra], workdir,
                                            compare=bound))
        else:
            for name, mask in SEQ_ABLATIONS.items():
                # Collections get the full model and the copy-free model only.
                if size > LARGE and name not in ("full", "no_copy"):
                    continue
                rows.append(run_rpz(path, "seq_" + name, ["--seq-config", str(mask), *extra],
                                    workdir))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    for row in rows:
        row.update({"id": sample["id"], "kind": sample["kind"], "stratum": sample["stratum"],
                    "family": sample["family"], "split": sample["split"], "file_bytes": size})
    return rows


FIELDS = ["id", "kind", "stratum", "family", "split", "method", "file_bytes", "output_bytes",
          "verified", "format", "coder_used", "n_atoms", "n_residues", "n_polymer_chains", "text_bytes", "dict_bytes",
          "exception_bytes", "meta_bytes", "bfactor_bytes", "segment_bytes", "coord_bytes",
          "seq_residues", "seq_sequences", "seq_header_bytes", "seq_residue_bytes", "nsegments",
          "templated_residues", "atoms_by_source", "rmsd_angstrom", "max_axis_angstrom"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data")
    parser.add_argument("results")
    parser.add_argument("split")
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--tag", default="")
    parser.add_argument("--families", default="")
    parser.add_argument("--kind", default="")
    parser.add_argument("--ids", default="")
    parser.add_argument("--stratum", default="")
    parser.add_argument("--no-baselines", action="store_true")
    parser.add_argument("--no-lossy", dest="lossy", action="store_false")
    parser.add_argument("--rpz-args", default="")
    parser.add_argument("--coders", default=",".join(CODERS))
    args = parser.parse_args()
    args.coders = args.coders.split(",")

    with open(os.path.join(args.data, "manifest.tsv")) as handle:
        samples = [r for r in csv.DictReader(handle, delimiter="\t") if r["split"] == args.split]
    if args.families:
        wanted = set(args.families.split(","))
        samples = [s for s in samples if s["family"] in wanted]
    if args.ids:
        wanted = set(args.ids.split(","))
        samples = [s for s in samples if s["id"] in wanted]
    if args.stratum:
        samples = [s for s in samples if s["stratum"] == args.stratum]
    if args.kind:
        samples = [s for s in samples if s["kind"] == args.kind]

    def file_size(sample):
        folder, suffix = (("structures", ".cif") if sample["kind"] == "structure"
                          else ("sequences", ".fa"))
        path = os.path.join(args.data, folder, sample["id"] + suffix)
        return os.path.getsize(path) if os.path.exists(path) else 0

    small = sorted((s for s in samples if file_size(s) <= GIANT), key=file_size)
    giant = sorted((s for s in samples if file_size(s) > GIANT), key=file_size)

    os.makedirs(args.results, exist_ok=True)
    name = f"sizes_{args.split}{('_' + args.tag) if args.tag else ''}.tsv"
    out_path = os.path.join(args.results, name)
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()

        def emit(rows):
            for row in rows:
                if "atoms_by_source" in row:
                    row["atoms_by_source"] = ",".join(map(str, row["atoms_by_source"]))
                writer.writerow(row)
            handle.flush()

        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            futures = {pool.submit(process, s, args): s for s in small}
            for done, future in enumerate(concurrent.futures.as_completed(futures), 1):
                try:
                    emit(future.result())
                except Exception as err:
                    print(f"ERROR {futures[future]['id']}: {err}", file=sys.stderr)
                if done % 25 == 0:
                    print(f"{done}/{len(futures)}", file=sys.stderr, flush=True)
        for sample in giant:
            try:
                emit(process(sample, args))
                print(f"giant {sample['id']} done", file=sys.stderr, flush=True)
            except Exception as err:
                print(f"ERROR {sample['id']}: {err}", file=sys.stderr)


if __name__ == "__main__":
    main()

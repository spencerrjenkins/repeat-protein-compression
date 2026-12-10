#!/usr/bin/env python3
"""Measure speed and peak memory, serially and without other load.

Sizes do not depend on load, but times do, so timing runs one process at a time. Each
measurement is repeated and the median reported, with the spread kept alongside
(Kalibera and Jones, 2013). User plus system CPU time and maximum resident set come
from the operating system through /usr/bin/time.

Usage: python3 -I scripts/run_timing.py DATA_DIR RESULTS_DIR [--repeats N] [--tag T]
           [--methods a,b] ID...
"""
import argparse
import os
import re
import shutil
import statistics
import subprocess
import tempfile

METHODS = {
    "gzip9": (["gzip", "-9", "-c"], ["gzip", "-d", "-c"]),
    "xz9e": (["xz", "-9e", "-T1", "-c"], ["xz", "-d", "-T1", "-c"]),
    "zstd19": (["zstd", "-19", "--long=27", "-q", "-c"], ["zstd", "-d", "--long=27", "-q", "-c"]),
}
RPZ_CODERS = ("delta", "dict", "s1", "s2", "s3")


def timed(cmd, stdout_path):
    with open(stdout_path, "wb") as out:
        proc = subprocess.run(["/usr/bin/time", "-l"] + cmd, stdout=out, stderr=subprocess.PIPE,
                              text=True, check=True)
    text = proc.stderr
    match = re.search(r"([\d.]+) real\s+([\d.]+) user\s+([\d.]+) sys", text)
    rss = re.search(r"(\d+)\s+maximum resident set size", text)
    # macOS reports this value in bytes.
    return float(match.group(1)), float(match.group(2)) + float(match.group(3)), int(rss.group(1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data")
    parser.add_argument("results")
    parser.add_argument("ids", nargs="+")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--tag", default="")
    parser.add_argument("--methods", default="")
    args = parser.parse_args()
    workdir = tempfile.mkdtemp(prefix="rpztime")
    out_path = os.path.join(args.results, f"timing{'_' + args.tag if args.tag else ''}.tsv")
    wanted = set(args.methods.split(",")) if args.methods else None
    with open(out_path, "w") as log:
        log.write("id\tfile_bytes\tmethod\tdirection\tcpu_s_median\tcpu_s_min\tcpu_s_max\t"
                  "peak_rss_bytes\tmb_per_s\n")
        for sample in args.ids:
            path = os.path.join(args.data, "structures", sample + ".cif")
            coders = RPZ_CODERS
            if not os.path.exists(path):
                # Sequence files have one residue model and no coordinate coder.
                path = os.path.join(args.data, "sequences", sample + ".fa")
                coders = ("seq",)
            size = os.path.getsize(path)
            jobs = [(n, c + [path], d) for n, (c, d) in METHODS.items()
                    if wanted is None or n in wanted]
            coders = [c for c in coders if wanted is None or c in wanted]
            for name, ccmd, dcmd in jobs:
                archive = os.path.join(workdir, "a")
                measures = [timed(ccmd, archive) for _ in range(args.repeats)]
                dmeasures = [timed(dcmd + [archive], os.path.join(workdir, "b"))
                             for _ in range(args.repeats)]
                for direction, m in (("compress", measures), ("decompress", dmeasures)):
                    cpu = [x[1] for x in m]
                    med = statistics.median(cpu)
                    log.write(f"{sample}\t{size}\t{name}\t{direction}\t{med:.3f}\t{min(cpu):.3f}\t"
                              f"{max(cpu):.3f}\t{max(x[2] for x in m)}\t{size / 1e6 / max(med, 1e-3):.2f}\n")
                log.flush()
            for coder in coders:
                archive = os.path.join(workdir, "a.rpz")
                sink = os.path.join(workdir, "b")
                measures = [timed(["build/rpz", "c", *([] if coder == "seq" else ["-s", coder]), path, archive], sink)
                            for _ in range(args.repeats)]
                dmeasures = [timed(["build/rpz", "d", archive, sink + ".out"], sink)
                             for _ in range(args.repeats)]
                for direction, m in (("compress", measures), ("decompress", dmeasures)):
                    cpu = [x[1] for x in m]
                    med = statistics.median(cpu)
                    log.write(f"{sample}\t{size}\t{coder}\t{direction}\t{med:.3f}\t{min(cpu):.3f}\t"
                              f"{max(cpu):.3f}\t{max(x[2] for x in m)}\t{size / 1e6 / max(med, 1e-3):.2f}\n")
                log.flush()
    shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    main()

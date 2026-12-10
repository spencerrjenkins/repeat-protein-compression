#!/usr/bin/env python3
"""Download everything in the manifest and record its provenance.

Files are stored decompressed under DATA_DIR/{structures,sequences}. A SHA-256 and
size are recorded for each, so that the corpus used for the published numbers can be
verified later. Samples that cannot be fetched are logged, not silently dropped.

Usage: python3 -I scripts/fetch_corpus.py DATA_DIR [--max-workers N]
"""
import concurrent.futures
import csv
import gzip
import hashlib
import os
import subprocess
import sys

USER_AGENT = "repeat-compression-benchmark/1.0"


def extract_from_archive(url, data_dir, path):
    """Copy one gzip-compressed member out of a proteome archive by byte range.

    Reading by recorded offset never interprets a member name as a file path.
    """
    _, archive, offset, size = url.split(":")
    with open(os.path.join(data_dir, "raw", archive), "rb") as handle:
        handle.seek(int(offset))
        blob = handle.read(int(size))
    with open(path, "wb") as out:
        out.write(gzip.decompress(blob))


def fetch_one(row, data_dir):
    """Download one sample; returns (id, status, size, sha256)."""
    folder = "structures" if row["kind"] == "structure" else "sequences"
    suffix = ".cif" if row["kind"] == "structure" else ".fa"
    path = os.path.join(data_dir, folder, row["id"] + suffix)
    if row["url"].startswith("tar:") and not os.path.exists(path):
        extract_from_archive(row["url"], data_dir, path)
    if not (os.path.exists(path) and os.path.getsize(path) > 0):
        tmp = path + ".part"
        # The system curl verifies TLS against the system trust store.
        status = subprocess.run(
            ["curl", "-sS", "--fail", "-L", "-m", "3000", "-A", USER_AGENT, "--retry", "4",
             "--retry-delay", "5", "-o", tmp, row["url"]], stderr=subprocess.PIPE, text=True)
        if status.returncode != 0:
            if os.path.exists(tmp):
                os.remove(tmp)
            return row["id"], f"curl_{status.returncode}", 0, ""
        with open(tmp, "rb") as handle:
            magic = handle.read(2)
        if magic == b"\x1f\x8b":
            with gzip.open(tmp, "rb") as src, open(path, "wb") as dst:
                while True:
                    chunk = src.read(1 << 20)
                    if not chunk:
                        break
                    dst.write(chunk)
            os.remove(tmp)
        else:
            os.replace(tmp, path)
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
    return row["id"], "ok", os.path.getsize(path), digest.hexdigest()


def main():
    data_dir = sys.argv[1]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    os.makedirs(os.path.join(data_dir, "structures"), exist_ok=True)
    os.makedirs(os.path.join(data_dir, "sequences"), exist_ok=True)
    with open(os.path.join(data_dir, "manifest.tsv")) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    with concurrent.futures.ThreadPoolExecutor(workers) as pool, \
            open(os.path.join(data_dir, "provenance.tsv"), "w") as log:
        log.write("id\tstatus\tbytes\tsha256\n")
        futures = [pool.submit(fetch_one, row, data_dir) for row in rows]
        failed = 0
        for future in concurrent.futures.as_completed(futures):
            sample, status, size, digest = future.result()
            log.write(f"{sample}\t{status}\t{size}\t{digest}\n")
            log.flush()
            if status != "ok":
                failed += 1
                print(f"FAILED {sample}: {status}", file=sys.stderr)
    print(f"done: {len(rows) - failed}/{len(rows)} samples", file=sys.stderr)


if __name__ == "__main__":
    main()

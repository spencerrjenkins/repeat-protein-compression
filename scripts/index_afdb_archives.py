#!/usr/bin/env python3
"""List the mmCIF members of AlphaFold DB proteome archives with their byte ranges.

Usage: python3 -I scripts/index_afdb_archives.py DATA_DIR ARCHIVE...
"""
import os
import re
import sys
import tarfile

PATTERN = re.compile(r"^(AF-[A-Z0-9]+-F[0-9]+)-model_v[0-9]+\.cif\.gz$")


def main():
    raw_dir = os.path.join(sys.argv[1], "raw")
    with open(os.path.join(raw_dir, "afdb_index.tsv"), "w") as out:
        for archive in sys.argv[2:]:
            with tarfile.open(os.path.join(raw_dir, archive), "r:") as tar:
                for member in tar:
                    match = PATTERN.match(os.path.basename(member.name))
                    if match and member.isfile():
                        out.write(f"{match.group(1)}\t{archive}\t{member.offset_data}\t{member.size}\n")


if __name__ == "__main__":
    main()

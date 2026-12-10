#!/usr/bin/env python3
"""Substitute generated tables into the report source; stop on any unresolved name.

Usage: python3 -I scripts/assemble_report.py SOURCE.md TABLE_DIR OUTPUT.md
"""
import os
import re
import sys


def main():
    source, tables, output = sys.argv[1:4]
    with open(source) as handle:
        text = handle.read()

    def replace(match):
        with open(os.path.join(tables, match.group(1) + ".md")) as table:
            return table.read().rstrip()
    text = re.sub(r"\{\{(\w+)\}\}", replace, text)
    with open(output, "w") as handle:
        handle.write(text)


if __name__ == "__main__":
    main()

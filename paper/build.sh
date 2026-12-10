#!/bin/sh
# Regenerate tables and figures, substitute the tables into the report, and build the PDF.
set -eu
cd "$(dirname "$0")/.."
python3 -I scripts/make_tables.py results paper/tables
python3 scripts/make_figures.py results/analysis.json results/sizes_test_struct.tsv \
    results/sizes_test_rerun.tsv --out paper/figures
python3 -I scripts/assemble_report.py paper/report.src.md paper/tables paper/report.md
cd paper
pandoc report.md -o report.pdf --pdf-engine=xelatex --from markdown+pipe_tables

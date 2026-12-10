#!/bin/sh
# Reproduce the benchmark corpus: AlphaFold DB archives, then manifest, then samples.
set -eu
DATA=${1:-data}
BASE=https://ftp.ebi.ac.uk/pub/databases/alphafold/latest
ARCHIVES="UP000000625_83333_ECOLI_v6.tar UP000002311_559292_YEAST_v6.tar"
mkdir -p "$DATA/raw"
# The archive server can be slow, so the predicted stratum is built last.  It draws
# from its own random generator, so adding it leaves every other stratum unchanged.
python3 -I scripts/build_manifest.py "$DATA"
python3 -I scripts/fetch_corpus.py "$DATA"
for f in $ARCHIVES; do
    curl -sS -C - --retry 20 --retry-all-errors --retry-delay 30 -o "$DATA/raw/$f" "$BASE/$f"
done
python3 -I scripts/index_afdb_archives.py "$DATA" $ARCHIVES
python3 -I scripts/build_manifest.py "$DATA"
python3 -I scripts/fetch_corpus.py "$DATA"

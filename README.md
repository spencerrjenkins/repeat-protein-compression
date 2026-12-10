# rpz: compressing proteins with repeating units

`rpz` is a research codec testing three ways to exploit repeating or quasi-repeating units in protein sequence and structure files. The findings are in `paper/report.pdf`; the literature review is in `reports/Repeat protein compression strategies.md`.

**Status: research code, not an archival format.** Decoding has been verified on one compiler and machine only, and it uses floating-point arithmetic in the decode path. Keep your originals unless you have verified cross-platform decoding yourself. Archives do not support random access.

## Build and test

Requires a C17 compiler and make, with no external libraries.

```sh
make          # build/rpz
make test     # unit tests, round trips and corruption tests, under ASan and UBSan
```

## Use

```sh
build/rpz c -s s3 input.cif output.rpz     # lossless, local-frame templates (default)
build/rpz c -s s2 input.cif output.rpz     # lossless, rigid-body templates
build/rpz c -s s3 -e 100 input.cif out.rpz # per-axis bound of 0.1 A, at 3 decimals
build/rpz c input.fa output.rpz            # FASTA: residue model
build/rpz d output.rpz restored.cif        # decompress, verifying CRC-32
build/rpz compare a.cif b.cif              # coordinate differences
```

`-s` also accepts `delta`, `dict` (the no-repeat control) and `s1`. For multi-chain files, the best size comes from trying both `s2` and `s3`. `--stats PATH` writes stream sizes as JSON, and `rpz` with no arguments lists every option.

## Reproduce

```sh
sh scripts/get_corpus.sh data            # about 6 GB; manifests use a fixed seed
sh scripts/run_all_test.sh               # held-out benchmark; several hours
python3 -I scripts/analyze.py results/sizes_test_seq.tsv results/sizes_test_struct.tsv \
    results/sizes_test_rerun.tsv --out results/analysis
python3 -I scripts/analyze_specificity.py data results/sizes_test_struct.tsv \
    results/sizes_test_rerun.tsv --out results/specificity.json
sh scripts/run_timing_all.sh             # serial; run on an idle machine
sh paper/build.sh                        # tables, figures and PDF
```

`run_all_test.sh` now completes all samples, so a fresh run makes `sizes_test_rerun.tsv` unnecessary. Drop it from the commands above in that case. Requires gzip, bzip2, xz, zstd, brotli, Python 3 with NumPy, SciPy and matplotlib, and pandoc with XeLaTeX for the PDF. Database contents change over time, so a later fetch may differ; `data/provenance.tsv` records what was used here.

## Layout

| Path | Contents |
| --- | --- |
| `src/` | Codec: arithmetic coder, mixing, residue model, mmCIF columns, geometry, template search, coordinate coders, container, CLI |
| `tests/` | Unit tests, round-trip and corruption tests, fixtures |
| `scripts/` | Corpus, benchmark, statistics, timing, figures and tables |
| `data/` | Manifest, provenance and downloaded samples |
| `results/` | Per-sample sizes, analysis JSON, timing, code-freeze record |
| `paper/` | Report source, generated tables and figures, PDF |
| `research_notes/`, `reports/` | Literature notes and review; unreviewed measurement scripts |

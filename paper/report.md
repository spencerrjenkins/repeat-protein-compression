---
title: "Where repeat-aware compression pays in protein files: chains rather than units"
subtitle: "Three strategies implemented in C and tested on a held-out corpus of 371 structures and 22 sequence files"
date: "10 December 2026"
geometry: margin=2.2cm
fontsize: 10pt
mainfont: "Helvetica Neue"
monofont: "Menlo"
colorlinks: true
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \AtBeginEnvironment{longtable}{\footnotesize}
---

# Abstract

Proteins built from repeating units suggest an obvious compression idea: code each unit against an earlier one. We tested that idea with three strategies, implemented from one C code base with one residual coder. S1 is a copy-expert residue model with sequence-derived, translation-only coordinate copying. S2 uses rigid-body templates with a measured rate test. S3 uses closed-loop coding in template-guided local frames. All were compared with a no-repeat control built from the same coder. After tuning on separate development families, we froze the codec and evaluated it on 371 mmCIF structures (4.33 GB) and 22 sequence files (355 MB). All 2,004 lossless runs decoded byte-exact, and all 3,267 bounded runs met their bound.

**Repeating units within one chain gave almost nothing that could be attributed to the repeats.** On single-chain entries, S2's median gain over the control was 0.00% and S3's was 1.35% in repeat families against 1.02% in non-repeat families (exploratory Mann-Whitney p = 0.061). **Repeated chains gave a great deal.** On 36ZA (2,888 chains, 1.2 GB) the coordinate stream fell from 23.26 bits per atom under the control to 3.94 under S2, and the file compressed to 11.0 MB against 122.0 MB for xz -9e. S2 was strongest on near-exact copies and S3 on looser copies, so choosing per file gives the best total: 107.0 MB across the corpus, against 435.2 MB for xz and 162.8 MB for the control. S1's coordinate half was worth 0.1%, as the geometry predicted, while its copy experts saved a median 10.9% on residue streams, with gains that tracked repeat identity. Against xz, the typical file shrank by about 45%, but the repeat-free control captures nearly all of that on files with few chains.

# 1. The question and the short answer

The brief asked how to exploit repeating or quasi-repeating units to store and ingest protein files, some of them massive. The practical answers are:

1. **For multi-chain entries, use template coding, choosing S2 or S3 per file.** This is where massive files come from and where the large gains are.
2. **For a single chain with internal repeats, do not expect repeat coding to pay.** Natural units differ too much. Most of the file-size saving comes from good column and local-geometry modelling, which needs no repeats.
3. **For sequence-only data, use copy experts.** Gains are large for low-complexity and near-identical sequences, and close to zero for diverged structured domains.
4. **If exact coordinates are not required, a bounded mode saves far more than any repeat model.** A 0.1 Å bound cut the median coordinate rate from 29.13 to 9.45 bits per atom on the control, a 68% saving that needs no repeat detection. This is defensible for experimental data within its coordinate precision, but not for predicted models on physical grounds.
5. **For frequent ingest, this codec is a storage format and not a working format.** Decompression at about 13 MB/s is far slower than general-purpose decoders, so decompress once and cache, or keep a fast format for active data.

The rest of this report gives the basis for these claims and their limits. The literature review behind the strategy choice is in `reports/Repeat protein compression strategies.md`. It predates the experiments, so its projections are hypotheses, tested in section 5.

# 2. Why these three strategies

Natural structured repeats conserve fold while discarding residues. Tandem units typically share about 10-25% identity and superpose at about 1-2 Å, while perfect repeats are concentrated in designs and disordered sequences (Jorda et al. 2010; own unreviewed measurement in the research notes). The largest files, meanwhile, are assemblies of many chains (Valasatava et al. 2017 tested such redundancy; RCSB entry statistics are in the literature report). Each strategy tests one route from this biology to fewer bits.

**S1: copy experts on residues, translated copies on coordinates.** XM showed that copy experts combined by a Bayesian mixture outperform earlier protein compressors (Cao et al. 2007). Context-mixing tools extended this with substitution-tolerant context models (Pratas et al. 2017) and logistic mixing (Mahoney 2013; Knoll and de Freitas 2012). AC and AC2 are the closest comparators (Hosseini et al. 2019; Silva et al. 2021). We added two features: a copy expert whose miss probability follows learned substitution counts, and seeds over a reduced alphabet (Murphy et al. 2000). Transferring the same pointers to coordinates as pure translations is the naive application of sequence methods. Solenoids and toroids rotate from unit to unit (Kobe and Kajava 2000; Di Domenico et al. 2014), so we expected this half to fail, and it serves as a negative control.

**S2: rigid-body templates.** Valasatava et al. (2017) superposed identical chains and measured 20.6% lossless gain on repeated subunits, but only about 7% across the archive, and judged that not worth the added complexity. Their backend was gzip. We asked whether the conclusion holds against an entropy-coded local predictor, with templates accepted by a measured rate test in the spirit of minimum description length (Rivals et al. 1997). The superposition uses Horn's quaternion method (Horn 1987), and quantised transforms are stored so that the decoder needs no search.

**S3: closed-loop template-guided local frames.** A global superposition charges curvature and hinge motion to every atom. A frame built from already-decoded atoms removes those large-scale differences and lets a template supply only local conformation. Residuals are computed against reconstructed values on a Cartesian integer grid, giving lossless coding at zero bound and a hard per-axis bound otherwise (Weinberger et al. 2000; Di and Cappello 2016). Foldcomp integrates internal coordinates open-loop and needs anchors to contain accumulated error (Kim et al. 2023), which closed-loop coding avoids. Our search found no published method combining these components, but that absence is search-bounded, and we make no priority claim (section 7).

# 3. Implementation

The code is about 6,300 lines of C17, compiled with `-Wall -Wextra -Wpedantic -Wshadow -Wconversion` and `-ffp-contract=off -fno-fast-math`. All strategies share a 32-bit binary arithmetic coder (Witten et al. 1987), logistic mixing with adaptive probability maps, and one Elias-gamma-binarised integer coder. Shared parts mean that a difference between coders reflects the prediction rather than the back end.

A conforming mmCIF `atom_site` loop is parsed into typed columns and regenerated byte for byte, with exceptions stored for cells that do not fit. Text outside the loop goes through an order-N context-mixing byte coder. Any file that cannot be regenerated falls back to raw mode. The container carries a CRC-32.

Five coordinate coders share a closed-loop framework:

| Coder | Prediction source |
| --- | --- |
| Delta | Previous atom, in the Cartesian grid |
| Control | Local frame, from the most recent residue of the same type in a similar backbone state; no repeat search |
| S1 | Sequence-derived tolerant pointers, translation only, arbitrated against the previous atom |
| S2 | Rigid quantised quaternion and shift per segment, from a template found by seeding and X-drop extension (Altschul et al. 1990) |
| S3 | Local frames guided by templates from the same search |

S2 and S3 are protected from loss by construction. A dry run of the control supplies a per-atom cost, segments are accepted against those measured costs, and the encoder falls back to the control when the whole file would not improve. An earlier version assumed a constant baseline noise instead of measuring it; this made S2 worse than the control during development, so it was replaced. Also during development, blending template and control predictions (weights 0.25 and 0.5) worsened every repeat family and was rejected.

The residue model mixes orders 0-3, hashed orders 4-5, a fast local model, a tolerant context model and up to eight copy experts, with each feature switchable for ablation.

# 4. Evaluation design

## 4.1 Corpus

The corpus samples the conditions that could change the answer. Random strata limit selection by us, and curated strata guarantee coverage of known repeat classes.

| Stratum | Test samples | Dev samples | Why it is included |
| --- | ---: | ---: | ------------ |
| Curated repeats | 115 | 33 | Named repeat classes (ankyrin, TPR, armadillo, HEAT, LRR, Kelch, Ig/Fn3, solenoids, collagen, coiled coil and others), including tight and loose ones |
| RepeatsDB random, PDB | 75 | 0 | Unbiased draw per class from RepeatsDB annotations (Clementel et al. 2025) |
| RepeatsDB random, AlphaFold | 69 | 0 | Predicted models from the E. coli and yeast AFDB archives (Tunyasuvunakool et al. 2021) |
| Random PDB monomers | 30 | 0 | Baseline for ordinary single chains |
| Random PDB oligomers | 40 | 0 | Baseline for ordinary multi-chain entries, including X-ray non-crystallographic symmetry |
| Large assemblies | 23 | 0 | Capsids, filaments and ribosomes; ribosomes are large but not repetitive |
| Giant entries | 8 | 0 | The massive-file case, up to 36ZA at 1.2 GB; 3J3Q and 3J3Y are model-derived with high inter-chain variation (Zhao et al. 2013) |
| Non-repeat controls | 11 | 6 | Classical single-domain proteins, as a check on specificity |
| Giant repeat proteins (sequence) | 16 | 4 | Nebulin, mucins, filaggrins, silk, AHNAK and others, spanning perfect to highly diverged repeats |
| Sequence collections | 6 | 1 | Repeat keyword sets, TTN orthologs, proteomes as baselines |

The development and test sets are split by family, and the development families (consensus designs, amyloid fibrils, WD40 propellers, a control set; titin, ankyrin and collagen sequences) do not appear in the test set. The random draws use a fixed seed, and the AlphaFold stratum draws from a separate generator, so adding it left the other strata unchanged. Provenance is recorded in `data/provenance.tsv`.

## 4.2 Protocol

Tuning used development data only, and the code was frozen with hashes recorded in `results/code_freeze.txt` before the test run. Planned comparisons were fixed in `scripts/analyze.py` before it ran, though they were not registered with any external body. Every archive was decompressed in a separate process and compared byte for byte, or checked against its bound by a separate comparison program, as Kryukov et al. (2020) recommend. The analysis refuses to run on a failed check.

Structures of one family are not independent, so the family is the unit of inference. Values are averaged within each family, then compared with two-sided Wilcoxon signed-rank tests (Demšar 2006) under Holm correction within each battery (Holm 1979). Effects are Hodges-Lehmann estimates with family-level bootstrap intervals, and rank-biserial correlations (Kerby 2014). The primary metric is coordinate stream plus template bits per atom, since text outside the atom loop dominates small files. Whole-file sizes are reported as well.

## 4.3 One deviation after the freeze

The first test run lost 12 samples. At the 500 mÅ bound, rounding can shorten a column's widest token, while the decoded file keeps its original padding. The comparison program reused the strict parser, which declines rows it cannot regenerate exactly, and the benchmark discarded the whole sample on that exception. The decoded files were valid. We changed only the comparison program, added a regression test, and reran those 12 samples before analysing anything. Omitting them would have biased the sample. Across 30 spot checks on 6 structures, including affected ones, the fixed build produced archives byte-identical to the frozen build's, and the frozen decoder reproduced the fixed decoder's output on the case tested. The amendment and new hashes are in `results/code_freeze.txt`.

# 5. Results

## 5.1 Overall size

All coders beat all general-purpose compressors in total (Table 1). The repeat-free control took the corpus from 435.2 MB under xz to 162.8 MB. Template coding removed a further 49-56 MB depending on the coder, almost all from the 8 giants: outside them, control-to-S3 is only 35.8 to 34.0 MB. These totals are dominated by the largest files, and 36ZA alone is 28% of the input, so they should be read alongside the family medians in Table 2.

*Table 1. Total compressed size by method, with compression ratio.*

| Method | All 371 structures, MB (ratio) | 363 without giants | 8 giants |
| --------------------------------------- | -------------: | ------------: | -------------: |
| Input | 4,333.1 | 582.2 | 3,750.9 |
| gzip -9 | 887.3 (4.9x) | 132.5 (4.4x) | 754.8 (5.0x) |
| bzip2 -9 | 646.4 (6.7x) | 101.3 (5.7x) | 545.1 (6.9x) |
| zstd -19 | 548.8 (7.9x) | 89.3 (6.5x) | 459.5 (8.2x) |
| xz -9e | 435.2 (10.0x) | 73.7 (7.9x) | 361.5 (10.4x) |
| Delta | 217.4 (19.9x) | 42.1 (13.8x) | 175.4 (21.4x) |
| S1 | 209.8 (20.6x) | 41.4 (14.1x) | 168.5 (22.3x) |
| Control | 162.8 (26.6x) | 35.8 (16.3x) | 127.0 (29.5x) |
| S2 | 111.3 (38.9x) | 34.4 (16.9x) | 76.9 (48.8x) |
| S3 | 114.3 (37.9x) | 34.0 (17.1x) | 80.3 (46.7x) |
| Better of S2 and S3, per file (derived) | 107.0 (40.5x) | 33.9 (17.2x) | 73.1 (51.3x) |

The "better of S2 and S3" row is computed from measured sizes, assuming a per-file choice costing one extra compression. The codec does not yet offer this as a mode. S3 gave the smaller file on 354 of 371 entries, S2 on 14, with 3 ties. S2's few wins are large ones.

![Coordinate rate by coder and stratum. Delta and S1 nearly coincide except on giant entries, and strata with one to three families (assemblies, giants, controls) are descriptive only.](figures/fig1_coordinate_rate_by_stratum.pdf){width=85%}

*Table 2. Family-median bits per atom by stratum. Coder columns are the coordinate stream including templates. The last two columns are whole-file.*

| Stratum | Samples | Families | Delta | S1 | Control | S2 | S3 | xz -9e, whole | S3, whole |
| --------------------------- | -------: | --------: | -----: | -----: | -------: | -----: | -----: | -----: | -----: |
| Large assemblies | 23 | 3 | 36.40 | 36.40 | 26.38 | 26.38 | 26.04 | 111.5 | 49.1 |
| Giant entries | 8 | 1 | 36.31 | 35.01 | 25.86 | 16.89 | 16.96 | 81.6 | 21.3 |
| Curated repeats | 115 | 13 | 37.78 | 37.75 | 29.98 | 29.98 | 29.21 | 156.7 | 92.0 |
| RepeatsDB random, PDB | 75 | 24 | 37.92 | 37.90 | 29.17 | 29.11 | 27.95 | 163.9 | 93.3 |
| RepeatsDB random, AlphaFold | 69 | 9 | 38.03 | 38.03 | 29.08 | 29.08 | 28.72 | 126.6 | 59.4 |
| Random PDB oligomers | 40 | 40 | 37.50 | 37.38 | 28.89 | 28.83 | 27.03 | 136.8 | 70.2 |
| Random PDB monomers | 30 | 30 | 38.36 | 38.33 | 31.90 | 31.90 | 31.54 | 162.6 | 99.2 |
| Non-repeat controls | 11 | 1 | 38.78 | 38.60 | 32.76 | 32.63 | 31.86 | 194.0 | 126.7 |

For orientation only, BinaryCIF plus gzip gave 136.3 MB on the 297 structures available in that format, against 54.3 MB for S3 and 133.8 MB for xz (Table 3). This is not like for like: BinaryCIF is a queryable binary format with a different content contract, while our output reproduces the mmCIF byte for byte and does not support queries.

*Table 3. Sizes on structures with a BinaryCIF download.*

| Format (297 structures) | MB |
| ---------------- | -----: |
| BinaryCIF | 613.3 |
| BinaryCIF + gzip | 136.3 |
| xz -9e | 133.8 |
| S3 | 54.3 |

## 5.2 Planned tests

*Table 4. All structures. Metric: coordinate bits per atom, except the xz rows, which are whole-file.*

| Comparison (A vs B) | Families | Median A | Median B | HL of A-B [95% CI] | Median % | r | Holm p |
| -------------------- | --------: | ------: | ------: | --------------------------: | ------: | -----: | ------: |
| S1 vs delta | 121 | 37.82 | 37.85 | -0.053 [-0.076, -0.043] | -0.1 | -0.96 | <0.001 |
| control vs delta | 121 | 29.40 | 37.85 | -8.492 [-8.888, -8.099] | -22.5 | -1.00 | <0.001 |
| S2 vs control | 121 | 29.28 | 29.40 | -0.009 [-0.104, -0.001] | +0.0 | -1.00 | <0.001 |
| S3 vs control | 121 | 28.30 | 29.40 | -1.171 [-1.438, -1.003] | -3.4 | -1.00 | <0.001 |
| S2 vs S3 | 121 | 29.28 | 28.30 | +0.931 [+0.763, +1.082] | +2.7 | +0.92 | <0.001 |
| S2 vs xz, whole file | 121 | 81.92 | 146.12 | -67.815 [-69.510, -66.549] | -44.2 | -1.00 | <0.001 |
| S3 vs xz, whole file | 121 | 81.57 | 146.12 | -68.832 [-70.668, -67.529] | -44.9 | -1.00 | <0.001 |

*Table 5. Entries with one polymer chain.*

| Comparison (A vs B) | Families | Median A | Median B | HL of A-B [95% CI] | Median % | r | Holm p |
| ---------------- | --------: | ------: | ------: | -----------------------: | ------: | -----: | ------: |
| S1 vs delta | 63 | 38.18 | 38.20 | -0.022 [-0.027, -0.016] | -0.1 | -0.90 | <0.001 |
| control vs delta | 63 | 31.02 | 38.20 | -7.536 [-7.974, -7.089] | -18.9 | -1.00 | <0.001 |
| S2 vs control | 63 | 31.02 | 31.02 | +0.000 [+0.000, +0.000] | +0.0 | -0.87 | 0.003 |
| S3 vs control | 63 | 30.60 | 31.02 | -0.391 [-0.441, -0.342] | -1.2 | -1.00 | <0.001 |
| S2 vs S3 | 63 | 31.02 | 30.60 | +0.389 [+0.342, +0.439] | +1.2 | +1.00 | <0.001 |

*Table 6. Entries with two or more polymer chains.*

| Comparison (A vs B) | Families | Median A | Median B | HL of A-B [95% CI] | Median % | r | Holm p |
| ---------------- | --------: | ------: | ------: | -----------------------: | ------: | -----: | ------: |
| S1 vs delta | 80 | 37.30 | 37.37 | -0.104 [-0.312, -0.069] | -0.2 | -0.98 | <0.001 |
| control vs delta | 80 | 28.51 | 37.37 | -9.091 [-9.572, -8.665] | -23.4 | -1.00 | <0.001 |
| S2 vs control | 80 | 28.39 | 28.51 | -0.244 [-0.461, -0.020] | -0.0 | -1.00 | <0.001 |
| S3 vs control | 80 | 26.71 | 28.51 | -1.872 [-2.307, -1.621] | -6.2 | -1.00 | <0.001 |
| S2 vs S3 | 80 | 28.39 | 26.71 | +1.403 [+1.225, +1.607] | +5.3 | +0.91 | <0.001 |

**The small p-values need care.** With 121 families, a 0.1% effect (S1 against delta) reaches p < 0.001. S2 and S3 also cannot lose more than a few bytes to the control, because of the fallback, so the direction of their rank-biserial correlations is partly built in. The magnitudes, not the p-values, are the result. S2's median gain over the control is 0.0%, and S3's is 3.4%.

## 5.3 Internal repeats versus chain copies

This section is exploratory: the analysis was added after we saw the planned results, when non-repeat controls showed a gain similar to curated repeats. Its p-values are uncorrected.

Restricting to single-chain entries removes chain copies, leaving only internal similarity to exploit. S2 finds essentially nothing (Table 7). S3 gains between about 1% and 2.4% in every stratum, including the non-repeat ones, and the repeat-versus-other difference is about a third of a percentage point (Table 8). This agrees with S3's template coverage: 39-40% of residues in non-repeat strata use templates (Table 13), presumably because helices and strands recur in any protein, though we did not test that attribution. **S3's single-chain gain therefore mostly reflects generic local-structure recurrence, not repeat structure.**

*Table 7. Single-chain median gain over the control, with family bootstrap intervals.*

| Stratum (single-chain entries) | Samples | Families | S2 gain, % | S3 gain, % |
| --------------------------- | -------: | --------: | -----------------: | -----------------: |
| Large assemblies | 4 | 2 | 0.00 [0.00, 0.00] | 1.25 [0.99, 1.51] |
| Non-repeat controls | 8 | 1 | 0.00 [0.00, 0.00] | 2.40 [2.40, 2.40] |
| Random PDB monomers | 25 | 25 | 0.00 [0.00, 0.00] | 1.01 [0.83, 1.21] |
| Curated repeats | 44 | 10 | 0.00 [0.00, 0.00] | 1.66 [1.08, 1.84] |
| RepeatsDB random, AlphaFold | 69 | 9 | 0.00 [0.00, 0.03] | 1.19 [1.10, 1.74] |
| RepeatsDB random, PDB | 22 | 16 | 0.00 [0.00, 0.00] | 1.33 [1.00, 1.69] |

*Table 8. Repeat against non-repeat families, single-chain entries. AUC is the probability that a random repeat family gains more than a random non-repeat family.*

| Coder | Repeat families | Other families | Repeat median, % | Other median, % | AUC | p |
| ----- | --------: | --------: | -------: | -------: | ----: | -----: |
| S2 | 35 | 26 | 0.00 | 0.00 | 0.62 | 0.029 |
| S3 | 35 | 26 | 1.35 | 1.02 | 0.64 | 0.061 |

Chains behave differently (Tables 9-10, Figure 2). Gains rise with chain count, and they are much larger for electron microscopy than for X-ray. For X-ray multi-chain entries the median S2 gain is 0.0%, with an interval reaching only 0.13%, while S3 finds 5.9% in the same data. So there is redundancy that a rigid transform with an all-atom rate test does not reach. A plausible reason is that X-ray non-crystallographic copies differ by more than the residual noise of a good local predictor, which is what the arithmetic in the literature report predicted; we did not test this mechanism directly. The method difference fits the reported near-rounding-level EM copies (notes' own measurements; Kufareva and Abagyan 2012 for mixed sets). The EM intervals are wide, with 10 families.

*Table 9. Multi-chain median gain by experimental method.*

| Method (2+ chains) | Samples | Families | Control, bits/atom | S2 gain, % | S3 gain, % |
| ------- | -------: | --------: | ---------: | -------------------: | -------------------: |
| X-ray | 154 | 67 | 28.74 | 0.00 [0.00, 0.13] | 5.91 [4.86, 6.57] |
| EM | 29 | 10 | 25.16 | 25.92 [0.00, 60.27] | 39.14 [4.04, 57.31] |
| NMR | 9 | 8 | 21.68 | 0.00 [0.00, 0.00] | 6.85 [4.79, 20.67] |
| other | 1 | 1 | 38.44 | 0.00 [0.00, 0.00] | 1.43 [1.43, 1.43] |

*Table 10. Multi-chain median gain by chain count (sample medians).*

| Polymer chains | Samples | Control, bits/atom | S2 gain, % | S3 gain, % |
| ---------- | -------: | ---------: | -----: | -----: |
| 2-3 | 99 | 29.49 | 0.00 | 4.10 |
| 4-11 | 56 | 27.68 | 0.00 | 6.71 |
| 12-59 | 24 | 25.31 | 0.98 | 12.85 |
| 60 or more | 14 | 25.42 | 0.06 | 9.20 |

![Per-sample coordinate size relative to the control. Points at 0 for S2 are mostly fallbacks to the control.](figures/fig2_gain_against_chain_count.pdf){width=90%}

The largest files show the difference between the two template methods clearly (Table 11). S2 wins on 36ZA, 8CKB, 9MJN and 7Y7A, where many chains are nearly exact copies: S2's explicit transform plus near-zero residual beats S3's per-atom modelling cost. S3 wins on 9FQR, 8GLV, 3J3Q and 3J3Y, which have looser copies. 3J3Q is the instructive case, an MD-derived model whose hexamers differ by 2.3-3.6 Å (Zhao et al. 2013). S2 falls back entirely and S3 saves 2.9%. Ribosomes (4V88, 4V6X, 6QZP, 4UG0) are large without being repetitive and gain 2% or less from S3, as expected.

*Table 11. Entries above 200,000 atoms. Rates are coordinate bits per atom. "Best" is the better whole-file size of S2 and S3.*

| Entry | Method | Chains | M atoms | Delta | Control | S2 | S3 | xz, MB | Best, MB |
| ----- | ------: | ------: | -----: | -----: | -------: | -----: | -----: | -----: | -----: |
| 36ZA | EM | 2888 | 11.17 | 36.33 | 23.26 | 3.94 | 7.13 | 122.0 | 11.0 |
| 9FQR | EM | 1574 | 4.53 | 36.29 | 26.24 | 25.51 | 23.22 | 49.1 | 17.1 |
| 8GLV | EM | 1177 | 3.97 | 36.29 | 25.16 | 25.06 | 21.6 | 45.5 | 13.8 |
| 8CKB | EM | 1445 | 3.87 | 36.35 | 25.11 | 5.91 | 8.34 | 38.6 | 4.8 |
| 9MJN | EM | 1996 | 3.82 | 36.35 | 24.14 | 4.24 | 7.01 | 40.7 | 3.8 |
| 7Y7A | EM | 1792 | 2.50 | 36.42 | 26.2 | 13.67 | 14.33 | 25.3 | 5.6 |
| 3J3Q | EM | 1356 | 2.44 | 36.06 | 29.95 | 29.95 | 29.08 | 22.7 | 9.8 |
| 3J3Y | EM | 1176 | 2.12 | 36.36 | 26.85 | 26.85 | 25.0 | 17.7 | 7.1 |
| 4V88 | X-ray | 154 | 0.42 | 36.2 | 27.63 | 27.62 | 27.07 | 6.2 | 3.0 |
| 4Y4O | X-ray | 100 | 0.30 | 36.52 | 26.74 | 26.72 | 25.87 | 4.3 | 2.0 |
| 4V6X | EM | 84 | 0.24 | 36.13 | 25.6 | 25.6 | 25.4 | 3.0 | 1.2 |
| 6QZP | EM | 76 | 0.22 | 36.15 | 25.25 | 25.25 | 25.09 | 2.7 | 1.1 |
| 4UG0 | EM | 76 | 0.22 | 36.09 | 25.16 | 25.16 | 25.03 | 3.1 | 1.3 |

Gains differ somewhat among curated families (Table 12), but chain count and family are confounded here. HEAT and silk-related entries, the highest at about 5.6%, have 2.5 and 6 median chains, while single-chain beta solenoids gained 0.9%. S2's median is zero in every family. In this data, the 1-2 Å natural families did not produce the net gain that would have overturned the literature report's pessimism about rigid unit coding.

*Table 12. Curated repeat families, all chain counts.*

| Family | Samples | Median chains | Control, bits/atom | S2 gain, % | S3 gain, % |
| ----------------- | -------: | ------: | ---------: | -----: | -----: |
| ankyrin | 7 | 2.0 | 29.21 | 0.00 | 1.90 |
| antifreeze analog | 4 | 2.0 | 32.49 | 0.00 | 2.92 |
| armadillo | 7 | 1.0 | 28.06 | 0.00 | 1.53 |
| beta solenoid | 10 | 1.0 | 29.91 | 0.00 | 0.91 |
| coiled coil | 14 | 3.0 | 29.53 | 0.00 | 2.48 |
| collagen | 11 | 3.0 | 34.32 | 0.00 | 1.43 |
| heat | 8 | 2.5 | 27.33 | 0.00 | 5.62 |
| ig fn3 tandem | 14 | 1.0 | 31.20 | 0.00 | 1.57 |
| kelch propeller | 9 | 1.0 | 31.25 | 0.00 | 2.63 |
| lrr | 10 | 2.0 | 29.60 | 0.00 | 2.57 |
| other closed | 8 | 1.5 | 31.36 | 0.00 | 1.22 |
| silk related | 4 | 6.0 | 27.49 | 0.00 | 5.63 |
| tpr | 9 | 2.0 | 29.89 | 0.00 | 2.41 |

## 5.4 Where the bytes go

Coordinates dominate only in large files (Table 13). On a typical curated entry, the byte-exact text outside the atom loop costs more than the coordinates, at 38.4 against 29.6 bits per atom, and it is largely boilerplate. A shared pre-trained dictionary for mmCIF text would likely save more on small files than any repeat model. We have not built or tested one. This also explains why our whole-file figures exceed ProteStAr's published value of about 29 bits per atom (Deorowicz and Gudyś 2024), since we preserve all text per file. Our coordinate-stream rate on predicted models (S3, 28.7 bits per atom) is in the same range, but the datasets differ and we did not run that tool, so this is not evidence either way.

*Table 13. Median S3 bits per atom by information layer, and the share of residues using a template.*

| Stratum | Text | Column dictionaries | Row metadata | B-factors | Templates | Coordinates | Templated residues, % |
| --------------------------- | -----: | ------------: | --------: | ---------: | ---------: | -----------: | ---------: |
| Large assemblies | 15.53 | 0.27 | 0.54 | 1.87 | 0.06 | 25.00 | 75 |
| Giant entries | 2.98 | 0.01 | 0.05 | 0.87 | 0.02 | 17.94 | 99 |
| Curated repeats | 38.43 | 2.23 | 1.97 | 10.63 | 0.10 | 29.61 | 53 |
| RepeatsDB random, PDB | 34.92 | 1.21 | 1.33 | 10.85 | 0.08 | 26.96 | 65 |
| RepeatsDB random, AlphaFold | 18.84 | 1.77 | 1.86 | 1.32 | 0.14 | 28.26 | 70 |
| Random PDB oligomers | 25.61 | 1.26 | 1.25 | 10.15 | 0.06 | 26.97 | 59 |
| Random PDB monomers | 49.88 | 2.93 | 2.61 | 10.44 | 0.12 | 31.42 | 40 |
| Non-repeat controls | 68.68 | 2.96 | 3.49 | 10.90 | 0.08 | 33.00 | 39 |

## 5.5 Near-lossless coding

Every bounded run met its per-axis bound, with the worst case equal to the bound (Table 14, Figure 3). Going from lossless to 100 mÅ cut the median control rate by 68%. Rounding also removes the fine-grained agreement that templates exploit at lossless, yet S2 gains relative ground at 500 mÅ (2.12%) because small differences between copies vanish at that grid, while S3's advantage shrinks from 1.94% to 0.08%. On the physical side, a 50 mÅ bound inflates a 0.15 Å precision by about 5% in quadrature (derivation in the literature report; DPI values from Gurusaran et al. 2014), so bounds should be set from each entry's precision and floored at atomic resolution. No such argument exists for predicted models.

*Table 14. Median coordinate bits per atom against the bound, same 363 structures in every row (files over 150 MB were not run lossy).*

| Bound, mÅ | Control | S2 | S3 | S2 gain, % | S3 gain, % | Median RMSD, Å | Worst axis, Å |
| ------ | -------: | -----: | -----: | -----: | -----: | ------: | -----: |
| 0 | 29.13 | 29.10 | 28.34 | 0.00 | 1.94 | 0.000 | 0.000 |
| 50 | 11.01 | 10.89 | 10.69 | 0.00 | 1.35 | 0.051 | 0.050 |
| 100 | 9.45 | 9.17 | 9.20 | 0.00 | 0.99 | 0.100 | 0.100 |
| 500 | 6.76 | 6.31 | 6.64 | 2.12 | 0.08 | 0.500 | 0.500 |

![Median coordinate rate against the bound. The horizontal axis is symmetric-log, so the step from 0 to 50 mÅ is not to scale.](figures/fig4_rate_distortion.pdf){width=60%}

## 5.6 Sequence

*Table 15. Planned sequence ablations. Metric: residue-stream bits per residue, except the xz row, which is whole-file.*

| Comparison (A vs B) | Families | Median A | Median B | HL of A-B [95% CI] | Median % | r | Holm p |
| ---------------------- | --------: | ------: | ------: | -----------------------: | ------: | -----: | ------: |
| Full vs orders 0-3 | 14 | 3.15 | 3.91 | -0.444 [-1.066, -0.255] | -15.1 | -1.00 | <0.001 |
| Full vs no copy | 15 | 2.77 | 3.68 | -0.314 [-0.788, -0.168] | -10.9 | -1.00 | <0.001 |
| Full vs no subst. | 14 | 3.15 | 3.24 | -0.056 [-0.096, -0.026] | -1.8 | -1.00 | <0.001 |
| Full vs no reduced | 14 | 3.15 | 3.16 | -0.008 [-0.014, -0.004] | -0.3 | -0.96 | <0.001 |
| Full vs no tolerant | 14 | 3.15 | 3.15 | +0.001 [+0.001, +0.002] | +0.0 | +0.85 | 0.005 |
| Full vs xz, whole file | 15 | 2.85 | 3.34 | -0.530 [-0.609, -0.444] | -14.9 | -1.00 | <0.001 |

Copy experts are the component that matters (Table 15, Figure 4), but their gain depends strongly on identity (Table 16). TTN orthologs fall from 0.627 to 0.097 bits per residue and the giant repeat collection from 2.296 to 0.643, driven largely by homologues rather than internal repeats. Within single proteins, filaggrin-like proteins and nebulin gain 0.3-0.5 bits per residue. Diverged structured-domain proteins such as fibronectin, spectrin-like proteins and usherin gain almost nothing, at 4.09-4.22 bits per residue, near log2(20) = 4.32. That is the outcome the literature report's arithmetic predicted, as an exact 6-mer seed rarely survives 22% identity.

Substitution-aware prediction gives a clear but modest gain (median 1.8%), reduced-alphabet seeds a very small one (0.3%), and the tolerant context model nothing. Its removal made files very slightly smaller (HL 0.001 bits per residue). We expected some contribution from it, given its value in DNA and in AC, so this is a negative result for this model and corpus. It may be redundant with substitution-aware copy experts, which we did not test separately.

These figures cannot rank this model against AC2 or against Pinho and Pratas (2024), because those tools were not run. Published AC2 values on other corpora (3.408 bits per residue averaged on 16 proteomes; Silva et al. 2021) are similar in range to ours on proteomes (3.538-3.764), which is all that can be said. Pinho and Pratas report beating AC2 at a tenth of the time, so this model is unlikely to be the state of the art.

![Bits per residue saved by the full model relative to each ablated version.](figures/fig5_sequence_ablation.pdf){width=70%}

*Table 16. Sequence samples. Columns "Full" to "Orders 0-3" are residue-stream bits per residue; "whole" columns count the entire file per residue, so headers can push them above 4.32 on small files. n/r: not run (large collections ran only the full and no-copy models).*

| Sample | Family | Residues | Full | No copy | No subst. | Orders 0-3 | xz, whole | Full, whole |
| ------------------ | --------------- | -----------: | -----: | -----: | ------: | ------: | -----: | -----: |
| yeast_s288c | control test | 2,938,058 | 3.764 | 3.986 | 3.780 | 4.119 | 4.52 | 3.95 |
| human_reviewed | human | 11,414,110 | 3.538 | 4.031 | 3.576 | 4.115 | 4.35 | 3.70 |
| pfalciparum_3d7 | lowcomplexity | 4,021,655 | 3.671 | 3.818 | 3.685 | 3.900 | 4.34 | 3.76 |
| kw_repeat_giant | repeat giant | 272,446,548 | 0.643 | 2.296 | n/r | n/r | 0.96 | 0.65 |
| kw_repeat_reviewed | repeat reviewed | 28,099,822 | 2.177 | 3.675 | 2.227 | 4.079 | 2.83 | 2.33 |
| ttn_orthologs | titin orthologs | 18,624,346 | 0.097 | 0.627 | 0.102 | 2.705 | 0.18 | 0.10 |
| Q09666 | ahnak | 5,890 | 1.897 | 2.215 | 2.012 | 2.453 | 2.75 | 2.05 |
| P02751 | egf fibronectin | 2,477 | 4.218 | 4.244 | 4.241 | 4.266 | 5.10 | 4.48 |
| P35555 | egf fibronectin | 2,871 | 3.921 | 4.052 | 4.010 | 4.065 | 4.97 | 4.15 |
| P20930 | filaggrin like | 4,061 | 1.619 | 2.063 | 1.765 | 2.484 | 2.35 | 1.78 |
| Q5D862 | filaggrin like | 2,391 | 2.289 | 2.623 | 2.436 | 2.867 | 3.33 | 2.57 |
| Q86YZ3 | filaggrin like | 2,850 | 1.406 | 1.830 | 1.538 | 2.145 | 2.26 | 1.63 |
| Q7Z5P9 | mucin | 8,384 | 2.627 | 2.868 | 2.740 | 3.010 | 3.23 | 2.70 |
| Q8WXI7 | mucin | 14,507 | 2.975 | 3.423 | 3.154 | 3.554 | 3.55 | 3.02 |
| Q9HC84 | mucin | 5,762 | 2.707 | 3.032 | 2.789 | 3.347 | 3.23 | 2.82 |
| P20929 | nebulin | 8,525 | 2.514 | 3.041 | 2.729 | 3.284 | 3.05 | 2.59 |
| Q15149 | plakin | 4,684 | 3.746 | 3.860 | 3.807 | 3.921 | 4.33 | 3.88 |
| P05790 | silk | 5,263 | 0.710 | 0.848 | 0.719 | 1.014 | 1.28 | 0.84 |
| P19837 | silk | 748 | 1.765 | 1.840 | 1.807 | 2.021 | 3.85 | 2.78 |
| P11532 | spectrin like | 3,685 | 4.196 | 4.203 | 4.199 | 4.225 | 4.84 | 4.37 |
| Q8NF91 | spectrin like | 8,797 | 4.088 | 4.093 | 4.091 | 4.109 | 4.51 | 4.16 |
| O75445 | usherin | 5,202 | 4.217 | 4.243 | 4.235 | 4.260 | 4.79 | 4.34 |

## 5.7 Speed and memory

Table 17 reports CPU time from a single Apple M2 machine (8 GB) running one process at a time. Structure coding ran at about 12-14 MB/s of mmCIF in both directions: S3 compressed the 241.8 MB 3J3Q in 21.7 s and decompressed it in 19.0 s. Compression beats xz -9e on speed (340 s on 3J3Q), but decompression is the weak point. xz decoded the same file in 2.3 s and zstd in 0.3 s, about 8 and 70 times faster than S3, because context mixing does the same modelling work in both directions. Published ProteStAr throughput of about 2,400 MB/s from CIF or PDB (Deorowicz and Gudyś 2024, on other hardware and data) shows how far this is from an ingest-optimised design. Trying both S2 and S3 costs the sum of their compression times, and S2 alone took 60 s on 3J3Q. Peak memory reached 2.7 GB on 36ZA. The residue model is slower, near 1 MB/s (16 s to compress and 17 s to decompress 13.7 MB). P20929 sits below the timer's resolution.

*Table 17. Median CPU time and peak resident memory. Repeats: 5 for files under 100 MB, 3 for 3J3Q, 1 for 36ZA and the 281 MB collection, so the last are single measurements.*

| Sample | MB | Method | Compress, CPU s | Decompress, CPU s | Compress RSS, MB | Decompress RSS, MB |
| --------------- | ------: | ---------- | ---------: | -----------: | --------: | ----------: |
| P20929 | 0.0 | xz -9e | 0.00 | 0.00 | 20 | 2 |
| P20929 | 0.0 | zstd -19 | 0.00 | 0.00 | 3 | 2 |
| P20929 | 0.0 | Full model | 0.00 | 0.00 | 17 | 17 |
| 2RN2 | 0.2 | gzip -9 | 0.01 | 0.00 | 1 | 1 |
| 2RN2 | 0.2 | xz -9e | 0.04 | 0.00 | 47 | 2 |
| 2RN2 | 0.2 | zstd -19 | 0.05 | 0.00 | 8 | 3 |
| 2RN2 | 0.2 | Delta | 0.05 | 0.06 | 31 | 31 |
| 2RN2 | 0.2 | Control | 0.05 | 0.06 | 32 | 32 |
| 2RN2 | 0.2 | S1 | 0.05 | 0.06 | 31 | 31 |
| 2RN2 | 0.2 | S2 | 0.06 | 0.06 | 32 | 31 |
| 2RN2 | 0.2 | S3 | 0.05 | 0.06 | 32 | 31 |
| human_reviewed | 13.7 | xz -9e | 6.60 | 0.30 | 192 | 16 |
| human_reviewed | 13.7 | zstd -19 | 7.78 | 0.01 | 116 | 18 |
| human_reviewed | 13.7 | Full model | 15.94 | 16.90 | 350 | 343 |
| 4V88 | 54.4 | gzip -9 | 6.19 | 0.05 | 1 | 1 |
| 4V88 | 54.4 | xz -9e | 70.46 | 0.63 | 555 | 57 |
| 4V88 | 54.4 | zstd -19 | 26.00 | 0.06 | 183 | 59 |
| 4V88 | 54.4 | Delta | 8.33 | 10.32 | 228 | 213 |
| 4V88 | 54.4 | Control | 8.26 | 9.88 | 226 | 214 |
| 4V88 | 54.4 | S1 | 8.54 | 10.70 | 226 | 213 |
| 4V88 | 54.4 | S2 | 10.52 | 9.99 | 234 | 214 |
| 4V88 | 54.4 | S3 | 9.24 | 10.33 | 234 | 214 |
| 3J3Q | 241.8 | gzip -9 | 17.59 | 0.23 | 1 | 1 |
| 3J3Q | 241.8 | xz -9e | 340.13 | 2.25 | 700 | 69 |
| 3J3Q | 241.8 | zstd -19 | 138.25 | 0.27 | 497 | 140 |
| 3J3Q | 241.8 | Delta | 18.53 | 21.23 | 670 | 577 |
| 3J3Q | 241.8 | Control | 17.40 | 19.72 | 667 | 576 |
| 3J3Q | 241.8 | S1 | 17.89 | 20.41 | 673 | 578 |
| 3J3Q | 241.8 | S2 | 60.42 | 19.13 | 692 | 579 |
| 3J3Q | 241.8 | S3 | 21.72 | 18.97 | 686 | 576 |
| kw_repeat_giant | 280.9 | xz -9e | 134.32 | 2.31 | 706 | 69 |
| kw_repeat_giant | 280.9 | zstd -19 | 121.07 | 0.24 | 550 | 139 |
| kw_repeat_giant | 280.9 | Full model | 291.63 | 323.49 | 942 | 1,094 |
| 36ZA | 1197.9 | Control | 87.70 | 98.72 | 1,636 | 1,637 |
| 36ZA | 1197.9 | S2 | 100.78 | 88.81 | 2,695 | 1,899 |
| 36ZA | 1197.9 | S3 | 88.35 | 90.09 | 2,405 | 1,685 |

# 6. Hypotheses against outcomes

The literature report stated these refutation criteria before any test data were run.

| Hypothesis | Refutation criterion | Outcome |
| ------------ | ------------ | ------------ |
| Residue model gains exceed AC2-class tools on enriched sets | No gain over AC2 and Pinho and Pratas | **Not tested.** Those tools were not run (section 7) |
| Translation-only copying loses in rotating classes | Beats a local predictor in solenoids or toroids | **Supported.** S1 is about 8 bits per atom worse than the control overall, and 0.1% better than delta |
| SE(3) gives large all-in gains on multi-chain entries | Gain vanishes against an entropy-coded local predictor on X-ray NCS | **Refutation met for X-ray** (median 0.0%). Large gains exist on near-exact EM copies. Valasatava et al.'s scepticism holds for typical X-ray entries |
| SE(3) on internal units pays only below about 0.2-0.35 Å | Net gain on 1-2 Å natural families | **Supported.** Median gain was zero in all curated families, though the threshold itself was not measured |
| Template frames gain on natural quasi-repeats through low local-frame deviation | Template-on no better than template-off | **Formally not refuted, but the mechanism is not supported.** S3 gains, but comparably on non-repeat proteins; deviation was not measured directly |

# 7. Limitations

**External tools were not run.** ProteStAr, Foldcomp and AC were cloned for measurement, but an automated permission check in the working environment declined downloading and running third-party binaries and compiling AC. We did not work around it. All comparison with those tools is therefore through published numbers on different data, and it is only indicative. This is the largest gap in the study, because **the claim that the control is a strong baseline rests on internal evidence only.**

**Cross-platform determinism is untested, and this matters for archival use.** The decoder computes frames in IEEE-754 double precision without trigonometric calls. The literature review recommended fixed-point prediction, and we did not implement it. Results were verified on one compiler, architecture and machine only. A file compressed here may not decode on other hardware or with another compiler, and no CRC can repair that. **A cross-platform test or fixed-point port is required before this format stores anything that has no other copy.**

**No random access.** An adaptive model needs all earlier symbols to decode a later one. Reading one chain from 36ZA means decoding the file. For ingest pipelines that select chains, this is a design change, not a tuning issue.

**Family labels are imperfect.** Random strata treat each entry as its own family without homology clustering, the AlphaFold stratum uses repeat class as family (9 families, 69 samples), and controls, giants and assemblies are 1, 1 and 3 families. Those stratum medians are descriptive, not inferential. Batteries that pool strata mix these definitions.

**Controls are weak.** They were not screened with a repeat detector, as the literature report said they should be, and 3 of 11 are multi-chain. Random monomers may contain undetected repeats. Either would shrink the repeat-versus-other difference in Table 8, and the size of that effect is unknown. Repeat and non-repeat entries also differ in length, which was not adjusted for, and longer chains offer more template material.

**Coverage.** Predicted models come only from E. coli and yeast, because the human archive was too slow to download. So there are no very long predicted models, and the planned titin fragment stratum was dropped. Local-frame template deviation, which the literature report called the most valuable single measurement, was measured only indirectly through rate. Fuzzing was not done; the decoder passed AddressSanitizer and UndefinedBehaviorSanitizer on the test suite, plus byte-corruption and truncation tests. The timing repeats fall short of the rigour of Kalibera and Jones (2013) and did not randomise setup (Mytkowicz et al. 2009).

**Evidence behind the rationale.** The per-family unit RMSD and identity values come from a homemade aligner and have not been reviewed; the scripts are kept with the research notes. A forward-citation screen of Valasatava et al. (2017) and ProteStAr in OpenAlex on 9 December 2026 (13 and 2 citing works, titles only) found no repeat-aware coordinate coder, but this is one index and titles only, so we make no priority claim. The substitution-aware copy expert may not be new either: only the abstract of Pinho and Pratas (2024) was available. Several sources were read at abstract level or through a summarising tool, and the literature report's final section lists them with corrections.

# 8. Recommendations

The right next step depends on what the corpus mainly contains:

| If most data are | Use | Expect | Next engineering step |
| ------------ | ------------ | ------------ | ------------ |
| Large assemblies or cryo-EM homomers | Better of S2 and S3 per file | 2-11x smaller than xz on the giant entries, depending on how exact the copies are | Add an automatic mode; add per-chain random access |
| Crystallographic oligomers | S3 | About 5.9% coordinate gain over the control | Cross-platform determinism |
| Predicted monomers | Control or S3 | 1-2% from templates; most gain is repeat-free | Shared text dictionary, since text is about a third of these files |
| Natural single-chain repeat structures | Control or S3 | About 1-2%, not attributable to repeats | Do not invest further in internal-unit coding without new evidence |
| Sequence collections | Full residue model, without the tolerant component | Gains from homology and low complexity | Benchmark directly against AC2 and Pinho and Pratas |

The lowest-cost experiments that would most change these conclusions are: running ProteStAr and Foldcomp on this corpus, repeating verification across compilers and architectures, and measuring template deviation by family directly.

# 9. Reproducing this work

`README.md` gives the commands. Corpus manifests, provenance, per-sample results and analysis outputs are in `data/` and `results/`, and every table above is generated from them by `scripts/make_tables.py`.

# References

Evidence levels: **F** full text read; **T** read through a summarising tool, so re-check quoted values; **A** abstract or bibliographic record only.

- Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ (1990). Basic local alignment search tool. *J Mol Biol* 215:403-410. doi:10.1016/S0022-2836(05)80360-2. [A]
- Cao MD, Dix TI, Allison L, Mears C (2007). A simple statistical algorithm for biological sequence compression. *Proc DCC*, 43-52. doi:10.1109/DCC.2007.7. [F]
- Clementel D et al. (2025). RepeatsDB in 2025: expanding annotations of structured tandem repeats proteins on AlphaFoldDB. *Nucleic Acids Res* 53:D575-D581. PMC11701623. [T]
- Demšar J (2006). Statistical comparisons of classifiers over multiple data sets. *JMLR* 7:1-30. [F]
- Deorowicz S, Gudyś A (2024). Efficient protein structure archiving using ProteStAr. *Bioinformatics* 40:btae428. doi:10.1093/bioinformatics/btae428. [F]
- Di S, Cappello F (2016). Fast error-bounded lossy HPC data compression with SZ. *Proc IPDPS*. doi:10.1109/IPDPS.2016.11. [A]
- Di Domenico T et al. (2014). RepeatsDB: a database of tandem repeat protein structures. *Nucleic Acids Res* 42:D352-D357. [T]
- Gurusaran M, Shankar M, Nagarajan R, Helliwell JR, Sekar K (2014). Do we see what we should see? Describing non-covalent interactions in protein structures including precision. *IUCrJ* 1:74-81. doi:10.1107/S2052252513031485. [T]
- Holm S (1979). A simple sequentially rejective multiple test procedure. *Scand J Stat* 6:65-70. JSTOR 4615733. [A]
- Horn BKP (1987). Closed-form solution of absolute orientation using unit quaternions. *JOSA A* 4:629-642. doi:10.1364/JOSAA.4.000629. [A]
- Hosseini M, Pratas D, Pinho AJ (2019). AC: a compression tool for amino acid sequences. *Interdiscip Sci*. doi:10.1007/s12539-019-00322-1. [A]
- Jorda J, Xue B, Uversky VN, Kajava AV (2010). Protein tandem repeats: the more perfect, the less structured. *FEBS J* 277:2673-2682. PMC2928880. [T]
- Kalibera T, Jones R (2013). Rigorous benchmarking in reasonable time. *Proc ISMM*. doi:10.1145/2491894.2464160. [F]
- Kerby DS (2014). The simple difference formula: an approach to teaching nonparametric correlation. *Compr Psychol* 3:11.IT.3.1. doi:10.2466/11.IT.3.1. [A]
- Kim H, Mirdita M, Steinegger M (2023). Foldcomp: a library and format for compressing and indexing large protein structure sets. *Bioinformatics* 39:btad153. doi:10.1093/bioinformatics/btad153. [F]
- Knoll B, de Freitas N (2012). A machine learning perspective on predictive coding with PAQ8. *Proc DCC*. doi:10.1109/DCC.2012.44. [A]
- Kobe B, Kajava AV (2000). When protein folding is simplified to protein coiling: the continuum of solenoid protein structures. *Trends Biochem Sci* 25:509-515. doi:10.1016/S0968-0004(00)01667-4. [A]
- Kryukov K, Ueda MT, Nakagawa S, Imanishi T (2020). Sequence Compression Benchmark (SCB) database: a comprehensive evaluation of reference-free compressors for FASTA-formatted sequences. *GigaScience* 9:giaa072. doi:10.1093/gigascience/giaa072. [T]
- Kufareva I, Abagyan R (2012). Methods of protein structure comparison. *Methods Mol Biol* 857:231-257. PMC4321859. [T]
- Mahoney M (2013). *Data Compression Explained*. mattmahoney.net/dc/dce.html. [F]
- Murphy LR, Wallqvist A, Levy RM (2000). Simplified amino acid alphabets for protein fold recognition and implications for folding. *Protein Eng* 13:149-152. [A]
- Mytkowicz T, Diwan A, Hauswirth M, Sweeney PF (2009). Producing wrong data without doing anything obviously wrong! *Proc ASPLOS*. doi:10.1145/1508244.1508275. [A]
- Pinho AJ, Pratas D (2024). Copy models for protein sequence compression. *Proc DCC*, 342-351. doi:10.1109/DCC58796.2024.00042. [A]
- Pratas D, Hosseini M, Pinho AJ (2017). Substitutional tolerant Markov models for relative compression of DNA sequences. *Proc PACBB*. doi:10.1007/978-3-319-60816-7_32. [A]
- Rivals E, Delgrange O, Delahaye JP, Dauchet M, Delorme MO, Hénaut A, Ollivier E (1997). Detection of significant patterns by compression algorithms: the case of approximate tandem repeats in DNA sequences. *Bioinformatics* 13:131-136. doi:10.1093/bioinformatics/13.2.131. [A]
- Silva M, Pratas D, Pinho AJ (2021). AC2: an efficient protein sequence compression tool using artificial neural networks and cache-hash models. *Entropy* 23:530. doi:10.3390/e23050530. [T]
- Tunyasuvunakool K et al. (2021). Highly accurate protein structure prediction for the human proteome. *Nature* 596:590-596. PMC8387240. [T]
- Valasatava Y, Bradley AR, Rose AS, Duarte JM, Prlić A, Rose PW (2017). Towards an efficient compression of 3D coordinates of macromolecular structures. *PLoS ONE* 12:e0174846. doi:10.1371/journal.pone.0174846. [F]
- Weinberger MJ, Seroussi G, Sapiro G (2000). The LOCO-I lossless image compression algorithm. *IEEE Trans Image Process* 9:1309-1324. doi:10.1109/83.855427. [A]
- Witten IH, Neal RM, Cleary JG (1987). Arithmetic coding for data compression. *Commun ACM* 30:520-540. doi:10.1145/214762.214771. [A]
- Zhao G et al. (2013). Mature HIV-1 capsid structure by cryo-electron microscopy and all-atom molecular dynamics. *Nature* 497:643-646. PMC3729984. [T]

# Compression of protein 3D structure files and predictive coding techniques applicable to them

Literature searched through December 2026 (search date 2026-12-09).

**Verification key used throughout.** [FT] = I read the full text (publisher page, PMC XML or PDF). [SRC] = I read the code or spec directly. [ABS] = I saw only an abstract or search excerpt. [BIB] = only the bibliographic record was checked (Crossref). "Derived" = my arithmetic, not a figure in the source. Bibliographic details of every DOI link below were checked against Crossref unless marked otherwise.

**Corrections to the brief's citations (found during verification).**

- "PDC" is Zhang & Pyle, *Database* 2023. It is the "Pyle lab" work; no separate or earlier Pyle compressor was found.
- "Valasatava 2014": no such paper found. Only Valasatava et al. 2017 (*PLoS ONE*) exists in my results.
- "Gurusaran et al 2014" is in *IUCrJ* 1:74-81, and it describes a knowledge base with DPI-based precision, not a paper titled "Coordinate error". Crossref's date is 2013 (online); the issue is 2014.
- MDZ was published at ICDE 2022, not SC.
- "PIC" names two unrelated things: Staniscia & Yu's image-centric lossy compressor, and Biopython's text `.pic` internal-coordinate format. Size tables in compression papers mean the former.
- "ProCompress", "PDB-Zip", "PDB-compress", "CoordCompress": no publication or tool found under these names (the search returned only PDC, PIC, ProteStAr and Valasatava). Do not cite them.
- Liu, Agrafiotis & Theobald's title is "...for macromolecular superpositions" per Crossref; some secondary sources print "weighted".

## Foldcomp: NeRF internal coordinates, size, error, anchors, lossless limits

### Takeaway

Foldcomp is lossy only: about 13 bytes/residue at 0.08 Å backbone and 0.14 Å all-atom average RMSD, on single continuous chains. It uses open-loop angle quantisation with float32 anchors every 25 residues and bidirectional averaging to limit drift, and third parties report maximum errors above 1 Å.

### Cited Findings

- Kim H, Mirdita M, Steinegger M. *Bioinformatics* 39(4):btad153, 2023. Internal coordinates are stored for all residues, and N, C and CA coordinates of every Nth residue (default 25) are stored as anchors "to prevent the accumulation of decoding errors". [FT] — [Foldcomp paper](https://doi.org/10.1093/bioinformatics/btad153)
- Decoding extends N-to-C and C-to-N with NeRF, then averages. "Averaging reduces the reconstruction error by approximately a factor of two". [FT] — [Foldcomp paper](https://doi.org/10.1093/bioinformatics/btad153)
- Reconstruction error is 0.08 Å backbone and 0.14 Å all-atom on the *S. cerevisiae* AlphaFold DB proteome. Reported size is 7.7 kb (the excerpt does not say whether this is per structure), about 3× smaller than the next best method, against PIC, PULCHRA, MMTF-python, Ciftools-java and gzip. Absolute competitor sizes are only in Fig. 1C and the supplement, which I did not read. [FT] — [Foldcomp paper](https://doi.org/10.1093/bioinformatics/btad153)
- Stated limitations: "only supports single-chained protein structures without missing residues", and it is "not meant to replace the PDB/mmCIF format" because metadata is discarded. [FT] — [Foldcomp paper](https://doi.org/10.1093/bioinformatics/btad153)
- About 13 bytes/residue overall: 8 bytes backbone plus 4-5 bytes side chain, about 6 kb for 350 residues. [SRC] — [Foldcomp README](https://github.com/steineggerlab/foldcomp)
- Byte layout from `foldcomp.h`: `BackboneChain` is 64 bits = residue 5, omega 11, psi 12, phi 12, three bond angles 8 each. There is no bond-length field. Side-chain torsions are 4 bits each, temperature factors 8 bits. Default anchor threshold is 25. The header holds `float prevAtoms[9]` = 36 bytes for three atoms. Discretiser min and scale are stored per file as floats. [SRC] — [foldcomp.h](https://raw.githubusercontent.com/steineggerlab/foldcomp/master/src/foldcomp.h)
- Temperature factors are stored once per residue (source comment dated 2022-08-31), and anchor indices come from `nResidue / threshold` inner anchors plus start and end. [SRC] — [foldcomp.cpp](https://raw.githubusercontent.com/steineggerlab/foldcomp/master/src/foldcomp.cpp)
- Backbone bond lengths are fixed constants in the decoder (for example N-CA 1.4581, CA-C 1.5281, C-N 1.3311 Å). `place_atom` computes in float32 with `cosf` and `sinf`. [SRC] — [nerf.h](https://raw.githubusercontent.com/steineggerlab/foldcomp/master/src/nerf.h), [nerf.cpp](https://raw.githubusercontent.com/steineggerlab/foldcomp/master/src/nerf.cpp)
- ProteStAr's authors describe Foldcomp as having an average error of ~80 and ~140 mÅ "though the maximum error may still exceed 1 Å", and say the user "cannot specify the error bounds". This is a competitor's statement. [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)
- Independent test: Foldcomp failed on most of the experimental PDB benchmark of Staniscia & Yu because of discontinuous chains or segfaults. Where it ran, it gave 26 KB (2jan) and 491 KB (4v60). [FT] — [PIC paper](https://doi.org/10.1186/s12859-023-05570-z)
- `--skip-discontinuous` exists, and `-b/--break` sets the anchor interval. No lossless mode is described. Databases omit "structures with discontinuous residues". [SRC] — [Foldcomp README](https://github.com/steineggerlab/foldcomp)
- Community warning, not peer-reviewed: Foldcomp reorders atoms within a residue, so index-matched comparison gives a phantom 0.816 Å side-chain RMSD. [ABS] — [HF dataset card](https://huggingface.co/datasets/fredzzp/esm-teddymer-pseudodimers)

### Inferences

- Anchor overhead is 36 B / 25 residues = 1.44 B/residue (derived). At an assumed ~7.8 heavy atoms per residue, 13 B/residue is about 13 bits/atom (derived; the atoms-per-residue value is my assumption).
- Foldcomp is open-loop with periodic refresh. Angles are computed from the original coordinates, quantised, and integrated by the decoder, with no feedback of reconstructed state in what I read. That is why error is unbounded per atom and why a 25-residue refresh is needed. A closed-loop design would remove the need for error-limiting anchors.
- φ/ψ step is at most 360°/4096 = 0.088°, so at most ±0.044° quantisation error. Over a 30 Å lever arm that is about 0.023 Å per torsion before accumulation (derived). The fixed bond lengths and 8-bit bond angles add a second, non-vanishing error source.
- Because the decoder uses libm `cosf`/`sinf` in float32, decoded output is not guaranteed bit-identical across platforms. See the floating-point section.

### Gaps

- Competitor sizes in Foldcomp Fig. 1C were not read as numbers. Foldcomp's maximum error is only reported by a competitor, and I did not find a neutral per-atom error distribution.
- Whether the promised multi-chain and discontinuity support has shipped: the README still states single chain. No published extension found.

## MMTF, BinaryCIF, PDBx/mmCIF, PIC, PDC, ProteStAr, Valasatava, neural methods: measured sizes

### Takeaway

State of the art for lossless is prediction plus entropy coding (ProteStAr), at about 29 bits/atom whole-file. Delta-plus-gzip formats sit about 2× above it. Error-bounded lossy reaches <8 bits/atom for coordinates at a 0.5 Å bound. Learned tokenisers are not competitive archival compressors on error or rate.

### Cited Findings

**Common benchmark, same input (ProteStAr Table 2, MB) [FT]** — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)

| Dataset (structures) | Raw | gzip | PDC lossless | PDC lossy | Foldcomp | ProteStAr lossless | minimal | "10/10" | 80/140 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| E. coli (4,363) | 878 | 203 | 77 | 22 | 22 | 43 | 37 | 24 | 15 |
| Human (23,391) | 9,579 | 2,176 | 792 | 184 | 234 | 448 | 415 | 266 | 161 |
| Yeast (6,039) | 1,913 | 436 | 161 | 40 | 47 | 90 | 82 | 52 | 32 |
| SwissProt (542,378) | 124,628 | 28,677 | 10,766 | 2,916 | 3,081 | 6,009 | 5,299 | 3,375 | 2,089 |

- ProteStAr (Deorowicz S, Gudyś A. *Bioinformatics* 40(7):btae428, 2024): "lossless by default". Lossless is 4× better than gzip and 2× better than BinaryCIF (mmCIF) and PDC (PDB). The series x/y means maximum error x mÅ backbone, y mÅ side chain. 80/140 was chosen to compete with Foldcomp and 200/300 with PDC. [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)
- Rate-distortion on 2,500 E. coli files (10.5 M atoms): 38.1 MB lossless, 15.9 MB at 100 mÅ, 13.4 MB at 500 mÅ with ~10 MB for coordinates, "<8 bits for storing 3D coordinates of a single atom". [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)
- Predictor: each atom is predicted from three nearby already-coded atoms using trained k-means centroids of inter-atomic distances (a tetrahedron per centroid), with residuals and centroid ID entropy-coded. It uses no angles. Coordinates are rounded first for lossy mode. It was trained on ~186k human AlphaFold mmCIF files. Roughly 500 MB/s compression and 2,400 MB/s decompression for CIF/PDB. [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)
- PDC (Zhang C, Pyle AM. *Database* 2023:baad018): stages are integer encoding, delta, packing. Coordinates ×1000 with 4-byte first atom and 2-byte deltas; temperature factors ×100 in 2 bytes; atoms reordered by proximity to backbone. Lossless is 69-78% smaller than gzipped PDB/mmCIF. Lossy is a further 79% smaller. [FT] — [PDC](https://doi.org/10.1093/database/baad018)
- PDC average sizes on 4,363 E. coli AlphaFold models: BinaryCIF 31.55 kb, MMTF 31.83, MMTF lossy 10.47, PIC 36.21, PDC 13.69, PDC lossy 2.89. Lossy mean absolute error is Cα 0.094 Å and non-Cα 0.167 Å (E. coli); human AF 0.095/0.250 Å; human D-I-TASSER 0.167/0.318 Å. Assumes no missing atoms, alternate locations or heteroatoms. Lossy decode uses PeptideBuilder and Kabsch fragment fitting. [FT] — [PDC](https://doi.org/10.1093/database/baad018)
- MMTF (Bradley AR et al. *PLoS Comput Biol* 13(6):e1005575, 2017): the archive is ~8 GB for ~127k entries, under ¼ of mmCIF and about ⅓ of PDB. Full: 0.001 Å coordinates, 0.01 B/occupancy. Reduced: 0.1 Å, Cα/P only. 3J3Q (~2.4 M atoms): gzipped PDBx/mmCIF 50.1 MB, MMTF-full 14.1 MB, reduced 1.0 MB. [FT] — [MMTF](https://doi.org/10.1371/journal.pcbi.1005575)
- MMTF retired: RCSB stopped serving it on 2 July 2024 and directs users to BinaryCIF. — [RCSB notice](https://www2.rcsb.org/news/663129f765d8a8cacaf76f9f)
- BinaryCIF (Sehnal D et al. *PLoS Comput Biol* 16(10):e1008247, 2020): 154,015 entries. Pruned gzipped BCIF 10.5 GB vs MMTF 10.4 GB; full-content 18.0 GB. >2× smaller than gzipped CIF overall. 3j3q ~10× vs CIF and ~4× vs gzipped CIF. Largest 1000 structures ~6× and ~2.5×. Columnar encodings: fixed point, delta, run length, integer packing, string array, and lossy interval quantisation (256 or 65,536 bins). Coordinates ×1000. The encoder picks the combination per column by size. [FT] — [BinaryCIF](https://doi.org/10.1371/journal.pcbi.1008247)
- Valasatava Y et al. *PLoS ONE* 12(3):e0174846, 2017, Table 1 (gzipped coordinates of all atoms in 121,407 PDB entries, MB, full representation): Floating point 8540.1; Integer 6778.1 lossless / 3653.6 lossy; Delta 5087.7/2796.3; Predictive 5255.1/3082.9; Wavelet 5150.5/3003.5; UV16 5934.2/2588.9; UV32 5633.1/4282.9. Delta is best lossless. UV16 slightly beats delta lossy. Recursive indexing beats VLQ by 58% for delta. Brotli gains 3.5% over gzip. [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- Valasatava conclusion: "too little is gained to justify the additional burden on implementation and maintenance" for more complex algorithms. [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- PIC (Staniscia L, Yu YW. *BMC Bioinformatics* 24:437, 2023): lossy, spherical-coordinate mapping to 8-bit PNG. Beats gzip above ~20k atoms by up to 37.4%. 4wq1: 968.8 KB vs gzip 1438.0 KB on the same lossy integers. RMSD ~0.03-0.12 Å, up to ~0.23 Å per atom. Prototype, stores no metadata. [FT] — [PIC paper](https://doi.org/10.1186/s12859-023-05570-z)
- Biopython `.pic` (Protein Internal Coordinate): text format with chain start N, Ca, C XYZ plus hedra and dihedra, used to verify rebuildability, not to compress. `pic_accuracy` defaults to "17.13f" in dev docs. I found no size benchmark for this format. [SRC] — [Biopython docs](https://biopython.org/docs/dev/api/Bio.PDB.internal_coords.html)
- PDBx/mmCIF: Westbrook JD et al. *J Mol Biol* 434(11):167599, 2022 is the ecosystem paper. [BIB] — [Westbrook 2022](https://doi.org/10.1016/j.jmb.2022.167599)
- Learned tokenisers are not archival compressors. Bio2Token reaches 0.5-0.6 Å with a 4096-token vocabulary [ABS] — [OpenReview PDF](https://openreview.net/pdf/e42676bba18adf5798ad3a7fdd46bc756ad46b49.pdf). ADT benchmarks report 0.644/0.693 Å all-atom on CASP14/15 [ABS] — [ADT arXiv](https://arxiv.org/pdf/2610.23265). CHEAP gives <1.34 Å vs the ESMFold prediction at 32× channel compression [ABS] — [CHEAP](https://pmc.ncbi.nlm.nih.gov/articles/PMC12191763/).

### Inferences

- ProteStAr whole-archive rates on 10.5 M atoms (derived, MB taken as 10⁶ bytes, includes non-coordinate content): lossless ≈ 29 bits/atom, 100 mÅ ≈ 12 bits/atom, 500 mÅ ≈ 10 bits/atom, of which about 7.6 bits/atom is coordinates.
- MMTF-full on 3J3Q ≈ 47 bits/atom all-in (derived from 14.1 MB and 2.4 M atoms).
- Ratios (derived from the table above, E. coli): Foldcomp 40×, PDC lossy 40×, ProteStAr 80/140 59×, ProteStAr lossless 20×, PDC lossless 11×, gzip 4.3×.
- Bio2Token at uncompressed length costs at most 12 bits/atom (log₂4096) at ~0.5-0.6 Å, against <8 bits/atom at a hard 0.5 Å maximum for ProteStAr coordinates (derived). This comparison uses different datasets and RMSD vs maximum error, so it is indicative only.
- Almost all recent benchmarks use AlphaFold models or similar predictions: idealised, single chain, complete. Results do not transfer automatically to experimental multi-chain entries.

### Gaps

- Conflict: PDC's own average sizes × 4,363 give about 60 MB lossless and 12.6 MB lossy (derived), whereas ProteStAr's Table 2 lists PDC at 77 and 22 MB for the same-sized set. Unresolved; version or input differences are possible.
- Conflict within ProteStAr: Table 2's header reads "10/10" but the text discusses a 10/100 bound with a factor-of-43 reduction, whereas the table's ratio is ~37×. Check the published table before citing.
- Conflict within Valasatava: the text claims lossy gives a "10-fold reduction", but Table 1 shows 5087.7 → 2796.3 MB (45% reduction) in full representation. Also, Table 4's column headers do not match Tables 2-3 (lossless M values ~1014 MB sit under an "LS" header). Cite text percentages and flag this.
- Bits per atom are not reported by MMTF, BinaryCIF, PDC, or Valasatava in what I read. Atom totals for the archive-level datasets were not found, so I could not derive them.
- No neural, entropy-model-based lossless compressor of structure coordinates was found. Absence from my searches is not proof of absence.

## Non-crystallographic symmetry, repeated chains, and repeat-unit prediction

### Takeaway

Formats handle symmetry only through operators applied to explicitly reduced deposits; none codes residuals against a transformed copy. Valasatava 2017 is the one published test of chain-to-chain prediction with superposition, and it was rejected on complexity grounds. **I found no published method that uses internal tandem-repeat units or per-unit rigid-body prediction to compress coordinates. This appears to be a gap.**

### Cited Findings

- `struct_ncs_oper` holds a matrix and vector, and `code` is `given` (relates coordinates present in the block) or `generate` (creates new coordinates). [SRC] — [wwPDB dictionary](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_struct_ncs_oper.code.html). The category is non-mandatory, and the older dictionary page lists it as used in about 3.3% of entries (date of statistic not given) [ABS] — [mmcif_std](https://mmcif.wwpdb.org/dictionaries/mmcif_std.dic/Categories/struct_ncs_oper.html)
- `pdbx_struct_oper_list` holds "Cartesian rotation and translation operations" needed to generate or transform deposited coordinates, as `matrix[i][j]` and `vector[i]`, with the assembly recipe in `_pdbx_struct_assembly_gen`. [SRC] — [wwPDB dictionary](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_struct_oper_list.html), [OpenEye docs](https://docs.eyesopen.com/toolkits/cpp/sprucetk/theory/advanced_prep_example.html)
- Lawson CL et al. *Acta Cryst D* 64:874-882, 2008: scheme for virus and regular-symmetry assemblies, generated from deposited coordinates plus point, helical or crystallographic matrix operations. [ABS] — [Lawson 2008](https://doi.org/10.1107/S0907444908017393). PDB-101 notes such entries carry the repeating unit's coordinates plus the operators. [ABS] — [PDB-101](https://pdb101.rcsb.org/learn/guide-to-understanding-pdb-data/biological-assemblies)
- MMTF: `groupList` deduplicates atom names, elements, charges and bonds per residue type, and `groupTypeList` indexes it. `entityList` shares sequence. `bioAssemblyList` and `ncsOperatorList` store 4×4 matrices. `xCoordList` etc. are flat per-atom arrays with no coordinate sharing across chains or models. [SRC] — [MMTF spec](https://raw.githubusercontent.com/rcsb/mmtf/master/spec.md)
- BinaryCIF's paper does not describe any use of identical chains or symmetry for coordinates. Each column is encoded separately. [FT] — [BinaryCIF](https://doi.org/10.1371/journal.pcbi.1008247)
- ModelCIF (Vallat B et al. *J Mol Biol* 435(14):168021, 2023) adds categories for inputs, confidence, modelling steps and associated files. Its full text contains no occurrence of "symmetr", "oligomer" or "struct_assembly" (text search of the PMC XML). [FT] — [ModelCIF](https://doi.org/10.1016/j.jmb.2023.168021)
- ProteStAr's text mentions no multi-chain, homo-oligomer or repeat modelling. Prediction uses the previous residue's backbone and current residue atoms; only chain-start atoms are treated specially. [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428)
- **Closest precedent, Valasatava 2017**: "intermolecular compression" on identical molecules covers NMR ensembles (8,358 entries, 15.5% of archive size), identical subunits related by NCS (45,477 entries, 37.5%; 15,179 homogeneous, which the paper prints as 15.5% although 15,179/121,407 is 12.5% by my arithmetic), and repeated subunits such as 3J3Q. Each pair is superposed by least squares before encoding, with traversal strategies reference-first, waterfall, or MST. Transformation cost is 24 B translation + 32 B quaternion, excluded from reported sizes. [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- Valasatava results vs intramolecular delta: multi-model 7.2% lossless, 39.7% lossy; repeated subunits 20.6% lossless, 34.2% lossy; "only about 7%" for the whole PDB lossless. Traversal strategy made almost no difference (Table 3 M-lossless: 1013.8, 1011.4, 1014.3 MB). Recommendation was intramolecular only. [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- PDC and later papers cite delta encoding from MMTF rather than build on the inter-chain result; none tests inter-chain coding in what I read. [FT] — [PDC](https://doi.org/10.1093/database/baad018)
- Outside compression, the idea exists as modelling. Rosetta symmetry represents a subunit plus rigid-body parameters with identical coordinates in local frames [ABS] — [André et al. PNAS 2007](https://www.pnas.org/doi/10.1073/pnas.0702626104). In designed helical repeats the rigid-body transform between adjacent units is identical by construction [ABS] — [Brunette et al. copy](https://escholarship.org/content/qt1pb2b52f/qt1pb2b52f_noSplash_e21077e4c55e50aa0d374574a860a3d8.pdf).
- Detectors usable as a front end: DeepSymmetry found 9,573 symmetric chains in a PDB-wide scan and reports axes and order [ABS] — [DeepSymmetry](https://dx.doi.org/10.1093/bioinformatics/btz454). PRIGSA2 is a graph-spectral repeat detector [ABS] — [PRIGSA2](https://www.biorxiv.org/content/10.1101/803304.full.pdf).

### Inferences

- Two different redundancies are conflated in current formats: *exact* symmetry is removed at deposition by operators, while *approximate* repeats (NCS chains not constrained, internal repeats) remain fully explicit in coordinates. No format has a "predict from transformed reference, then code residual" primitive.
- Valasatava's ~7% argument is archive-weighted, so it does not refute repeat-aware coding for a repeat-rich subset. It measured gzip-backed residuals on the PDB of 2016, on whole identical chains with equal atom counts, and only 15,179 entries qualified as homogeneous. Repeat units within a chain, predicted structures, and arithmetic-coded residuals were all out of scope.
- A reviewer will raise that result, so a repeat-aware paper should address it directly by reporting both a repeat-enriched and an archive-wide figure.

### Gaps

- **Gap, explicit:** multiple targeted searches returned no method using internal repeat units, or per-unit rigid-body prediction, for coordinate compression. This covers Foldcomp, PDC, ProteStAr, PIC, BinaryCIF and MMTF by direct reading, and web search otherwise. No published measurement exists of the bits saved per repeat unit, and I did not check papers citing Valasatava 2017 exhaustively. Recommend a forward citation check of that paper and ProteStAr on Google Scholar before claiming priority.
- Fraction of AlphaFold DB or PDB residues in tandem repeats was not researched here.
- ModelCIF inherits PDBx categories, so operator categories may be technically usable in it (my inference); the dictionary was not checked for this.

## Internal coordinates, NeRF, drift, and closed-loop DPCM

### Takeaway

NeRF is the established chain-extension method, but internal-coordinate compressors integrate quantised angles open-loop and rely on anchors. Closed-loop prediction bounds error by construction, is standard elsewhere, and has apparently not been applied to protein internal coordinates. There are almost no published quantitative drift studies.

### Cited Findings

- Parsons J, Holmes JB, Rojas JM, Tsai J, Strauss CE. *J Comput Chem* 26(10):1063-1068, 2005. NeRF was developed for Rosetta's chain extension: "47% fewer floating point operations" than two-step rotations, vector algebra or quaternion products, and "the best intrinsic numerical stability". [ABS, PubMed] — [Parsons 2005](https://doi.org/10.1002/jcc.20237)
- AlQuraishi, pNeRF: mathematically equivalent parallelisable form. *J Comput Chem* 40(7):885-892, 2019. [ABS] — [pNeRF](https://doi.org/10.1002/jcc.25772)
- Fixed geometry costs fidelity: Li J et al. *J Chem Theory Comput* 19(14):4689-4700, 2023 show that reconstruction depends on correlations among internal coordinates, and predicted bond lengths and angles reconstruct better than fixed values or a static library. [ABS, PubMed] — [Int2Cart](https://pubmed.ncbi.nlm.nih.gov/36749957/)
- PDC's lossy mode says its error stems from near-ideal geometry assumptions: higher on D-I-TASSER models (Cα 0.167 Å) with less refined geometry than AlphaFold (0.095 Å). [FT] — [PDC](https://doi.org/10.1093/database/baad018)
- AlphaFold2 does not propagate along the chain: IPA treats residues as independent frames (a "residue gas"), updating each frame directly. [ABS] — [Jumper et al. Nature 2021](https://doi.org/10.1038/s41586-021-03819-2). `QuatAffine.pre_compose` adds a quaternion update and rebuilds through a constructor with `normalize=True`. [SRC] — [quat_affine.py](https://raw.githubusercontent.com/google-deepmind/alphafold/main/alphafold/model/quat_affine.py)
- Closed-loop principle in lossy scientific compression: "the prediction method cannot use the original raw data values directly", so compressor and decompressor predict from reconstructed values, keeping error bounded. [FT, part] — [Di et al. survey, ACM CSUR 57(11), 2025](https://doi.org/10.1145/3733104) ([arXiv copy](https://arxiv.org/html/2404.02840v2))
- Open-loop accumulates: closed-loop reconstruction error is fully set by the quantisation of the residual, while open-loop accumulates and destabilises the decoder. [ABS] — [ECG compression paper](https://arxiv.org/html/1704.01612v1); [KFUPM lecture notes](https://faculty.kfupm.edu.sa/ee/wajih/files/EE%20370/EE%20370,%20Lecture%2025.pdf). These are weak sources. No canonical textbook (for example Jayant & Noll) surfaced, so it should be located and read before citing.
- Alternative that avoids the problem: quantise first, then predict losslessly in the integer domain. ProteStAr rounds before encoding and reports staying inside requested bounds. [FT] — [ProteStAr](https://doi.org/10.1093/bioinformatics/btae428). Marais et al. likewise quantise to a grid first, giving "an absolute maximum error bound". [FT] — [Marais 2012](https://doi.org/10.1002/jcc.23050)

### Inferences

- Two drift-free designs are available: (a) Cartesian target quantised to integers, predictor runs on reconstructed integers (ProteStAr, Marais); (b) a true closed loop where each atom's internal-coordinate residual is computed against the decoder's actual reconstructed frame. Design (b) is what a NeRF-based predictor would need. Anchors then become random-access points, not error limiters.
- In a closed loop the error bound is the quantiser's, independent of chain length. For repeat prediction the same holds: a poor rigid-body fit raises rate, not distortion.

### Gaps

- No published study of accumulated error against chain length or anchor interval for quantised NeRF was found, beyond Foldcomp's factor-of-two statement and Fig. 1.
- No source addresses numerical drift from floating-point round-off (distinct from quantisation) in Rosetta's kinematics, AlphaFold or NeRF chains. Rosetta3 was confirmed bibliographically only ([Leaver-Fay 2011](https://doi.org/10.1016/B978-0-12-381270-4.00019-6)) [BIB]. I did not verify the "chain-of-frames numerical drift" premise from any paper.
- **Gap, explicit:** no published closed-loop DPCM on protein internal coordinates was found.

## Rigid-body superposition and quantised rotations

### Takeaway

Optimal superposition is solved and used only at the encoder. Quantised and integer rotation for structure compression is unexplored: integer-reversible rotation theory exists in signal processing and graphics but has no structure-coding application I could find.

### Cited Findings

- Kabsch W. *Acta Cryst A* 32:922-923, 1976: simple procedure for the best rotation minimising weighted squared deviations. [ABS] — [Kabsch 1976](https://doi.org/10.1107/S0567739476001873). Follow-up: *Acta Cryst A* 34:827-828, 1978. [BIB] — [Kabsch 1978](https://doi.org/10.1107/S0567739478001680)
- Horn BKP. *JOSA A* 4(4):629, 1987 (end page not confirmed): closed-form unit-quaternion absolute orientation; rotation from the top eigenvector of a 4×4 symmetric matrix. [ABS; Crossref confirms start page 629] — [Horn 1987](https://doi.org/10.1364/JOSAA.4.000629)
- Theobald DL. *Acta Cryst A* 61(4):478-480, 2005: QCP finds the largest root of the key-matrix characteristic polynomial by Newton-Raphson, matching Kabsch and Kearsley within error; quaternion methods avoid Kabsch's improper-rotation check. [ABS] — [Theobald 2005](https://doi.org/10.1107/S0108767305015266). Rotation recovery: Liu P, Agrafiotis DK, Theobald DL. *J Comput Chem* 31(7):1561-1563. [BIB] — [Liu 2010](https://doi.org/10.1002/jcc.21439)
- Only published compressor-side rotation cost: Valasatava stores a 32-byte quaternion and 24-byte translation per superposition, unquantised, excluded from sizes. [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- PDC lossy decode uses least-squares fitting of three-residue fragments onto a Cα trace. [FT] — [PDC](https://doi.org/10.1093/database/baad018)
- Reversible integer maps: Hao P, Shi Q. *IEEE Trans Signal Process* 49(10):2314-2324, 2001: any matrix with |det|=1 factors into a permutation and at most n+1 single-row elementary reversible matrices, then lifting steps. [ABS] — [Hao & Shi 2001](https://doi.org/10.1109/78.950787). Lifting: Daubechies I, Sweldens W. *J Fourier Anal Appl* 4(3):247-269, 1998. [BIB] — [Daubechies & Sweldens](https://doi.org/10.1007/BF02476026). Toffoli T, Quick J. *Graph Models Image Process* 59(2):89-95, 1997. [BIB, title only] — [Toffoli & Quick](https://doi.org/10.1006/gmip.1997.0420)

### Inferences

- Rotation resolution needed: a rotation error ε moves an atom by ε·r. For r = 20 Å and a 1 mÅ displacement, ε = 5×10⁻⁵ rad, about 16-17 bits per Euler angle or about 50 bits in total (derived), plus translations. That is far below Valasatava's 56 bytes. In a closed loop the optimal precision is a rate trade-off: the transform can be coarser if residuals absorb it.
- Encoder and decoder need not share Kabsch or QCP. Only the quantised transform is transmitted, so encoder floating-point variance does not affect decoding, provided the decoder applies the transform deterministically, such as in integer arithmetic.
- Reversible lifting rotation is needed only if the transform itself is applied to a lossless integer signal. Predict-from-rounded-transform plus integer residuals achieves losslessness without it, which is the simpler option.

### Gaps

- **Gap, explicit:** no publication found on quantised or integer rotation in protein structure compression. No search result covered quaternion-quantisation rate-distortion for rigid-body residual coding. I did not read the full text of Hao & Shi, Daubechies & Sweldens, or Toffoli & Quick, and the three-shear property is taken from the title only.

## Error-bounded lossy and near-lossless predictive coding, and MD trajectories

### Takeaway

The hard-bound recipe (bins of width 2δ+1 on residuals, predicting from reconstruction) is decades old. MD codecs at ~0.01 Å tolerance spend about 7-8 bits/coordinate with weak temporal coherence, or ~2 with very dense temporal sampling. HRTC's sub-bit results depend on extreme temporal coherence, which a static structure lacks.

### Cited Findings

- Weinberger MJ, Seroussi G, Sapiro G. *IEEE Trans Image Process* 9(8):1309-1324, 2000. Near-lossless mode guarantees each sample within δ. δ = 0 is lossless. Quantisation bins have size 2δ+1. Table 1 reports δ = 1 and 3. Exact formula lines were garbled in my extract. [ABS] — [LOCO-I](https://doi.org/10.1109/83.855427) ([PDF copy](https://www.sfu.ca/~jiel/courses/861/ref/LOCOI.pdf))
- Di S, Cappello F. IPDPS 2016, pp. 730-739: prediction-based error-bounded lossy compressor. [BIB] — [SZ](https://doi.org/10.1109/IPDPS.2016.11). Later SZ-family pipeline: prediction, quantisation, variable-length coding, lossless stage. [ABS] — [survey](https://arxiv.org/html/2404.02840v2)
- Lindstrom P. *IEEE TVCG* 20(12):2674-2683, 2014: ZFP, block-based near-orthogonal transform with embedded bit-plane coding, on blocks such as 4×4×4 in 3D, with fixed-rate, fixed-precision and fixed-accuracy modes. [ABS] — [ZFP](https://doi.org/10.1109/TVCG.2014.2346458), [survey](https://arxiv.org/html/2404.02840v2)
- XTC: coordinates in nm multiplied by a scale factor "typically 1000", rounded to integers, exploiting "atoms close in sequence are usually close in space". Fewer than 9 atoms are not reduced. [SRC] — [GROMACS manual](https://manual.gromacs.org/current/reference-manual/file-formats.html). libxtc attributes the frame-reading algorithm to Spångberg et al. 2011. [FT] — [libxtc](https://doi.org/10.1186/s13104-021-05536-5)
- Spångberg D, Larsson DSD, van der Spoel D. *J Mol Model* 17(10):2669-2685, 2011: excerpt reads about 9-10 bits per coordinate at ~10⁻² Å, but the excerpt is garbled. Treat as unverified. [ABS] — [Trajectory NG](https://doi.org/10.1007/s00894-010-0948-5)
- TNG (Lundborg M et al. *J Comput Chem* 35(3):260-269, 2014): both TNG and XTC at 0.001 nm. For one benchmark system XTC is 1.17× larger than TNG, and TRR/DCD/NetCDF 3.86× larger. [ABS] — [TNG](https://doi.org/10.1002/jcc.23495). Conflict: libxtc finds TNG in its fastest reading mode about 1.3× *larger* than XTC, with inter-frame gains (20-30%) only below 10 fs output steps. [FT] — [libxtc](https://doi.org/10.1186/s13104-021-05536-5)
- Marais P, Kenwood J, Smith KC, Kuttel MM, Gain J. *J Comput Chem* 33(27):2131-2141, 2012. Table 2, ubiquitin in water at 2 fs: fraction of original size at 12-bit (0.0091 Å max error): Omeltchenko 0.411, BZip2 0.352, Delta 0.092, Linear 0.065; 16-bit (0.00057 Å): 0.538, 0.488, 0.215, 0.173. At 200 fs and 12-bit: 0.411, 0.371, 0.235, 0.255. [FT] — [Marais 2012](https://doi.org/10.1002/jcc.23050)
- Marais et al. describe 12-bit error as "well below the error inherent in many experimental methods". [FT] — [Marais 2012](https://doi.org/10.1002/jcc.23050)
- HRTC (Huwald J, Richter S, Ibrahim B, Dittrich P. *J Comput Chem* 37(20):1897-1906, 2016): piecewise-linear trajectory fits, with error budget split between quantisation and approximation (more than 50% to quantisation degrades rate sharply). Compression ratio vs TNG at 1:1 sampling: 2507 vs 38 at ε=0.01; 411 vs 16 at ε=0.0001. Per-sample cost falls below 1 bit for ε ≳ 6×10⁻⁷ on one 512-particle test. [FT, arXiv] — [HRTC](https://doi.org/10.1002/jcc.24405) ([arXiv](https://arxiv.org/pdf/1601.02687)). A later paper says it could not replicate sub-1-bit rates [ABS] — [ResearchGate excerpt](https://www.researchgate.net/publication/304405620_Compressing_molecular_dynamics_trajectories_Breaking_the_one-bit-per-sample_barrier). MDZ's benchmark also shows HRTC with larger error than TNG on one dataset at ratio 10, per a table excerpt. [ABS] — [MDZ PDF](https://scholarsmine.mst.edu/cgi/viewcontent.cgi?article=2253&context=comsci_facwork)
- MDZ (Zhao K, Di S, Perez D, Liang X, Chen Z, Cappello F. ICDE 2022, pp. 27-40): SZ2-based with spatial clustering and two-level temporal prediction. Up to 233% better ratio than second best on eight datasets, best for crystalline systems or continuous temporal domains. [ABS] — [MDZ](https://doi.org/10.1109/ICDE53745.2022.00007)
- MDCompress (Kokot M, Roy A, Wheeler TJ, Deorowicz S. *Bioinformatics* 42(4):btag176, 2026): geometric, non-neural. Three reference-atom motion prediction, range-coded residuals, default 1 pm precision. About 20-24 bits/atom vs 96 for TRR. 15-37% smaller than XTC and TNG. [FT, part] — [MDCompress](https://doi.org/10.1093/bioinformatics/btag176)

### Inferences

- Bits per coordinate (derived, assuming a 32-bit float baseline for Marais): 12-bit Linear ≈ 2.1, Delta ≈ 2.9, BZip2 ≈ 11.3, Omeltchenko ≈ 13.2 (its ratio is unchanged at 200 fs, so it evidently gains nothing from temporal coherence). 16-bit Linear ≈ 5.5. At 200 fs temporal benefit shrinks: Delta ≈ 7.5, Linear ≈ 8.2. MDCompress ≈ 7-8 at 1 pm. So ~0.01 Å tolerance costs about 7-8 bits/coordinate without strong temporal coherence.
- Static structures have no temporal axis. The closest analogy for inter-frame coding is inter-repeat coding, with the repeat unit playing the role of the previous frame, and the expected gain is limited by inter-repeat structural deviation.
- At high rate a uniform quantiser with bin width 2δ+1 saves log₂(2δ+1) bits per sample: δ=100 mÅ gives about 7.65 bits/coordinate (derived). ProteStAr's measured saving 38.1→15.9 MB is about 5.6 bits/coordinate (derived), less than theory, consistent with its statement that rounding degrades prediction. A uniform error on -δ…δ has variance δ(δ+1)/3 (elementary result).
- ZFP's block transform assumes grid-like neighbours, so it does not map naturally to atom lists (my inference, no source tested it on PDB files).

### Gaps

- No TNG or XTC bits per coordinate from a primary source that I could read. Lundborg per-system values were not read. MDZ absolute ratios were not read (the PDF returned 403 or HTML to my tools).
- HRTC's ε units were not confirmed from the excerpts read. Comparison to other codecs with different units should be avoided until checked.
- SZ and MDZ were not found applied to static PDB coordinates.

## How precise deposited coordinates really are: physical basis for a quantisation bound

### Takeaway

Three-decimal PDB precision (1 mÅ) is 1-3 orders finer than measurement. The most probable DPI across the PDB is 0.15 Å, about 0.075 Å at 1.5 Å resolution, and about 0.56 Å Cα between independent models at 3.3 Å cryo-EM. A resolution-scaled bound of tens of mÅ is defensible for experimental X-ray entries, but DPI measures precision, not accuracy, and low-B atoms at atomic resolution reach 0.01 Å.

### Cited Findings

- Cruickshank DWJ. *Acta Cryst D* 55:583-601, 1999 (erratum D55:1108): 0.94 Å concanavalin A full-matrix inversion gives σ(r) "as small as 0.01 Å" for low-B atoms, rising strongly with B. It introduces the DPI and compares Luzzati plots and Fourier formulas. Formula: DPI ≈ (N_atom / (N_hkl − N_para))^(1/2) · R · d_min · C^(−1/3), with an R_free form using N_free. [ABS, IUCr, formula via secondary sources] — [Cruickshank 1999](https://doi.org/10.1107/S0907444998012645), [erratum](https://scripts.iucr.org/cgi-bin/paper?S0907444999004308)
- Luzzati V. *Acta Cryst* 5(6):802-810, 1952. [BIB] — [Luzzati 1952](https://doi.org/10.1107/S0365110X52002161)
- Blow DM. *Acta Cryst D* 58:792-797, 2002: precision varies as (resolution)^(5/2) with R and completeness held, and as completeness^(−5/6). [ABS] — [Blow 2002](https://doi.org/10.1107/S0907444902003931)
- Gurusaran M et al. *IUCrJ* 1:74-81, 2014: across ~72,000 filtered PDB crystal structures (Aug 2013), "the most probable value is 0.15 Å", 2,272 ≥ 1 Å, 618 > 2 Å excluded. DPI is "a precision not a mathematical accuracy treatment". [FT] — [Gurusaran 2014](https://doi.org/10.1107/S2052252513031485)
- Avram S, Neanu C. *J Serb Chem Soc* 87(3):321-330, 2022: DPI for up to 143,070 X-ray entries, 90% below 0.5 Å, 3338 (2.8%) above 1 Å, method differences under 0.05 Å at resolutions below 2 Å, R_free form preferred. The text also prints median values "1.7 Å" and "1.6 Å", which contradict 90% < 0.5 Å, so likely a misprint for 0.17/0.16 Å (my reading). Do not quote without checking its Fig. 1A. [FT] — [Avram & Neanu](https://doi.org/10.2298/JSC200518076A)
- Worked example: 1.5 Å apo KSI (3VSY), average DPI 0.075 Å. [ABS] — [Kumar et al. Online_DPI 2015](https://doi.org/10.1107/S1600576715006287)
- Empirical test: Daopin S et al. *Acta Cryst D* 50:85-92, 1994, TGF-β2 independent structures. Estimates 0.21 Å (Luzzati), 0.18 Å (σA), 0.24 Å (Cruickshank), against actual r.m.s. differences of 0.10 Å for 104 Cα pairs and 0.15 Å for main chain. Resolution of this pair was not in my excerpt. [ABS] — [Daopin 1994](https://doi.org/10.1107/S090744499300808X)
- Helliwell JR. *Curr Res Struct Biol* 6:100111, 2023: per-atom error = DPI × (B_atom/B_avg)^(1/2) from Gurusaran. Position error = √3 σ(x). Multi-package reprocessing of 11 lysozyme structures at 1.7-2.3 Å suggests B factors are precise only to integers, and quoting two decimals is criticised. Small-molecule e.s.d.s are typically underestimated by about 1.4-1.45× (Taylor & Kennard 1986). [FT] — [Helliwell 2023](https://doi.org/10.1016/j.crstbi.2023.100111)
- Valasatava's justification: "experimental accuracy... is usually much lower than 3 decimal places", B 5-60 Å², "positional uncertainty of greater than 0.2" (their unit is misprinted Å²), difference at 0.1 Å is "at the visual perception limit". [FT] — [Valasatava 2017](https://doi.org/10.1371/journal.pone.0174846)
- Cryo-EM, near 3 Å: HK97 capsid at 3.3 Å, models built independently from half-maps differ by 0.56 Å Cα RMSD, tracking density strength. [ABS] — [Hryc et al. PNAS 2017](https://doi.org/10.1073/pnas.1621152114)
- Cryo-EM, atomic: apoferritin, independently optimised models differ by 0.07 Å backbone, 0.27 Å all atoms, 0.41 Å side chains. [ABS] — [Zhang et al. Cell Res 2020](https://doi.org/10.1038/s41422-020-00432-2)
- Cryo-EM, local variation: per-Cα RMSD across refined models is a lower bound on coordinate precision. Mean above 3 Å means significant backbone heterogeneity regardless of nominal resolution. [ABS] — [Herzik et al. Structure 2019](https://doi.org/10.1016/j.str.2018.10.003)
- Chojnowski G et al. *Acta Cryst D* 77:142-150, 2021: cryo-EM coordinate-error estimates correlate with local resolution over 2.0-5.0 Å, comparable to crystallographic models at better than 3.0 Å. Values only in Fig. 7a. [FT] — [Chojnowski 2021](https://doi.org/10.1107/S2059798320016332)

| Regime | Reported | Source type |
| --- | --- | --- |
| 0.94 Å, low-B atoms | σ(r) ≈ 0.01 Å | full-matrix |
| 1.5 Å X-ray (3VSY) | DPI 0.075 Å | DPI |
| PDB X-ray mode | DPI 0.15 Å | DPI |
| PDB X-ray 90th percentile | DPI < 0.5 Å | DPI |
| TGF-β2, independent pair | 0.10 Å Cα, 0.15 Å main chain | direct comparison |
| Atomic-resolution cryo-EM | 0.07 Å backbone, 0.41 Å side chain | independent models |
| 3.3 Å cryo-EM | 0.56 Å Cα | half-map models |

### Inferences

- Bound design: with a per-axis hard bound δ and a uniform error, 3D rms is about δ (derived: each axis δ/√3). Mode DPI 0.15 Å (a 3D figure, since DPI estimates σ(r)) means δ = 50 mÅ adds error at about ⅓ of precision, and in quadrature inflates total by about 5% (derived). δ should scale with an entry's own DPI, with a floor for atomic-resolution entries where 0.01 Å is real.
- Scaling per-atom through (B_atom/B_avg)^(1/2) allows a bound looser on disordered atoms, matching ProteStAr's separate backbone/side-chain bounds in spirit.
- B-factor displacement u = √(B/8π²) gives 0.25-0.87 Å per axis for B = 5-60 Å² (derived). That is motion or disorder amplitude, not estimation error, so Valasatava's B-based reasoning overstates the case. Use DPI.
- Temperature factors can be stored as integers on Helliwell's evidence, saving bits on a per-atom table.
- The argument fails for predicted structures: AlphaFold coordinates carry no measurement error, so quantisation there must be justified differently, such as by pLDDT or inter-model variance.
- Lossy compression of an archive of record still needs lossless availability: many reuses (for example re-refinement starting models, geometry validation) are sensitive to rounding. Quantisation can create bond-length noise at the mÅ level, so report it.

### Gaps

- Cruickshank's Table 1 (DPI by resolution) was not readable; IUCr full text returned 403 and Helliwell reproduces it only as an image. **No citable DPI-vs-resolution table was obtained.** Fetch the paper manually before citing a specific 2.0 Å or 3.0 Å figure. The 2.0 Å number requested could not be sourced.
- Luzzati 1952 was verified bibliographically only, and it is in French. Typical Luzzati numbers are from Daopin 1994 only.
- No cryo-EM analogue of DPI with general numbers per resolution was found. The figures here are case studies, and the Chojnowski curve was only in a figure.

## Bit-level floating-point reproducibility

### Takeaway

IEEE 754 requires correctly rounded `sqrt` but only recommends it for `sin` and `cos`, and libraries differ measurably. FMA contraction defaults differ between GCC and Clang and across targets. A decoder that must reproduce bits across platforms should avoid libm trigonometry in the decode path, disable contraction, or work entirely in integers.

### Cited Findings

- "The IEEE 754 standard, even in its latest 2019 revision, does not require correctly rounded mathematical functions, it only recommends them... users might get different results with different libraries, or different versions of the same library." [FT] — [Gladman, Innocente, Mather, Ozaki, Zimmermann, Aug 2026 report](https://members.loria.fr/PZimmermann/papers/accuracy.pdf)
- Same report, binary32 largest known error (ulp, GNU libc 2.44 / Intel IML / AMD columns): sin 0.561 / 0.546 / 0.530, cos 0.561 / 0.548 / 0.729, sqrt 0.500 in all listed libraries. Binary64: sin 0.516 / 0.518 / 10.1, cos 0.516 / 0.518 / 10.1, sqrt 0.500 in all. LLVM libc shows 0.500 for both. "The square root function seems to be correctly rounded for all libraries, as required by IEEE 754." [FT, PDF text extraction] — [Gladman et al.](https://members.loria.fr/PZimmermann/papers/accuracy.pdf)
- Same report: GNU libc extended precision gives different results on Intel vs AMD hardware for the same binary (expm1l example). The Intel library gives different accuracy on AMD vs Intel hardware. Results vary by version; a CORE-MATH integration bug in glibc 2.44's sinh is recorded. [FT] — [Gladman et al.](https://members.loria.fr/PZimmermann/papers/accuracy.pdf)
- GCC: "The default is -ffp-contract=off for C in a standards compliant mode (-std=c11 or similar), -ffp-contract=fast otherwise." [SRC] — [GCC manual](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html)
- Clang: default `on` (fusing within a statement) for most languages, `fast` for CUDA, `fast-honor-pragmas` for HIP; `-ffast-math` selects `fast`. [SRC] — [Clang manual](https://clang.llvm.org/docs/UsersManual.html)
- Compilers may use fused multiply-accumulate by default on Arm but not on x86, and Arm's guide suggests `-ffp-contract=off` for consistency. [ABS] — [Arm learning path](https://learn.arm.com/learning-paths/cross-platform/floating-point-behavior/how-to-3/)
- Practitioner reports (non-peer-reviewed): macOS arm64 vs Linux x86-64 divergence from FMA, with consistency only "as far as libm allows" — [SUMO issue](https://github.com/eclipse-sumo/sumo/issues/18344); inlining changing FMA and results — [blog](https://siboehm.com/articles/23/Inlining-FMA-FP-consistency).

### Inferences

- `sqrt`, `+`, `−`, `×`, `÷` in a fixed format with contraction disabled are portable. `sin` and `cos` are not, so NeRF-based decoders (Foldcomp uses `cosf`/`sinf`, see first section) cannot promise bit-identical output across platforms in principle.
- For closed-loop or lossless decode, encoder and decoder must produce the same predictor value. Options: integer predictors (ProteStAr's distance-based tetrahedra could be checked for this; its paper is silent on reproducibility), table-driven fixed-point sin and cos, CORE-MATH-style correctly rounded functions, or a shipped software implementation. Correct rounding alone is sufficient only if the same format and rounding mode are used.
- A small amount of rounding difference in a predictor is fatal in a lossless or closed-loop codec, since residual decoding would diverge, while in an open-loop lossy one it is merely tiny noise. This is why repeat-aware closed-loop designs face a stricter requirement than Foldcomp.

### Gaps

- ProteStAr's paper does not discuss floating-point reproducibility, nor do the other structure compressors read here. **No structure compressor paper found that reports cross-platform bit-reproducibility testing.** ProteStAr's source was not inspected.
- Column alignment of the Gladman binary64 table beyond the first three and the LLVM columns is uncertain, because some rows have fewer values than headers. Check the PDF before quoting other columns.
- IEEE 754-2019 itself was not read (paywalled). The statement comes through Gladman et al.

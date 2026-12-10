# Lossless compression of protein sequences and approximate-repeat-aware biological sequence compression

Reading note on evidence levels, used throughout:

- **[read]**: I read the paper's extracted text directly (XM, JARVIS2, Mahoney 2005, Knoll & de Freitas, Kryukov bioRxiv).
- **[fetched]**: full-text page processed through a fetch summariser, so the values are very likely right but table cells should be re-checked against the source before they go in a paper (AC2, Jarvis, GeCo3, JARVIS3, SCB, AlcoR, RFCs).
- **[abstract]**: only abstract, snippet or secondary description seen.
- DOIs marked "CR" resolved in the Crossref API to the stated authors and title on 2026-12-09.
- "bps" means bits per symbol, which is the same as bits per residue for protein. The literature almost always says bps, so search on that term.

## 1. "Protein is incompressible" and what followed (CP, ProtComp, XM, CTW, Benedetto, Adjeroh & Nan)

### Takeaway

CP reached only about 4.05-4.15 bps against a log2(20) = 4.322 baseline, and the claim held up for low-order Markov context. Later gains come almost entirely from long-range approximate repeats and vary by proteome: since CP, human has improved about 10%, *H. influenzae* about 1.5%.

### Cited Findings

- **Citation:** Nevill-Manning CG, Witten IH. "Protein is incompressible." Proc. DCC 1999, pp. 257-266. DOI 10.1109/DCC.1999.755675 (CR). Full text not obtained; IEEE is paywalled and ResearchGate and Semantic Scholar returned 403. — [Crossref](https://doi.org/10.1109/DCC.1999.755675)
- **CP claim [abstract]:** The abstract's account is that little Markov dependency in protein cripples compression schemes and reduces them to order-zero models, with sharply diminishing returns as Markov order increases. — [Semantic Scholar record, via search snippet](https://www.semanticscholar.org/paper/Protein-is-incompressible-Nevill-Manning-Witten/b797f7f8b7ea56575deee889b9a0ce8bad4b780c)
- **CP mechanism [abstract]:** CP is PPM-based and generalises blending so that every context is used, weighted by its similarity to the current context; later work describes the weights as depending on amino-acid mutation probabilities. — [Semantic Scholar snippet](https://www.semanticscholar.org/paper/Protein-is-incompressible-Nevill-Manning-Witten/b797f7f8b7ea56575deee889b9a0ce8bad4b780c); [Hosseini et al. 2016 survey](https://www.mdpi.com/2078-2489/7/4/56)
- **CP numbers, second-hand:** Order-1 4.149/4.158/4.060/4.126 and order-3 4.143/4.146/4.051/4.112 bps, taken from a garbled table in Hategan & Tabus with unlabelled columns. The order-3 row matches the HI/SC/MJ/HS CP column in Cao et al. — [ResearchGate snippet](https://www.researchgate.net/publication/4095934_Protein_Is_Compressible); [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **Corpus-comparison table [read]:** On the Nevill-Manning & Witten corpus, Cao et al. Table 2 gives these values — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf):

| Proteome | CP | ProtComp | LZ-CTW | XM |
| --- | --- | --- | --- | --- |
| HI (*H. influenzae*) | 4.143 | 4.108 | 4.1177 | 4.1022 |
| SC (*S. cerevisiae*) | 4.146 | 3.938 | 3.9514 | 3.8850 |
| MJ (*M. jannaschii*) | 4.051 | 4.008 | 4.0279 | 4.0002 |
| HS (*H. sapiens*) | 4.112 | 3.824 | 4.0055 | 3.7860 |
| Average | 4.113 | 3.9695 | 4.0256 | 3.9434 |

- **Corrupted-corpus warning [read]:** Cao et al. state that "an incorrect protein corpus that was more compressible was made available at some point", which produced significantly lower ratios in the ProtComp and BW (Adjeroh & Nan) publications. They took ProtComp's corrected figures from the author's website and could not get corrected BW figures. — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **ProtComp [abstract]:** Hategan A, Tabus I. "Protein is compressible." NORSIG 2004, pp. 192-195. It exploits approximate repeats and amino-acid mutation probabilities to build a substitution probability matrix, in single-pass and double-pass variants, with the two-pass version sending the matrix as side information. It is adaptive across a whole proteome. — [ResearchGate snippet](https://www.researchgate.net/publication/4095934_Protein_Is_Compressible); [survey](https://www.mdpi.com/2078-2489/7/4/56)
- **ProtCompSecS [abstract]:** Combines ProtComp with a dictionary method using DSSP secondary-structure annotation (Hategan & Tabus 2007). — [survey](https://www.mdpi.com/2078-2489/7/4/56)
- **LZ-CTW / CTW+LZ [abstract]:** Matsumoto T, Sadakane K, Imai H. "Biological sequence compression algorithms." Genome Informatics 11:43-52, 2000. An LZ77-type coder handles long approximate repeats and CTW handles short repeats and non-repeat regions. The paper also describes a protein algorithm. — [J-STAGE](https://www.jstage.jst.go.jp/article/gi1990/11/0/11_0_43/_article); [PubMed](https://pubmed.ncbi.nlm.nih.gov/11700586/). CTW itself: Willems, Shtarkov, Tjalkens, IEEE Trans. IT 41(3):653-664, 1995, DOI 10.1109/18.382012 (CR). — [Crossref](https://doi.org/10.1109/18.382012)
- **Adjeroh & Nan [abstract]:** Adjeroh D, Nan F. "On compressibility of protein sequences." DCC 2006, pp. 422-434, DOI 10.1109/DCC.2006.56 (CR). It is BWT-based, and reports protein redundancy as repeated subsequences separated by thousands of symbols, about 350,000 in one *H. sapiens* case. Giancarlo et al. call it "a big step forward". Its reported ratios are affected by the corpus warning above. — [Giancarlo et al. 2009](https://academic.oup.com/bioinformatics/article/25/13/1575/195582); [Crossref](https://doi.org/10.1109/DCC.2006.56)
- **Benedetto et al. [abstract]:** Benedetto D, Caglioti E, Chica C. "Compressing proteomes: the relevance of medium range correlations." EURASIP J. Bioinform. Syst. Biol. 2007:60723, DOI 10.1155/2007/60723 (CR). It analyses correlations between residues 10 or 100 positions apart, reports that models using them "achieve good compression rates", and attributes the redundancy to evolutionary origin. The survey describes three statistical models. — [PMC abstract](https://pmc.ncbi.nlm.nih.gov/articles/PMC3171345/); [survey](https://www.mdpi.com/2078-2489/7/4/56)
- **Status of XM in 2009:** Giancarlo et al. describe XM as the first pure statistical method for biological sequences and report its 3.9434 protein average. Cao et al. cite earlier statistical compressors CDNA and ARM, so "first" is contestable. — [Giancarlo et al. 2009](https://academic.oup.com/bioinformatics/article/25/13/1575/195582); [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **Low-reliability claims to avoid:** Dictionary and "repeat reduction + ASCII replacement" papers report averages such as 2.89 and 3.25 bps. I saw these only in search snippets of low-tier sources, and the values are implausibly low for unmodified proteomes next to AC2's figures. — [ResearchGate: repeat reduction](https://www.researchgate.net/publication/314533666_A_New_Approach_of_Protein_Sequence_Compression_using_Repeat_Reduction_and_ASCII_Replacement); [ResearchGate: adaptive dictionary](https://www.researchgate.net/publication/325145869_Adaptive_Dictionary-based_Compression_of_Protein_Sequences)

### Inferences

- Moving CP from order 1 to order 3 gains only 0.006-0.014 bps. That reconciles the two camps: the "incompressible" claim concerns short Markov context, and the "compressible" results concern repeats. This depends on my reading of the unlabelled columns.
- Comparing CP's figures with AC2's (section 2), the 1999-to-2021 gain is about 9.6% on HS, 7.5% on SC, 2.2% on MJ and 1.5% on HI. This assumes AC2's HI/MJ/SC/HS are the same files as the Nevill-Manning & Witten corpus, which AC2 does not state outright.
- XM and AC match to three decimals on HS (3.786) and HI (4.102), which supports the same-file assumption but does not prove it.
- Any new paper should state explicitly which corpus it used and cite the Cao et al. warning.

### Gaps

- CP's original text was not obtained, so these remain unverified: which substitution matrix it used, its exact weights, and the order-0 entropy of about 4.19 bps that I recall (no search result confirmed that figure).
- ProtComp and Adjeroh & Nan full texts were not obtained. No correct-corpus bps was found for BW.
- Benedetto et al.'s bps values were not obtained; the Springer page redirects to a login and PMC served only the abstract.

## 2. Modern protein compressors: AC, AC2, copy models, and their DNA relatives

### Takeaway

On proteomes the best published full table is AC2's (Total 3.408 bps on DS2, 1.743 on DS1). Pinho & Pratas (DCC 2024) then report beating AC2 at one tenth of the time using copy models + FCMs + MLP, but I could verify that only from the abstract. Their numbers should be obtained from IEEE Xplore, as this is the paper a new compressor most needs to beat.

### Cited Findings

- **AC [abstract]:** Hosseini M, Pratas D, Pinho AJ. Interdiscip. Sci. Comput. Life Sci. 11(1):68-76, 2019, DOI 10.1007/s12539-019-00322-1 (CR). It uses a cooperation of multiple context models and substitution-tolerant context models, with weights favouring better performers under a per-model forgetting function. It compresses nine times faster than paq8l. Viruses were hardest to compress, then archaea and bacteria, with eukaryota easiest. — [Springer](https://link.springer.com/article/10.1007/s12539-019-00322-1); [PubMed record](https://safeaccess.unboundmedicine.com/medline/citation/30721401/AC:_A_Compression_Tool_for_Amino_Acid_Sequences_). Earlier conference version: Pratas, Hosseini, Pinho, "Compression of Amino Acid Sequences", PACBB 2018, pp. 105-113. — [AC repo](https://github.com/cobilab/ac)
- **AC parameters [fetched]:** `-tm <c>:<d>:<g>/<m>:<e>:<a>` means order c, alpha = 1/d, gamma g, then maximum allowed mutations m, the estimator field e, and tolerant-model gamma a. Example: `-tm 7:100:0.9/2:10:0.85`. Levels are 1-7 and GPLv3 applies. The `-e` flag writes a per-symbol information-content file, which is useful for repeat mapping. — [AC repo](https://github.com/cobilab/ac)
- **AC2 citation and benchmark, reference-free, in bps [fetched]:** Silva M, Pratas D, Pinho AJ. Entropy 23(5):530, 2021, DOI 10.3390/e23050530 (CR). — [AC2, PMC8146440](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/):

| Set | BBB | LZMA -9e | CMIX | NAF-22 | AC | AC2 |
| --- | --- | --- | --- | --- | --- | --- |
| UniProt | 2.872 | 1.939 | 1.887 | 2.013 | 2.071 | **1.857** |
| PDBaa | 2.541 | 1.851 | 1.847 | 1.824 | 1.790 | **1.718** |
| GRCh38 proteins | 1.906 | 1.196 | 1.168 | 1.203 | 1.216 | **1.154** |
| DS1 total | 2.689 | 1.817 | 1.774 | 1.869 | 1.910 | **1.743** |
| BT | 3.711 | 3.208 | 3.081 | 3.114 | 3.049 | **2.961** |
| HS | 4.076 | 4.022 | 3.859 | 3.905 | 3.786 | **3.717** |
| SC | 4.093 | 4.030 | 3.914 | 3.956 | 3.876 | **3.835** |
| HT | 4.006 | 3.971 | 3.867 | 3.929 | 3.825 | **3.764** |
| EC | 4.150 | 4.209 | 4.051 | 4.108 | 4.038 | **4.000** |
| LC | 4.129 | 4.188 | 4.051 | 4.119 | 4.055 | **4.019** |
| SA | 4.142 | 4.213 | 4.036 | 4.109 | 4.056 | **4.008** |
| HI | 4.155 | 4.239 | 4.087 | 4.155 | 4.102 | **4.082** |
| MJ | 4.059 | 4.141 | 3.974 | 4.069 | 3.997 | **3.962** |
| DA | 4.083 | 4.182 | 4.014 | 4.101 | 4.028 | **4.008** |
| AP | 4.084 | 4.106 | 3.951 | 4.073 | 3.985 | **3.936** |
| HA | 4.122 | 4.214 | 4.081 | 4.145 | 4.082 | **4.071** |
| FM | 3.968 | 3.508 | 3.538 | 3.537 | 3.426 | **3.372** |
| FV | 4.130 | 4.176 | 4.063 | 4.118 | 4.063 | **4.049** |
| XV | 4.188 | 4.258 | 4.140 | 4.176 | 4.137 | **4.134** |
| EP | 4.262 | 4.434 | **4.228** | 4.348 | 4.323 | 4.314 |
| DS2 total | 3.900 | 3.642 | 3.507 | 3.553 | 3.476 | **3.408** |

- **AC2 cost [fetched]:** DS1 total times: BBB 3m28s, LZMA 4m10s, NAF 4m36s, AC2 3h13m, AC 2h17m (different machine), CMIX 63h39m. DS2 total times: LZMA 15s, BBB 19s, NAF 29s, AC 2m48s, AC2 7m27s, CMIX 48m30s. UniProt RAM: LZMA 660 MB, BBB 740 MB, NAF 3 GB, AC2 16 GB, CMIX 19 GB, AC 111 GB. Hardware: i7-6700, 32 GB RAM. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- **AC2 reference mode [fetched]:** Mean bps against human proteins: chimpanzee AC 0.409 to AC2 0.381 (6.8%), gorilla 0.521 to 0.495 (6.0%), orangutan 0.570 to 0.536 (6.1%). — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- **Copy models [abstract]:** Pinho AJ, Pratas D. "Copy models for protein sequence compression." DCC 2024, pp. 342-351, DOI 10.1109/DCC58796.2024.00042 (CR). It combines copy models and finite-context models with a multilayer perceptron, and against AC2 reports better compression at one tenth of the time and with less memory. No per-dataset figures seen. — [Helsinki portal, via search snippet](https://researchportal.helsinki.fi/en/publications/copy-models-for-protein-sequence-compression/); [Crossref](https://doi.org/10.1109/DCC58796.2024.00042)
- **GMP [abstract]:** Nawaz MZ, Nawaz S, Fournier-Viger P, Niu X, Li M. "A Multipurpose Protein Compressor Based on MDL and Genetic Algorithm." IEEE BIBM 2025, DOI 10.1109/BIBM66473.2025.11356259 (CR). It uses MDL and a genetic algorithm to find amino-acid k-mer patterns, and claims performance "comparable to state-of-the-art methods". The source is an author blog post with no bps figures. It lists AC, AC2 and "CPM-FCM" as prior work. — [author blog](https://data-mining.philippe-fournier-viger.com/gmp-a-new-algorithm-for-compressing-protein-sequences/); [Crossref](https://doi.org/10.1109/BIBM66473.2025.11356259)
- **Other surveyed protein methods:** CaBLASTP and a domain-composition method (Hayashida, Ruan & Akutsu 2014) are summarised in the survey. — [survey](https://www.mdpi.com/2078-2489/7/4/56)

**DNA relatives**

- **GeCo [abstract]:** Pratas D, Pinho AJ, Ferreira PJSG. DCC 2016, pp. 231-240, DOI 10.1109/DCC.2016.60 (CR). It introduced a context model tolerating substitution errors. — [Crossref](https://doi.org/10.1109/DCC.2016.60)
- **STCM paper [abstract]:** Pratas D, Hosseini M, Pinho AJ. "Substitutional tolerant Markov models for relative compression of DNA sequences." PACBB 2017, pp. 265-272, DOI 10.1007/978-3-319-60816-7_32 (CR). The paper's term is STMM; "STCM" is the later name. It reports substantial improvement at slight time cost, especially for species that split less than 40 Mya. — [Springer](https://link.springer.com/chapter/10.1007/978-3-319-60816-7_32)
- **GeCo2 [abstract]:** Pratas D, Hosseini M, Pinho AJ. PACBB 2019, pp. 137-145, DOI 10.1007/978-3-030-23873-5_17 (CR). — [Springer](https://link.springer.com/chapter/10.1007/978-3-030-23873-5_17)
- **GeCo3 [fetched]:** Silva M, Pratas D, Pinho AJ. GigaScience 9(11):giaa119, 2020, DOI 10.1093/gigascience/giaa119 (CR). Reference-free gains over GeCo2 are 2.4-7.1% by dataset, reference-based 10.1-12.4%; 7.7% better total ratio than CMIX and about 100× faster than CMIX and DeepZip; about 2.1× slower than GeCo2. — [GeCo3](https://academic.oup.com/gigascience/article/9/11/giaa119/5974977)
- **Jarvis [fetched]:** Pratas D, Hosseini M, Silva JM, Pinho AJ. Entropy 21(11):1074, 2019, DOI 10.3390/e21111074 (CR). About 0.6% better than XM and 5.7× faster; about 5.2% better than PAQ8 and 140× faster; about 31% better than CoGI, which is about 28× faster. — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074)
- **JARVIS2 [read]:** Pratas D, Pinho AJ. DCC 2023, pp. 288-297, DOI 10.1109/DCC55655.2023.00037 (CR). On T2T human: bzip2 and lzma no lower than 1.658 bps; paq8l 1.571; MFCompress-led specialist group 1.560; nncp 1.514; GeCo3 1.485, tuned to 1.425; JARVIS2 1.410, then 1.395 best. Its second benchmark reaches 0.725 bps. — [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf)
- **JARVIS3 [fetched]:** Sousa MJP, Pinho AJ, Pratas D. Bioinformatics 40(12):btae725, 2024, DOI 10.1093/bioinformatics/btae725 (CR). About 84% less time and about 1.2% better compression than JARVIS2; lookup tables for repeat-model probabilities; the neural mixer adds about 1-3% over soft blending; up to 4 GB RAM except maximal mode. No protein support mentioned. — [JARVIS3](https://academic.oup.com/bioinformatics/article/40/12/btae725/7914925)

**Other tools named in the brief**

- **cmix [fetched]:** Byron Knoll's PAQ-family compressor, using thousands of models, LSTM mixing, SSE and arithmetic coding. Latest version found is v21 (Sept 2024); at least 32 GB RAM recommended. It is software with no peer-reviewed paper that I found. — [cmix page](https://www.byronknoll.com/cmix.html); [repo](https://github.com/byronknoll/cmix)
- **DeepZip [abstract]:** Goyal M, Tatwawadi K, Chandak S, Ochoa I. DCC 2019, DOI 10.1109/DCC.2019.00087 (CR; a one-page abstract at p. 575, full version [arXiv:1811.08162](https://arxiv.org/abs/1811.08162)). An RNN predictor drives an arithmetic coder, and the compressed file stores weights plus coded stream. — [IEEE](https://ieeexplore.ieee.org/document/8712659/)
- **NAF [fetched/abstract]:** Kryukov K, Ueda MT, Nakagawa S, Imanishi T. Bioinformatics 35(19):3826-3828, 2019, DOI 10.1093/bioinformatics/btz144 (CR). Based on zstd; stores DNA, RNA, protein or text. — [NAF repo](https://github.com/KirillKryukov/naf)
- **MFCompress [abstract]:** Pinho AJ, Pratas D. Bioinformatics 30(1):117-118, 2014, DOI 10.1093/bioinformatics/btt594 (CR). Multiple competing FCMs with arithmetic coding, DNA-oriented; almost 50% gain over gzip on multi-FASTA. — [PubMed](https://pubmed.ncbi.nlm.nih.gov/24132931/)
- **CoGI [abstract]:** Xie X, Zhou S, Guan J. IEEE/ACM TCBB 12(6):1275-1285, 2015, DOI 10.1109/TCBB.2015.2430331 (CR). Converts sequence to a binary image and applies rectangular partition coding. — [PubMed](https://pubmed.ncbi.nlm.nih.gov/26671800/)

### Inferences

- "CPM-FCM" in the GMP blog most likely denotes Pinho & Pratas 2024 (copy model + FCM). The paper may not use that label.
- AC does worse than LZMA and NAF on UniProt (2.071 vs 1.939 and 2.013) and on GRCh38 (1.216 vs 1.196 and 1.203), yet beats both on PDBaa and on all 16 DS2 proteomes. So large-collection redundancy may reward long-match mechanisms that context models with limited memory handle less well, which may explain why copy models then beat AC2. This is a hypothesis, not a finding of any paper.
- AC2's edge over AC on DS2 is about 2% overall (3.476 to 3.408), ranging from about 0.1% (XV) to 2.9% (BT), at about 2.7× the time. It is the most comparable fully tabulated baseline for a protein compressor with an MLP.

### Gaps

- Pinho & Pratas 2024 bps, datasets, copy-model parameters and code location were not obtained (IEEE paywall; portal 403). This is the most important missing item.
- AC's original tables were not read (Springer redirects to login). AC's numbers above come from AC2's Table 1.
- DS1 and DS2 file sizes, and whether headers were stripped, were not confirmed in what the fetch returned.
- GMP's bps and the status of its repo were not obtained: the github URL given on the blog returned 404.

## 3. Exact mechanics of tolerant context models, copy models and mixing

### Takeaway

Three designs matter: FCM + STCM with gamma-decayed Bayesian-style weights (AC, GeCo2), copy/repeat models driven by k-mer hash and hit/miss counts (XM, Jarvis), and online MLP mixing of all model outputs (GeCo3, AC2, JARVIS2/3). XM explicitly spreads a copy expert's miss probability uniformly, and no description of the later models that I read names a substitution matrix.

### Cited Findings

**Finite-context model**

- The next-symbol probability depends only on the k previous symbols, estimated with a Lidstone estimator, so the hyperparameters are k and alpha. — [arXiv 2603.19736](https://arxiv.org/abs/2603.19736)
- Alpha balances a uniform and a frequency distribution, and deeper models usually use lower alpha. — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074)
- AlcoR parameterises the same idea as a bet b ≥ 1, where b = 1 is Laplace. — [AlcoR](https://pmc.ncbi.nlm.nih.gov/articles/PMC10716826/)

**Substitution-tolerant context model**

- The conditioning context is built from the model's own most-probable-symbol predictions rather than the true symbols, so the context survives a substitution. — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074); [STMM snippet](https://www.researchgate.net/publication/315673442_Substitutional_Tolerant_Markov_Models_for_Relative_Compression_of_DNA_Sequences)
- A history array of size h, typically the context size, records hits and misses against the most-frequent symbol. If misses exceed threshold t, the STCM is disabled and the history reset. For the same depth, FCM and STCM can share memory. [read] — [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf)
- Example settings: `-tm 7:100:0.9/2:10:0.85` (AC, order 7, 2 mutations) — [AC repo](https://github.com/cobilab/ac); an order-13 STCM allowing 5 substitutions (AlcoR demo) — [AlcoR](https://pmc.ncbi.nlm.nih.gov/articles/PMC10716826/); order-19 tolerant model in the T2T baseline — [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf).

**XM copy expert [read] — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)**

- A copy expert at offset f predicts x_i = x_{i-f} with p = (r+1)/(w+2), where r is correct predictions in a window w. The remaining 1-p is spread evenly over the other symbols.
- Experts are proposed by hashing the h preceding symbols, with h = 6 for protein and 11 for DNA.
- Combination is P = Σ P_k · w_k with w_k ∝ 2^(-3·AveMsgLen over the last w = 20 symbols).
- A copy expert is trusted only if its average code length is below C_Markov - T, with T = 1.0 bit for protein and 0.5 for DNA.
- Background experts for protein: order-1 Markov, plus an order-1 local "context Markov" over the last 512 symbols.
- The maximum expert count for the protein table is not stated in the text.

**Weighted stochastic repeat models [fetched/read]**

- After a k-mer match, a position is drawn uniformly from those stored for that k-mer, which spreads repeats along the sequence and avoids storing indexes. — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074); [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf)
- The number of concurrent models is capped by a maximum RPN (example k = 8), and each is switched off at a performance threshold. — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074)
- JARVIS2's local variant keeps only positions from the latest l symbols, which permits smaller k without losing sensitivity. Repeat weights use a very small forgetting factor so they adapt fast. — [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf)
- Repeat-model probability comes from hit and miss counts, tabulated for counts up to 200. — [JARVIS3](https://academic.oup.com/bioinformatics/article/40/12/btae725/7914925)

**Weight updates (soft blending) [fetched] — [Jarvis](https://www.mdpi.com/1099-4300/21/11/1074)**

- P(x_i) = Σ_m P_m(x_i | c) · w_{m,i}, with w_{m,i} ∝ (w_{m,i-1})^{γ_m} · P_m(x_i | c), normalised.
- γ is in [0,1): typically below 0.9 for low orders and near 0.95 for high orders (DNA values).
- Jarvis also uses a binary CPCM to pick between the CM and RM classes per symbol.

**Neural mixing [fetched]**

- *AC2:* one hidden layer (sigmoid), softmax output, cross-entropy loss, Xavier initialisation, online SGD per symbol, default 128 hidden nodes (40 nodes gives 1.725 vs 1.718 bps on PDBaa at about half the time), `-lr 0.03` in reference mode. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- *AC2 inputs:* (p - 1/n)·5; the AC mixer output scaled by 10; mean frequencies over the last 8, 16 and 64 symbols ×5; and a per-symbol moving average avg ← 0.8 + 0.2·avg on occurrence, else 0.2·avg. A selection heuristic picks AC-mixer or NN output by EMA of estimated bits. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- *GeCo3:* sigmoid hidden layer, MSE loss, stretched inputs, 64 hidden nodes and lr 0.03 in most benchmarks, plus derived features (hit, best, bits, nnbits, recent frequencies). — [GeCo3](https://academic.oup.com/gigascience/article/9/11/giaa119/5974977)
- *JARVIS2:* takes the MLP from GeCo3 with minor changes, and its inputs are FCM, STCM and WLSRM outputs. — [JARVIS2](https://sigport.org/sites/default/files/docs/DCC_final.pdf)

**Cache-hash [fetched]**

- Stores only the latest entries up to a collision limit, giving constant peak RAM. AC2's example: k = 10, |A| = 20, 8-bit counters would be "186 TB" as a full table. Counters shrink from 8 to 2 bits per symbol. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)

### Inferences

- XM's copy expert codes a miss at log2(19/(1-p)). At p = 0.9, a hit costs 0.15 bits and a miss 7.57 bits, for 0.89 bits/residue at 90% identity: H(0.1) = 0.47 plus 0.1·log2 19 = 0.42. That second term is what a substitution-aware miss distribution could reduce. This is my arithmetic, with no measured gain in the literature.
- STCM and copy models are close in spirit but differ in scale. STCM needs a populated high-order table, while copy models need one hash hit and a stored sequence. For protein, order 6-7 tables become sparse fast (20^7 ≈ 1.3×10⁹ contexts), which favours copy models or small-k hashes.
- Neither model class handles indels directly. A copy or STCM loses sync at an indel and must recover through a new k-mer hit or by context recovery.

### Gaps

- The exact STCM estimator equations were not read; they are in the paywalled PACBB paper, and PMC equation images were not captured by the fetch.
- No source gives optimised copy-model k, threshold or concurrent-model counts for protein beyond XM. The AC README leaves the `<e>` field largely unexplained.

## 4. Logistic mixing, SSE and entropy-coding fundamentals

### Takeaway

Mahoney's 2005 report is the citation for context mixing and gradient weight updates, but it is not the source of logistic mixing, which arrived with PAQ7. Cite "Data Compression Explained" or Knoll & de Freitas for the logistic form.

### Cited Findings

- **Mahoney 2005 [read]:** Technical Report CS-2005-16, Florida Tech. It describes models as bit counts combined by S0 = ε + Σ w_i n0_i and S1 = ε + Σ w_i n1_i, with weights updated along the coding-cost gradient: w_i ← max[0, w_i + (x - p1)(S·n1_i - S1·n_i)/(S0·S1)]. It also covers nonstationary and semi-stationary counter updates. — [Mahoney 2005](http://mattmahoney.net/dc/cs200516.pdf)
- **Logistic mixing:** p = squash(Σ w_i stretch(p_i)), stretch(p) = ln(p/(1-p)), and w_i ← w_i + λ(y - p) stretch(p_i). PAQ7 introduced this form. — [Data Compression Explained](https://mattmahoney.net/dc/dce.html)
- **Theory and SSE figures [read]:** paq8l uses 552 predictors, with each mixer node a Bernoulli logistic model updated online. APMs typically reduce prediction error by about 1%. — [Knoll & de Freitas, arXiv:1108.3298](https://arxiv.org/abs/1108.3298)
- **SSE mechanics [read]:** In PAQ2 (Osnach, May 2003), a 2-D table takes the mixer probability, quantised to 64 non-uniform values, and a 10-bit context, and outputs a refined probability whose entry is moved by the prediction error. PAQ3 uses 32 buckets with linear interpolation. — [Mahoney 2005](http://mattmahoney.net/dc/cs200516.pdf)
- **Arithmetic coding:** Witten IH, Neal RM, Cleary JG. CACM 30(6):520-540, 1987, DOI 10.1145/214762.214771 (CR). It separates model from coder and is faster for adaptive models. — [abstract page](https://cs.toronto.edu/~radford/ac-cacm.abstract.html)
- **ANS:** Duda J. arXiv:1311.2540, 2013. Reports decoding about 50% faster than Huffman for a 256-symbol alphabet with a rate similar to arithmetic coding (Collet's implementation). — [arXiv](https://arxiv.org/abs/1311.2540)
- **Range coding, citation-level only:** Martin GNN. "Range encoding: an algorithm for removing redundancy from a digitized message." Video & Data Recording Conf., Southampton, July 1979. Seen only as a reference in another paper; the initials are from memory. — [arXiv:2302.00819](https://arxiv.org/pdf/2302.00819)
- **PPM:** Cleary JG, Witten IH. IEEE Trans. Comm. 32(4):396-402, 1984, DOI 10.1109/TCOM.1984.1096090 (CR). — [Crossref](https://doi.org/10.1109/TCOM.1984.1096090)
- **Cross-entropy equivalence:** Bits per symbol under arithmetic coding are very close to categorical cross-entropy. — [DeepZip](https://arxiv.org/abs/1811.08162)

### Inferences

- PAQ mixes binary decisions, whereas AC2 and GeCo3 mix one distribution per symbol over the whole alphabet. For a 20-letter alphabet, a binary decomposition with logistic mixing is a legitimately different design from AC2's softmax MLP. I found no protein compressor paper comparing them directly, apart from AC2-vs-CMIX as whole systems.
- ANS is likely unattractive for per-symbol adaptive models because it decodes in reverse order of encoding. Range or arithmetic coding is the natural fit. That is reasoning from the coder's design, not a cited benchmark.

### Gaps

- No primary Martin 1979 text was seen. I found no measured SSE gain on protein.

## 5. Benchmarks, including repetitive vs non-repetitive protein numbers

### Takeaway

SCB is the canonical benchmark but I could not retrieve its protein values, as its site was unreachable. The usable bps split comes from AC2: 1.15-1.86 on redundant collections, 2.96 (BT), 3.37 (FM) and 3.72 (HS) on larger eukaryotic proteomes, and mostly 3.8-4.3 on the remaining proteomes (SC, bacteria, archaea, viruses).

### Cited Findings

- **SCB citation [fetched]:** Kryukov K, Ueda MT, Nakagawa S, Imanishi T. GigaScience 9(7):giaa072, 2020, DOI 10.1093/gigascience/giaa072 (CR). 430 settings of 48 compressors (29 specialised, 19 general) on 27 datasets, with 17 measures. — [SCB paper](https://academic.oup.com/gigascience/article/9/7/giaa072/5867695)
- **SCB protein datasets [fetched]:** PDB (109,914 seqs, 67.6 MB), Homo sapiens GRCh38 (105,961, 73.2 MB), NCBI Virus RefSeq Protein (373,332, 122 MB), UniProtKB Swiss-Prot (560,118, 277 MB). Among sequence compressors only AC (v1.1), BLAST and NAF support protein. The paper's text gives no protein ratios and points to the site. — [SCB paper](https://academic.oup.com/gigascience/article/9/7/giaa072/5867695)
- **Protein vs gzip-9 [read]:** naf-22 and lzturbo-49 are 1.8× and xz-e9 1.7× more compact. For database use, naf-21 is 2.0× better; for one-time transfer, zstd-2-4t and naf-1 are 2.4× better. The preprint's list of tools differs from the journal version. — [Kryukov et al., bioRxiv 642553](https://www.biorxiv.org/content/10.1101/642553v1.full.pdf)
- **Bps by data class [fetched]:** See the AC2 table in section 2. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)

### Inferences

- Savings against 4.322 bps for AC2: 73% (GRCh38 set), 57% (UniProt), 31% (BT), 14% (HS), 5.6% (HI), 4.3% (XV).
- "Repetitive" in these sets mostly means database redundancy, such as isoforms and homologues, not internal tandem repeats. The two should not be conflated in a paper.
- SCB's protein sets are only 67.6-277 MB, which is not "massive" by current standards.

### Gaps

- `kirr.dyndns.org/sequence-compression-benchmark` did not resolve from here, so SCB per-compressor protein numbers remain unretrieved. GigaDB dataset 100762 is the fallback. — [GigaDB](https://gigadb.org/dataset/100762)
- I found no benchmark on a set enriched for low-complexity or tandem-repeat proteins, and no published bps for one.

## 6. Low-complexity and tandem-repeat protein sequences; compression-based repeat detection

### Takeaway

Compression-based detection of repeats is an established idea, mostly on DNA. Protein repeat detectors are numerous but do not compress. I found no compressor designed for and evaluated on protein tandem or low-complexity repeats.

### Cited Findings

- **Rivals et al. 1997 [abstract]:** CABIOS 13(2):131-136, DOI 10.1093/bioinformatics/13.2.131 (CR). A true property yields a description shorter than the literal sequence, and more compression means more significance. Applied to approximate tandem repeats of short motifs on four yeast chromosomes. — [OUP](https://academic.oup.com/bioinformatics/article/13/2/131/248706)
- **STAR [abstract]:** Delgrange O, Rivals E. Bioinformatics 20(16):2812-2820, 2004, DOI 10.1093/bioinformatics/bth335 (CR). Exact location of approximate tandem repeats of a motif with an MDL criterion, on DNA. — [Rivals publications](https://www.lirmm.fr/~rivals/PUBLI/)
- **Rivals et al. 1996 [abstract]:** "A guaranteed compression scheme for repetitive DNA sequences", DCC 1996, p. 453. — [Rivals publications](https://www.lirmm.fr/~rivals/PUBLI/)
- **AlcoR [fetched]:** Silva JM, Qi W, Pinho AJ, Pratas D. GigaScience 12:giad101, DOI 10.1093/gigascience/giad101 (CR; Crossref issued-year shows 2022, the volume is 2023). FCM + STCM bidirectional complexity profiles: take the minimum of both directions, smooth, then threshold. It accepts protein and simulated protein, but reports no proteome-scale results. — [AlcoR](https://pmc.ncbi.nlm.nih.gov/articles/PMC10716826/)
- **Information profiles [read]:** XM yields per-symbol information content, where repeats show as visible features, and notes the code-length figures match actual compression to four decimals. — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **Protein detectors [abstract]:**
  - T-REKS clusters the lengths between identical short strings with K-means. — [T-REKS](https://academic.oup.com/bioinformatics/article-pdf/25/20/2632/48993465/btp482.pdf)
  - XSTREAM handles imperfect, variable-length and nested repeats. — [2026 LCR benchmark](https://www.nature.com/articles/s41598-026-48432-3)
  - DetectRepeats benchmark: 4,436 possible tandem repeats within 16,323 structures identified by CE-Symm. RADAR, T-REKS and XSTREAM found relatively few true positives before accruing false positives. — [NAR 2025 gkaf866](https://academic.oup.com/nar/article/53/17/gkaf866/8249846)
  - 2026 LCR benchmark in *Sci. Rep.*: fLPS, fLPS 2.0, AlcoR, Dotplot, SEG, LCRFinder, T-REKS, XSTREAM on the human proteome; repeat tools overlap little with composition-bias tools. — [benchmark](https://www.nature.com/articles/s41598-026-48432-3)
  - ProRepeat: repository of perfect and approximate tandem repeats and low-complexity sequence across 85 eukaryotic proteomes. — [ProRepeat](https://academic.oup.com/nar/article-pdf/40/D1/D394/9473914/gkr1019.pdf)

### Inferences

- Low-overlap findings suggest two distinct signals a compressor must cover: composition bias, handled by short local windows like XM's order-1 over 512 symbols, and periodic repeats, handled by short-offset copy models. This is design reasoning, not tested here.
- DetectRepeats-style structural benchmarks and ProRepeat could seed an evaluation corpus. Licensing and availability were not checked.

### Gaps

- The compression-based significance method of Milosavljević & Jurka appeared only as a citation in a thesis and was not verified.
- The protein-side evidence for the MDL criterion is missing; STAR and Rivals et al. are DNA results.

## 7. Substitution-matrix-aware prediction and reduced alphabets

### Takeaway

Substitution knowledge appears in CP and ProtComp, the two oldest methods, and I found it in no modern compressor I could inspect. Reduced alphabets are well studied for fold recognition, but I found no measured use in lossless compression.

### Cited Findings

- **CP:** Weights contexts by similarity, with mutation-probability weights according to later descriptions. BLOSUM appears in the paper's reference list per Semantic Scholar, but no result states CP's weights come from BLOSUM. — [Semantic Scholar snippet](https://www.semanticscholar.org/paper/Protein-is-incompressible-Nevill-Manning-Witten/b797f7f8b7ea56575deee889b9a0ce8bad4b780c). BLOSUM: Henikoff S, Henikoff JG. PNAS 89(22):10915-10919, 1992, DOI 10.1073/pnas.89.22.10915 (CR). — [Crossref](https://doi.org/10.1073/pnas.89.22.10915)
- **ProtComp:** Builds a substitution probability matrix from approximate repeats, either updating it adaptively or sending it as side information. — [survey](https://www.mdpi.com/2078-2489/7/4/56); [ResearchGate snippet](https://www.researchgate.net/publication/4095934_Protein_Is_Compressible)
- **XM:** A copy expert's residual probability goes evenly to all other symbols. [read] — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **Reduced alphabets:** Murphy LR, Wallqvist A, Levy RM. Protein Eng. 13(3):149-152, 2000, DOI 10.1093/protein/13.3.149 (CR), groupings based on BLOSUM50. — [Murphy et al.](https://www.semanticscholar.org/paper/Simplified-amino-acid-alphabets-for-protein-fold-Murphy-Wallqvist/eda832c425dd213a76859b0f06347f1687b647e3). Li T, Fan K, Wang J, Wang W. Protein Eng. 16(5):323-330, 2003, DOI 10.1093/protein/gzg044 (CR). — [Li et al.](https://academic.oup.com/peds/article/16/5/323/1542677). Published groupings such as Murphy10: A, C, G, H, P, LVIM, ST, FYW, EDNQ, KR. — [Biopython docs](https://biopython.org/docs/1.75/api/Bio.Alphabet.Reduced.html)

### Inferences

- Reduced-alphabet use in a lossless coder must be as a context or hash key, not as a replacement alphabet: the full residue still has to be coded. Hashing on Murphy10 letters would let copy models start from diverged k-mers that an exact 20-letter hash misses. No publication I found tests this.
- A matrix-derived miss distribution in a copy model mathematically attacks the 0.1·log2 19 term in section 3. How much it saves is an open empirical question, and it should shrink as identity rises.

### Gaps

- AC, AC2 and Pinho & Pratas could conceivably have matrix components in text I did not read. Descriptions read so far name none. Confirm against the DCC 2024 full text before claiming novelty.

## 8. Generic baselines and why they do poorly on approximate repeats

### Takeaway

Generic LZ coders look respectable on redundant collections but are near or worse than block-sorting on non-repetitive proteomes. No fetched paper isolates the mechanism experimentally for protein, so the "broken-match" explanation should be presented as reasoning backed by indirect numbers.

### Cited Findings

- **DEFLATE:** RFC 1951 §3.2.5: lengths 3-258, distances 1-32,768. — [RFC 1951](https://www.rfc-editor.org/rfc/rfc1951.txt)
- **Zstandard:** Format maximum window 3.75 TB, min 1 KB; for interoperability, decoders are recommended to support up to 8 MB and encoders should not generate frames requiring more. Huffman codes literals and FSE codes sequences. — [RFC 8878](https://www.rfc-editor.org/rfc/rfc8878.txt). Level 22 uses a 128 MiB window with optimal parsing per one recent paper. — [arXiv 2610.14079](https://arxiv.org/pdf/2610.14079)
- **Brotli:** Window (1<<WBITS)-16, from 1 KiB to 16 MiB, with a 122,784-byte static dictionary and context modelling. — [RFC 7932](https://www.rfc-editor.org/rfc/rfc7932.txt)
- **Foundations:** Ziv J, Lempel A. IEEE Trans. IT 23(3):337-343, 1977, DOI 10.1109/TIT.1977.1055714 (CR). — [Crossref](https://doi.org/10.1109/TIT.1977.1055714). Burrows M, Wheeler DJ. DEC SRC Research Report 124, 10 May 1994. — [report](https://www.cl.cam.ac.uk/teaching/2425/Bioinfo/papers/burrows_wheeler.pdf)
- **Measured weakness:** LZMA -9 -e is worse than BBB on 11 of 16 DS2 proteomes (my count from the AC2 table) and above 4.322 bps on EP (4.434), yet beats BBB on all DS1 sets. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- **General statement:** "most general purpose compressors fail to compress to less than that base line" (of 4.322 bps), as stated in 2007. [read] — [Cao et al. 2007](https://allisons.org/ll/Publications/2007DCC/preprint.pdf)
- **Offset economics:** Wide windows reach distant repeats but make every offset expensive, while narrow windows miss repeats. — [arXiv 2610.14079](https://arxiv.org/pdf/2610.14079)
- **Other baseline context:** Across many datasets gzip is "far from an optimal choice". — [Kryukov et al., bioRxiv 642553](https://www.biorxiv.org/content/10.1101/642553v1.full.pdf)

### Inferences

- **Back-of-envelope, my own:** At 90% identity, exact runs average about 10 residues. With about 20 bits per match token in a 32K window and a literal of about 4.2 bits at each mismatch, DEFLATE-style parsing pays about 2.4 bits/residue, compared to about 0.89 for an ideal copy model at the same identity. Actual values depend on token modelling.
- LZMA's reuse of recent match distances, which is from my memory of the format and not verified in this run, should narrow that gap on aligned repeats, and may partly explain why it does so well on DS1.
- Short tandem repeats have very small offsets, so LZ handles exact ones cheaply, while diverged ones still fragment.

### Gaps

- No fetched source directly measures LZ vs copy-model bits as a function of repeat identity on protein. A simple synthetic experiment would fill this and could be a paper figure.
- bzip2's 900 kB block limit and xz's window sizes are from memory and were not checked here.

## 9. Referential and collection compression for massive files

### Takeaway

RLZ-style factoring and run-length indexes work extremely well for near-identical genome collections. Protein equivalents are sparse: CaBLASTP is search-oriented, and the only numbers I found on protein reference coding are AC2's cross-species values.

### Cited Findings

- **RLZ [abstract]:** Kuruppu S, Puglisi SJ, Zobel J. SPIRE 2010, LNCS 6393:201-206, DOI 10.1007/978-3-642-16321-0_20 (CR). LZ77 factorisation relative to a base, with a self-index on that base; individual human genomes in about 0.1 bits per base. — [Springer](https://link.springer.com/chapter/10.1007/978-3-642-16321-0_20)
- **FM-index [abstract]:** Ferragina P, Manzini G. FOCS 2000, pp. 390-398, DOI 10.1109/SFCS.2000.892127 (CR); J. ACM 52(4):552-581, 2005, DOI 10.1145/1082036.1082039 (CR). At most 5nH_k + o(n) bits. — [JACM PDF](https://people.unipmn.it/manzini/papers/jacm05a.pdf)
- **r-index [abstract]:** Gagie T, Navarro G, Prezza N. J. ACM 67(1), 2020, DOI 10.1145/3375890 (CR). O(r) space location in BWT-run-bounded space; 250 MB for 1 chromosome and 550 MB for 1,000 chromosomes. — [JACM](https://dl.acm.org/doi/fullHtml/10.1145/3375890)
- **GDC 2 [abstract]:** Deorowicz S, Danek A, Niemiec M. Sci. Rep. 5:11565, 2015, DOI 10.1038/srep11565 (CR). Two-level Ziv-Lempel factoring; 1,092 human genomes, about 6.7 TB to about 700 MB. — [Nature](https://www.nature.com/articles/srep11565)
- **FRESCO [abstract]:** Wandelt S, Leser U. TCBB 10(5):1275-1288, 2013. Second-order referential compression reaching 4,000:1 and above on human genomes. — [PubMed](https://pubmed.ncbi.nlm.nih.gov/24524158/)
- **Protein collections:** CaBLASTP (Daniels NM, Gallant A, Peng J, Cowen LJ, Baym M, Berger B. Bioinformatics 29(13):i283-i290, 2013, DOI 10.1093/bioinformatics/btt214 (CR)) compresses by local similarity so that search scales almost linearly in unique data. It is search-oriented, not a bps-optimised archive. — [PubMed](https://pubmed.ncbi.nlm.nih.gov/23812995/)
- **Resource limits at scale:** AC needs 111 GB on UniProt and CMIX 63+ hours on DS1, while AC2 caps RAM via cache-hash. — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)
- **FFC (2026) [abstract]:** Scalable FASTA compressor that mostly detects non-DNA as mixed chunks and passes them to zstd, so it probably adds little for protein. — [FFC](https://academic.oup.com/bioinformatics/article/42/3/btag132/8538003)

### Inferences

- Exact-match factoring suits very high identity. Protein homologues are typically much more diverged than human resequencing, so RLZ gains won't transfer directly, and Murphy-style or matrix-aware matching might be the bridge. This is unmeasured.
- Random access is an unaddressed requirement for massive-protein use: online-adaptive mixers (AC2 and relatives) need all prior symbols to decode any later one, unlike the RLZ family.

### Gaps

- MEM-based collection tools: I did not confirm any specific paper that labels its method "MEM-based". GDC 2's sources say Ziv-Lempel factoring.
- I found no RLZ or r-index evaluation on protein collections.

## 10. Protein-specific neural compressors to 2026, and the literature gap for quasi-repeat protein compression

### Takeaway

I found no protein-specific deep compressor (transformer, LSTM or PLM-driven) with published lossless bps. The only neural protein compressors verified are small online MLP mixers (AC2, Pinho & Pratas). The clearest open area is a compressor targeting and evaluated on approximate internal repeats in protein.

### Cited Findings

- **Protein-language-model work is not lossless sequence coding:** HPCT compresses embeddings (128× channel, 8× length) with no bps — [bioRxiv 2024.08.06.606920](https://www.biorxiv.org/content/10.1101/2024.08.06.606920v2.full); ProtTeX-CC reduces LLM context length — [arXiv 2508.12212](https://arxiv.org/pdf/2508.12212); Latent protein languages use ESM-2-based tokens for generation, without compression rates — [arXiv 2610.03978](https://arxiv.org/pdf/2610.03978).
- **Relevant theory:** Minimising log-loss is equivalent to minimising arithmetic-coded length. — [Language Modeling Is Compression, arXiv 2309.10668](https://arxiv.org/pdf/2309.10668)
- **Recent general and DNA learned compressors, not protein:** TRACE — [arXiv 2203.16114](https://arxiv.org/pdf/2203.16114); PMKLC — [arXiv 2507.12805](https://arxiv.org/pdf/2507.12805); AgentGC — [arXiv 2601.13559](https://arxiv.org/pdf/2601.13559); GeneZip, where repetitive regions get fewer tokens per base — [arXiv 2602.17739](https://arxiv.org/pdf/2602.17739). I saw only snippets.
- **State of field:** On DS1 the AC2-to-LZMA gap is only 3.5-7.2% (my calculation), at roughly 46× the time on DS1 (3h13m vs 4m10s). — [AC2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8146440/)

### Inferences: the gap, stated for a paper

These are absence-of-evidence claims from this search, not proofs. Check them against the DCC 2024 full text and run a final Scholar pass.

1. No benchmark set enriched for tandem-repeat or low-complexity protein has published bps. All standard sets are whole proteomes or databases.
2. No modern compressor I could inspect uses a substitution matrix in copy-model miss prediction. CP and ProtComp did something related, but pre-date copy models + neural mixing.
3. Repeat-seeding on reduced alphabets (matching diverged k-mers) is untested for protein compression.
4. Indel recovery in copy models is not studied for protein, though indels are common in repeat units; this is biological knowledge rather than a cited finding here.
5. No published curve shows compressor bps vs repeat identity on protein. Such a curve would show where each method degrades.
6. Short-period models tailored to tandem units (period-aware copy at small offsets) have no protein-compression evaluation that I found.
7. Massive-file random access with context-mixing compressors is unaddressed for protein.

### Gaps and verification summary

**Could not verify; do not cite without checking:**

- Pinho & Pratas 2024: abstract only, no numbers.
- Hategan & Tabus 2004: DOI 10.1109/NORSIG.2004.250159 came from a search result and was **not found in Crossref**. The citation itself is corroborated by Cao et al.'s reference list.
- Nevill-Manning & Witten 1999 full text; its numbers are second-hand.
- Martin 1979: citation only.
- The 3.75 bps "peak" for ProtComp and its 1.3:1 ratio are snippet-only and possibly from the incorrect corpus.
- Order-0 protein entropy of about 4.19 bps: from memory, unverified.
- Authors of arXiv 2309.10668 and of the other arXiv snippets are not listed here because I did not confirm them.

**A wrong path to avoid:** AC is not in GigaScience; a guessed URL there resolved to an unrelated pecan genome paper. JARVIS2 is by Pratas & Pinho (DCC 2023), and JARVIS3 is by Sousa, Pinho & Pratas in *Bioinformatics*, not GigaScience.

**Source caveat:** Several 2026-dated arXiv identifiers appeared in search results; I did not open them in full, and they should be checked before citing.

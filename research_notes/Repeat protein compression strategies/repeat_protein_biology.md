# Repeat protein biology: classification, unit similarity, detection, and what a compressor can exploit

Scope date: 2026-12-09. Three kinds of evidence appear below and are labelled, because they carry different weight:

- **Literature**: a linked publication, checked against PubMed or PMC in this session.
- **Live data**: a direct query to RCSB, UniProt, RepeatsDB or AlphaFold DB on 2026-12-09.
- **Own measurement**: computed for these notes from RCSB coordinates and RepeatsDB unit boundaries. It has not been peer reviewed or checked against TM-align or Foldseek, which were not installed. It was done because the literature has no per-family table of inter-unit RMSD and identity.

Citation verification depth is listed in the last section. Most numbers come from full text or abstracts, and several famous papers were only confirmed to exist.

## How are repeat proteins classified, and how common are they?

### Takeaway

Kajava's scheme sorts repeats mainly by unit length into five classes, and RepeatsDB implements it. Sequence-based prevalence estimates run from about 9% to 69% depending on detector and definition, so "fraction of proteins with repeats" has no single value. Structured repeats, the part with exploitable 3D redundancy, are a much smaller share (about 5.6% of Swiss-Prot by STRPsearch).

### Cited Findings

**Classification**

- Class boundaries as RepeatsDB states them: under 5 residues forms crystallites (class I) or fibrous structures such as collagen and coiled coils (class II); 5-40 residues forms open solenoids (class III) or closed toroids (class IV); above about 50 residues forms beads-on-a-string domains (class V). Assignment is "based mainly on repeat unit length" — [Di Domenico et al. 2014, NAR 42:D352, doi:10.1093/nar/gkt1175](https://pmc.ncbi.nlm.nih.gov/articles/PMC3964956/)
- Kajava 2012 reports "a straightforward relationship between their architecture and the length of the repetitive units" — [Kajava 2012, J Struct Biol 179:279, doi:10.1016/j.jsb.2011.08.009](https://pubmed.ncbi.nlm.nih.gov/21884799/). I read only the abstract, so the class boundaries above are from RepeatsDB rather than Kajava's own text.
- The scheme changed over time. Kajava 2001 had four classes (1-2 residues crystalline; 3-4 fibrous; 5-40 solenoid; beads above 30), and the 2012 version split class III into solenoid and non-solenoid — [Pellegrini 2015, Front Bioeng Biotechnol 3:143, doi:10.3389/fbioe.2015.00143](https://pmc.ncbi.nlm.nih.gov/articles/PMC4585158/), describing [Kajava 2001, J Struct Biol 134:132, doi:10.1006/jsbi.2000.4328](https://pubmed.ncbi.nlm.nih.gov/11551175/). So "class IV" means different things in 2001 and 2012 sources.
- The hierarchy today is Class, Topology, Fold, Clan, and each unit and insertion is linked to a region — [Clementel et al. 2025, NAR 53:D575, doi:10.1093/nar/gkae965](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701623/)
- Live classification tree: 123 nodes and 29 folds. Topologies are 1.1-1.2 (crystalline), 2.1 collagen, 2.2 coiled coil, 3.1 beta-solenoid, 3.2 alpha/beta solenoid, 3.3 alpha-solenoid, 3.4 beta hairpins, 4.1 TIM barrel, 4.2 beta-barrel, 4.3 trefoil, 4.4 propeller, 4.5 alpha/beta prism, 4.6 alpha-barrel, 4.7 alpha/beta barrel, 4.8 aligned prism, and 5.1-5.5 beads — [RepeatsDB API, /production/classification](https://repeatsdb.org/api/production/classification)
- A stricter operational definition, STRPs (Structural Tandem Repeat Proteins), separates structured repeats from other repeat types — [Monzon et al. 2023, J Struct Biol 215:108023, doi:10.1016/j.jsb.2023.108023](https://pubmed.ncbi.nlm.nih.gov/37652396/)

**RepeatsDB versions**

- 2014: 10,745 predicted repeat structures, 2,797 classified, 321 with detailed annotation — [Di Domenico 2014](https://pubmed.ncbi.nlm.nih.gov/24311564/)
- 2017 (2.0): about 5,400 structures with high-quality annotation — [Paladin et al. 2017, NAR 45:D308, doi:10.1093/nar/gkw1136](https://pmc.ncbi.nlm.nih.gov/articles/PMC5210593/). PubMed also holds a second record for the same title, [NAR 45:3613, doi:10.1093/nar/gkw1268](https://pubmed.ncbi.nlm.nih.gov/27928056/). I cite D308 as the primary version and did not determine what the second record is.
- 2021 (3.0): automatic pipeline over the whole PDB with RepeatsDB-lite — [Paladin et al. 2021, NAR 49:D452, doi:10.1093/nar/gkaa1097](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778985/)
- 2025: PDB reviewed, 4,092 proteins, 15,141 chains, 16,282 regions, 106,408 units. AlphaFoldDB predicted, 30,220 proteins and chains, 33,207 regions, 250,416 units. STRPsearch scanned 542,378 Swiss-Prot models — [Clementel 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701623/)
- RepeatsDB-lite: [Hirsh et al. 2018, NAR 46:W402, doi:10.1093/nar/gky360](https://pmc.ncbi.nlm.nih.gov/articles/PMC6031040/). ReUPred: [Hirsh et al. 2016, Amino Acids 48:1391, doi:10.1007/s00726-016-2187-2](https://pubmed.ncbi.nlm.nih.gov/26898549/)
- Live database, 2026-12-09: 47,427 annotations (15,165 PDB chains from 8,974 structures; 32,262 AlphaFoldDB) — [RepeatsDB API](https://repeatsdb.org/api/production/annotations?limit=1&skip=0). Regions by class: class 1, 0; class 2, 50; class 3, 11,042; class 4, 31,340; class 5, 5,805; unclassified, 760.
- Live unit-length medians, from my tabulation of that table (5th-95th percentile in brackets): collagen 3 (3-4); RepeatsDB coiled coil 19 (13-27); beta-solenoid 20 (14-39); alpha/beta solenoid 24 (21-33); alpha-solenoid 36 (27-55); TIM 30 (21-46); trefoil 43 (33-78); propeller 45 (35-66); alpha/beta prism 71 (55-78); alpha beads 72 (29-85); beta-sandwich beads 104 (88-118); alpha/beta-sandwich beads 96 (86-113). Median units per region: 6 alpha-solenoid, 10 alpha/beta solenoid, 6 propeller, 5 beta-sandwich beads. Maximum: 77 units in an alpha-solenoid region.

**Prevalence, sequence-based**

| Estimate | Population | Source |
| --- | --- | --- |
| 14% of all proteins; eukaryotic proteins 3x as likely as prokaryotic | All known sequences, 1999 | [Marcotte et al. 1999, JMB 293:151, doi:10.1006/jmbi.1999.3136](https://pubmed.ncbi.nlm.nih.gov/10512723/) |
| 25% of eukaryotic proteins | Stated estimate | [Biegert & Söding 2008, Bioinformatics 24:807, doi:10.1093/bioinformatics/btn039](https://pubmed.ncbi.nlm.nih.gov/18245125/) |
| 9.1% of Swiss-Prot (33,151 of 364,403) with similarity 0.7-1 | T-REKS, Jan 2009 | [Jorda et al. 2010, FEBS J 277:2673, doi:10.1111/j.1742-464X.2010.07684.x](https://pmc.ncbi.nlm.nih.gov/articles/PMC2928880/) |
| 1 in 3 mammalian proteins ("conservative") | Stated estimate | [Schaper et al. 2014, MBE 31:1132, doi:10.1093/molbev/msu062](https://pubmed.ncbi.nlm.nih.gov/24497029/) |
| 50.9% eukaryotes, 68.8% human, 61.9% mouse, 60.8% fly, 43.6% viruses, over 30% bacteria and archaea, 28% E. coli | Swiss-Prot, ensemble of predictors | [Delucchi et al. 2020, Genes 11:407, doi:10.3390/genes11040407](https://pmc.ncbi.nlm.nih.gov/articles/PMC7230257/) |
| At least 1 in 500 eukaryotic proteins with ARM/HEAT | Profile search | [Andrade et al. 2001, JMB 309:1, doi:10.1006/jmbi.2001.4624](https://pubmed.ncbi.nlm.nih.gov/11491282/) |

- Conflict inside Delucchi 2020: the abstract says 50.9% of "proteins", while the Results say 50.9% of "all eukaryotic proteins" — [Delucchi 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7230257/). The Results wording is the more specific one, so use it. In that census, positive length correlation shrinks the eukaryote-prokaryote gap: "when the difference in length is taken into account the difference is quite small."
- Only 14% of Pfam families form repeats, and the ten largest families account for 62% of repeating domains. Repeats often expand by several domains at once; nebulin expands mainly in units of seven domains. 30% of repeats with ten or more domains lie in one exon (78% for long human C2H2 zinc fingers) — [Björklund et al. 2006, PLoS Comput Biol 2:e114, doi:10.1371/journal.pcbi.0020114](https://pmc.ncbi.nlm.nih.gov/articles/PMC1553488/)
- Andrade's review treats six prolific types (beta-propellers, beta-trefoils, TPR, ankyrin, armadillo/HEAT, LRR) and notes "constraints on sequence conservation appear to be relatively lax" — [Andrade et al. 2001, J Struct Biol 134:117, doi:10.1006/jsbi.2001.4392](https://pubmed.ncbi.nlm.nih.gov/11551174/)

**Prevalence, structure-based**

- 19% of PDB proteins contain 3D tandem repeats by TAPO — [Do Viet et al. 2015, FEBS Lett 589:2611, doi:10.1016/j.febslet.2015.08.025](https://pubmed.ncbi.nlm.nih.gov/26320412/)
- 10-15% of ASTRAL40 domains are symmetric by SymD (968 to 1,385 domains at Z-score 10 and 8) — [Kim et al. 2010, BMC Bioinformatics 11:303, doi:10.1186/1471-2105-11-303](https://pmc.ncbi.nlm.nih.gov/articles/PMC2894822/)
- 18% of SCOP superfamilies are pseudo-symmetric in the abstract, and 23.9% of sampled superfamilies contain a structural repeat in the census. 91.3% of those are cyclic and 75.5% of cyclic are two-fold — [Myers-Turnbull et al. 2014, JMB 426:2255, doi:10.1016/j.jmb.2014.03.010](https://pmc.ncbi.nlm.nih.gov/articles/PMC4456030/)
- About 25% of proteins contain repeating structures, and 25.8% of benchmark domains do — [Bliven et al. 2019, PLoS Comput Biol 15:e1006842, doi:10.1371/journal.pcbi.1006842](https://pmc.ncbi.nlm.nih.gov/articles/PMC6504099/)
- 2.8% of PDB chains (15,141 of 555,335, June 2019) by PRIGSA2, requiring at least three tandem copies — [Chakrabarty & Parekh 2022, Protein Sci 31:23, doi:10.1002/pro.4052](https://pmc.ncbi.nlm.nih.gov/articles/PMC8740836/). That 15,141 equals RepeatsDB's 2025 chain count; the two papers report it independently, and the match looks coincidental.

### Inferences

- About 5.6% of Swiss-Prot models carry a detected structured tandem repeat (30,220 of 542,378, from Clementel 2025). This is a floor, since STRPsearch only finds what its unit library represents.
- Prevalence spans 2.8% to 69% because detectors measure different things. A sequence "tandem repeat" count is dominated by short, low-complexity, often disordered segments, and these carry little 3D coordinate redundancy (see the next section). A compressor should plan on the structural figures of about 5-25%, not the 50-69% sequence figures.
- RepeatsDB is class-skewed: class 4 regions are 64% of all regions, driven by TIM barrels (16,688). Those have the weakest unit similarity I measured, so RepeatsDB membership alone is a poor proxy for compressibility.

### Gaps

- No RepeatsDB update paper after the 2025 issue turned up. The [2026 NAR database issue editorial](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12807761/) appeared in search, but I did not read its full listing, so a 2026 update is not ruled out. The live API count of 47,427 exceeds the paper's 45,361 chains, so the data have moved since publication.
- Kajava 2012 full text was not accessed.
- No kingdom-resolved prevalence of structured repeats was found.

## How similar are repeat units, in sequence and in structure?

### Takeaway

Natural units typically share about 10-25% identity while their Cα cores superpose at about 1-2 Å, so structure is far better conserved than sequence. Consensus designs (up to 99-100% identity, 0.25-0.5 Å), helical fibres (0.4-0.7 Å) and a few natural outliers (Kelch-domain KLHL/Keap1 proteins, TmAFP) are the only cases close to directly copyable. I found no published per-family table, so the table below is my own measurement.

### Cited Findings

**Literature values**

- Chothia-Lesk relation between homologues: main-chain RMSD Δ(Å) = 0.40·e^(1.87H), where H is the fraction of mutated residues — [Chothia & Lesk 1986, EMBO J 5:823, doi:10.1002/j.1460-2075.1986.tb04288.x](https://pubmed.ncbi.nlm.nih.gov/3709526/)
- Ankyrin: "backbone RMSD values from repeat to repeat are typically well below 1Å", and sequence conservation between repeats "typically around 25 percent identity". Clathrin heavy chain and the pertactin and PelC beta-helices lack easily detected similarity between adjacent repeats. Family lengths: ANK 33, TPR 34-37, LRR 23-28, HEAT 41, ARM 42 — [Kloss, Courtemanche & Barrick 2008, Arch Biochem Biophys 469:83, doi:10.1016/j.abb.2007.08.034](https://pmc.ncbi.nlm.nih.gov/articles/PMC2474553/). This came through a summarising fetch tool, so check the wording before quoting. My measurement disagrees on the ankyrin RMSD (below).
- ARM copies in karyopherin (1EE4 chain A): average pairwise RMSD 1.18 Å. HEAT-like copies within them: 0.96 Å. LRR copies in 1H6U chain A: 0.53 Å — [Chakrabarty & Parekh 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8740836/). These are single-protein examples from a tool paper, not family averages.
- RepeatsDB-lite thresholds, derived from a similarity network, imply class-level spread. Library match: class III max RMSD 2.3 Å, min TM 0.35; class IV 2.8 Å, 0.4; class V 3.5 Å, 0.4. Intra-protein: class III 2 Å, 0.25; classes IV and V 4 Å, 0.28 — [Hirsh 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6031040/)
- Chain-free geometric description of coiled coils: over 95% of known coiled-coil structures lie within 1 Å Cα RMSD of a Crick-ideal backbone, and natural space is reduced at least 160-fold compared with geometrically feasible space — [Grigoryan & DeGrado 2011, JMB 405:1079, doi:10.1016/j.jmb.2010.08.058](https://pubmed.ncbi.nlm.nih.gov/20932976/). Parameterisation origins: [Crick 1953, Acta Cryst 6:689, doi:10.1107/S0365110X53001964](https://doi.org/10.1107/S0365110X53001964) and [Harbury et al. 1998, Science 282:1462, doi:10.1126/science.282.5393.1462](https://pubmed.ncbi.nlm.nih.gov/9822371/)
- Immunoglobulin tandems: consecutive homologous domains in large multidomain proteins "almost exclusively" have under 40% identity, and domains above about 70% coaggregate while those under 30-40% do not. Selection against neighbour identity is the proposed reason — [Wright et al. 2005, Nature 438:878, doi:10.1038/nature04195](https://pubmed.ncbi.nlm.nih.gov/16341018/). Björklund 2006 summarises Wright as finding neighbouring IG and fibronectin domains less alike than more distant ones — [Björklund 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1553488/). My table does not show that pattern in general: adjacent identity is equal to or above non-adjacent identity in most families, including beta-sandwich beads (14% vs 11%), with alpha beads and the Kelch-like set the exceptions. My sample is not designed to test the claim.
- Propellers span a continuum of median blade identity "from less than 20% up to 100%". Highly symmetric cases were filtered at above 60% (10,474 domains in 9,919 proteins), with single WD40-like examples at 83% and 85% — [Pereira & Lupas 2022, Front Mol Biosci 9:895496, doi:10.3389/fmolb.2022.895496](https://www.frontiersin.org/journals/molecular-biosciences/articles/10.3389/fmolb.2022.895496/full)
- Perfection and structure are anti-correlated. Only 9 of 20,800 non-redundant PDB sequences (0.04%) are natural proteins with perfect repeats; 80% of perfect-repeat PDB proteins are de novo designs; 97% of perfect homorepeats are predicted disordered, and only 6% of whole proteins with perfect repeats are well structured — [Jorda et al. 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2928880/)
- Collagen: repeating (X-Y-Gly)n, with supercoiled polyproline II chains, and a Gly-to-Ala substitution causing local untwisting — [Bella et al. 1994, Science 266:75, doi:10.1126/science.7695699](https://pubmed.ncbi.nlm.nih.gov/7695699/)
- Spider silk: L. hesperus MaSp1 is 3,129 aa and MaSp2 is 3,779 aa, each from one exon, with Gly plus Ala over 64%. Pairwise amino-acid differences among MaSp1 aggregate repeats average 1.9% (range 0-4.3%). MaSp2 ensembles reach 36% within a type, yet one 2,334-nt repeat varies at only six positions (over 99.7% identity) — [Ayoub et al. 2007, PLoS One 2:e514, doi:10.1371/journal.pone.0000514](https://pmc.ncbi.nlm.nih.gov/articles/PMC1885213/)
- Bombyx fibroin heavy chain is 5,263 aa — [UniProt P05790](https://rest.uniprot.org/uniprotkb/P05790?fields=length&format=tsv); gene organisation in [Zhou et al. 2000, NAR 28:2413, doi:10.1093/nar/28.12.2413](https://pmc.ncbi.nlm.nih.gov/articles/PMC102737/)
- Nebulin: 97% of mass is 185 copies of a roughly 35-residue module; the central 154 form 22 seven-module super-repeats — [Labeit & Kolmerer 1995, JMB 248:308, doi:10.1016/s0022-2836(95)80052-2](https://pubmed.ncbi.nlm.nih.gov/7739042/)
- Consensus designs: full-consensus armadillo constructs have internal repeats of "exactly the same sequence", yet comparison reveals real differences at M4, M5 and the C-cap, caused by C-cap long-range effects and crystal contacts. Chains in one crystal differ by 0.05-0.85 Å — [Reichen et al. 2016, Acta D 72:168, doi:10.1107/S2059798315023116](https://pmc.ncbi.nlm.nih.gov/articles/PMC4756613/)
- Designs versus their models: about 1 Å backbone heavy-atom RMSD (ank3 0.9, arm8 0.9, LRR_1440 1.1, rising to 1.6 Å with the N-cap) — [Parmeggiani et al. 2015, JMB 427:563, doi:10.1016/j.jmb.2014.11.005](https://pmc.ncbi.nlm.nih.gov/articles/PMC4303030/). Other design and consensus sources: [Kohl et al. 2003, PNAS 100:1700](https://pubmed.ncbi.nlm.nih.gov/12566564/), [Binz et al. 2003, JMB 332:489](https://pubmed.ncbi.nlm.nih.gov/12948497/), [Main et al. 2003, Structure 11:497](https://pubmed.ncbi.nlm.nih.gov/12737816/), [Parmeggiani et al. 2008, JMB 376:1282](https://pubmed.ncbi.nlm.nih.gov/18222472/)
- Search-snippet only, unconfirmed: Keap1-paper text giving galactose oxidase blades 0-34% identity and 0.58-2.33 Å Cα RMSD — [Li et al. 2004, JBC 279:54750, doi:10.1074/jbc.M410073200](https://pubmed.ncbi.nlm.nih.gov/15475350/). The publisher page returned 403. My 1GOF value (2.09 Å, 10%) is consistent with it.

**Own measurement: inter-unit similarity by family**

Method. Up to 40 reviewed PDB regions per family, drawn at random (seed 20261209) with one region per UniProt accession, using [RepeatsDB unit boundaries](https://repeatsdb.org/api/production/annotations?limit=1&skip=0) and [RCSB mmCIF Cα coordinates](https://files.rcsb.org/download/1N11.cif.gz). Each unit pair was aligned sequence-independently: best ungapped window, then four rounds of TM-align-style dynamic programming with Kabsch superposition. "Core RMSD" re-superposes only pairs within 4 Å. "Coverage" is core pairs divided by the shorter unit's length. Identity is over all aligned pairs. Each value is a median across regions of per-region medians, with quartiles in brackets. Collagen and coiled coil use fixed non-overlapping windows (9 and 14 residues), so their RMSDs compare windows rather than biological units. Negative controls apply the same windows to 15 non-repeat proteins.

| Family (RepeatsDB code) | Regions | Unit length | Adjacent core RMSD, Å (p25, p50, p75) | Coverage | Adjacent identity, % (p25, p50, p75) | Non-adjacent core RMSD, Å | Non-adjacent identity, % |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ankyrin (3.3.1.1) | 40 | 33 | 0.90, 1.08, 1.41 | 0.97 | 16, 22, 27 | 1.20 | 21 |
| TPR (3.3.2.1) | 40 | 35 | 0.88, 1.38, 1.59 | 0.94 | 10, 16, 20 | 1.24 | 13 |
| HEAT (3.3.2.2) | 22 | 39 | 1.84, 1.93, 2.05 | 0.86 | 8, 10, 13 | 2.01 | 10 |
| Armadillo (3.3.3.1) | 21 | 43 | 1.28, 1.51, 2.06 | 0.89 | 13, 19, 22 | 1.52 | 18 |
| LRR (3.2.1.1) | 40 | 24 | 0.92, 1.61, 1.99 | 0.96 | 16, 23, 30 | 1.96 | 20 |
| WD40 (4.4.1.1) | 40 | 44 | 1.30, 1.67, 1.89 | 0.92 | 12, 16, 19 | 1.64 | 13 |
| Kelch-like set (4.4.1.2, see note) | 12 | 47 | 0.70, 1.21, 1.49 | 0.99 | 12, 17, 41 | 1.34 | 22 |
| Beta-solenoid (3.1) | 40 | 20 | 1.41, 1.92, 2.14 | 0.90 | 8, 12, 15 | 2.04 | 10 |
| TIM barrel (4.1.1) | 40 | 27 | 1.96, 2.15, 2.31 | 0.75 | 5, 9, 12 | 2.19 | 8 |
| Trefoil (4.3) | 40 | 42.5 | 1.09, 1.33, 1.80 | 0.91 | 9, 18, 23 | 1.28 | 18 |
| Beta-sandwich beads, Ig/FN3-like (5.4) | 37 | 95 | 1.83, 1.96, 2.37 | 0.78 | 9, 14, 22 | 2.19 | 11 |
| Alpha/beta-sandwich beads (5.5) | 40 | 100 | 1.56, 1.96, 2.21 | 0.77 | 9, 14, 23 | 2.01 | 13 |
| Alpha beads (5.1) | 22 | 75 | 1.07, 1.30, 1.55 | 0.91 | 19, 24, 27 | 1.11 | 28 |
| Coiled coil, RepeatsDB units (2.2) | 13 | 18.5 | 0.32, 0.46, 0.64 | 1.00 | 6, 9, 12 | 0.41 | 7 |
| Coiled coil, 14-residue window | 7 | 14 | 0.28, 0.37, 0.38 | 1.00 | 14, 25, 29 | 0.49 | 14 |
| Collagen, 9-residue window | 5 | 9 | 0.36, 0.66, 0.75 | 1.00 | 78, 89, 89 | 0.35 | 100 |
| Designed DARPin/ANK (1MJ0, 2QYJ, 1SVX) | 3 | 33 | 0.40, 0.51, 0.51 | 1.00 | 29, 41, 41 | 0.50 | 38 |
| Designed ANK 4ANK (1N0R, manual 33-residue windows) | 1 | 33 | 0.34 | 1.00 | 100 | 0.55 | 100 |
| Designed TPR (1NA0) | 1 | 34 | 0.25 | 1.00 | 99 | 0.35 | 97 |
| Designed ARM (4DB6, 4DB8, 4DB9) | 3 | 42 | 0.31, 0.50, 0.50 | 1.00 | 82, 83, 83 | 0.48 | 82 |
| **Negative control**, 9-residue window | 15 | 9 | 2.10, 2.21, 2.32 | 0.78 | 0, 6, 11 | 2.22 | 0 |
| **Negative control**, 14-residue window | 15 | 14 | 2.13, 2.36, 2.44 | 0.57 | 0, 7, 8 | 2.20 | 7 |
| **Negative control**, 35-residue window | 10 | 35 | 1.25, 1.85, 2.33 | 0.16 | 8, 9, 9 | 2.42 | 6 |

How to read this table:

- Coverage is the key discriminator. Core RMSD alone cannot separate repeats from controls, because a 16% core from a control looks as tight as a real unit. At 35 residues, controls align 16% of residues while natural repeats align 75-99%.
- Note on the Kelch row: annotation rows coded 4.4.1.2 in the sample include Keap1 and KLHL-type six-blade proteins, but the current [classification tree](https://repeatsdb.org/api/production/classification) names 4.4.1.2 "RCC1" and 4.4.2.1 "KELCH". The annotation and tree codes disagree, so I did not confirm that all 12 are Kelch. The set is bimodal: 6SP1, 5CGJ, 4CH9, 2XN4 and 6TTK give 0.62-0.86 Å at 38-51% identity, while 1T2X, 2ZW9 and 2UVK give 1.5-2.3 Å at 7-12%.
- Identity from structure alignment has a nonzero floor (6-9% in controls), so 9-10% for TIM barrels and HEAT is close to background.

**Own measurement: named reference entries** (adjacent core RMSD Å / coverage / adjacent identity)

| Entry | Family | Units x length | Result |
| --- | --- | --- | --- |
| 1N11:A | Ankyrin-R D34 | 12 x 33 | 0.73 / 1.00 / 39% |
| 1BD8:A | p19INK4d ankyrin | 5 x 32 | 1.33 / 0.95 / 22% |
| 1W3B:A | OGT TPR | 11 x 34 | 0.72 / 1.00 / 34% |
| 1FCH:A | PEX5 TPR | 8 x 33.5 | 1.17 / 0.84 / 11% |
| 1B3U:A | PR65 HEAT | 15 x 39 | 1.54 / 0.97 / 20% |
| 1QBK:B | Karyopherin beta-2 | 18 x 42 | 1.83 / 0.84 / 12% |
| 3BCT:A | Beta-catenin ARM | 13 x 41 | 1.21 / 0.97 / 20% |
| 1IAL:A | Importin-alpha ARM | 9 x 43 | 1.74 / 0.92 / 18% |
| 2BNH:A | Ribonuclease inhibitor LRR | 16 x 28 | 1.40 / 0.96 / 21% |
| 1ZIW:A | TLR3 LRR | 25 x 25 | 1.88 / 1.00 / 21% |
| 1TBG:A | G-beta WD40 | 7 x 44 | 1.08 / 0.99 / 20% |
| 2H14:A | WDR5 WD40 | 7 x 42 | 1.06 / 0.93 / 33% |
| 1U6D:X | Keap1 Kelch | 6 x 47 | 0.64 / 1.00 / 38% |
| 1ZGK:A | Keap1 Kelch, 1.35 Å | 6 x 47.5 | 0.66 / 1.00 / 41% |
| 1GOF:A | Galactose oxidase | 10 x 51.5 | 2.09 / 0.51 / 10% |
| 1EZG:A | TmAFP beta-helix | 6 x 12 | 0.38 / 1.00 / 58% |
| 1M8N:A | CfAFP beta-helix | 7 x 16 | 1.77 / 1.00 / 10% |
| 1LXA:A | LpxA hexapeptide | 7 x 26 | 1.68 / 0.69 / 7% |
| 1DAB:A | Pertactin | 17 x 26 | 2.27 / 0.55 / 10% |
| 3B43:A | Titin I65-I70 Ig | 6 x 93.5 | 1.21 / 0.97 / 34% |
| 2NZI:A | Titin A168-A170 | 3 x 96 | 2.01 / 0.63 / 14% |
| 1FNF:A | Fibronectin FN3 7-10 | 4 x 90.5 | 1.28 / 0.92 / 24% |

- TmAFP's 12-residue loops being "almost identical in the backbone" comes from a search summary of [Liou et al. 2000, Nature 406:322, doi:10.1038/35018604](https://pubmed.ncbi.nlm.nih.gov/10917536/), which was paywalled; the 0.38 Å above is consistent with it.

**Superhelical geometry**

- Solenoid proteins "contain repeating structural units that form a continuous superhelix" — [Kobe & Kajava 2000, Trends Biochem Sci 25:509, doi:10.1016/s0968-0004(00)01667-4](https://pubmed.ncbi.nlm.nih.gov/11050437/). This 2000 paper is the general solenoid review. The LRR-specific review is [Kobe & Kajava 2001, Curr Opin Struct Biol 11:725, doi:10.1016/s0959-440x(01)00266-4](https://pubmed.ncbi.nlm.nih.gov/11751054/), which gives 20-29 residues per LRR.
- In LRRs, the quantity 2R·sin(φ/2), where R is arc radius and φ is rotation per repeat, is "highly conserved in all the LRR proteins regardless of a large variety of repeat number and the radius of the LRR arc" (14 structures) — [Enkhbayar et al. 2004, Proteins 54:394, doi:10.1002/prot.10605](https://pubmed.ncbi.nlm.nih.gov/14747988/). See also [Bella et al. 2008, Cell Mol Life Sci 65:2307, doi:10.1007/s00018-008-8019-0](https://pubmed.ncbi.nlm.nih.gov/18408889/).
- HELFIT values reported via search snippets, not read in context: small LRR proteoglycans have superhelix pitch 24.2-80.6 Å, 29.2-37.7 units per turn, radius 24.1-28.7 Å, rise per unit 0.97-2.10 Å — [PMC8642563](https://pmc.ncbi.nlm.nih.gov/articles/PMC8642563/)
- HEAT: PR65 has 15 repeats in a left-hand superhelix with rotation at three interfaces — [Groves et al. 1999, Cell 96:99, doi:10.1016/s0092-8674(00)80963-0](https://pubmed.ncbi.nlm.nih.gov/9989501/). Helical repeat families overall: [Groves & Barford 1999, COSB 9:383, doi:10.1016/s0959-440x(99)80052-9](https://pubmed.ncbi.nlm.nih.gov/10361086/). TPR superhelical twist varies: [Main et al. 2003](https://pubmed.ncbi.nlm.nih.gov/12737816/). Beta-solenoids: [Kajava & Steven 2006, Adv Protein Chem 73:55, doi:10.1016/S0065-3233(06)73003-0](https://pubmed.ncbi.nlm.nih.gov/17190611/). Curvature control: [Park et al. 2015, NSMB 22:167, doi:10.1038/nsmb.2938](https://pubmed.ncbi.nlm.nih.gov/25580576/).

### Inferences

- Structure exceeds sequence conservation by more than homology predicts. Chothia-Lesk gives about 1.7 Å at 22% identity, while my ankyrin median is 1.08 Å at about the same identity, and 1N11 reaches 0.73 Å at 39% (predicted about 1.2 Å). The comparison is approximate, since Chothia-Lesk used main-chain atoms in homologous proteins and I use core Cα atoms. Beta-solenoids, TIM barrels and HEAT at 9-12% lie close to the curve (about 2.1 Å).
- Coordinate gain is small for natural repeats. If a Cα is predicted by simple delta from the prior Cα (per-axis σ about 3.8/√3 Å) versus by a superposed unit (per-axis σ about RMSD/√3), the saving is about log2(3.8/RMSD) bits per coordinate under a Gaussian model: 0.9 bits at 2 Å, 1.9 at 1 Å, 2.9 at 0.5 Å, 3.9 at 0.25 Å. Against about 13 bits per coordinate at 0.001 Å precision, that is 7%, 15%, 22% and 30%.
- Transform overhead can consume much of that. A rigid transform costs about 110 bits by my estimate (six parameters at about 17-20 bits for 0.001 Å precision at a 15 Å lever arm). A 33-residue ankyrin at 1 Å saves about 191 bits, leaving about 80 bits net, or about 6% of the unit's Cα cost. A 24-residue beta-solenoid unit at 2 Å saves about 67 bits, a net loss. Predicting the next transform from superhelical regularity could shrink overhead, and the conserved LRR quantity above suggests this is plausible, but I have no measurement of how much.
- A good local-geometry predictor reduces the delta baseline, which would shrink all these gains further. So natural-repeat structural gains above 1 Å may vanish against a strong internal-coordinate coder. This should be tested, not assumed.
- Sequence gain is smaller still. A match-or-uniform-mismatch model gives about 4.07 bits per residue at 22% identity versus about 4.19 for typical amino-acid composition, an assumed round figure (about 0.1 bit, 3%). At 41% it gives about 3.5 bits. At 99% it gives about 0.12 bits. Substitution matrices and profiles would add some, unmeasured here. Natural structured repeats are therefore largely sequence-incompressible, while perfect or near-perfect repeats are the sequence-compressible cases, and Jorda 2010 shows these are mostly disordered and thus lacking stable coordinates.
- Best-case targets: silk (sequence only, no coordinates), nebulin-type super-repeats where higher-order copies may be closer than adjacent modules (Björklund's seven-domain expansion, not quantified here), and consensus designs. A compressor should still search all earlier units rather than only the previous one: non-adjacent RMSD and identity are close to adjacent values in every family, so the best reference is often not the neighbour.

### Gaps

- No published per-family table of unit RMSD and identity was found. Values in my table depend on a homemade aligner and on RepeatsDB unit phase. Treat differences under about 0.3 Å as noise, and rerun with TM-align or US-align before publication.
- The disagreement with Kloss et al. ("well below 1 Å" for ankyrin, mine 1.08 Å median across 40 proteins) is unresolved. It may reflect their selection of canonical high-quality ankyrins, since 1N11 alone gives 0.73 Å. Resolution, unit phase and the 4 Å cut also affect my number.
- Measurements are lacking for: spider silk and fibroin crystalline repeats in 3D (no atomic coordinates found: entries 3UA0, 3LR2, 2K3N and 2K3O cover non-repetitive or tubuliform domains), titin as a whole (only fragments, with no chain-wide unit statistics), mucin tandem repeats, and Class I.
- Sample sizes are small for designs (1-3 entries), collagen (5, short peptides), and Kelch-like (12). HEAT and ARM exhaust their pools at 22 and 21 unique accessions.

## How are units detected, and at what computational cost?

### Takeaway

Almost all sensitive detectors compare a chain against itself or an n-by-n matrix, so they are at least quadratic in chain length, and few papers state complexity. Published explicit statements are mainly from XSTREAM. For long chains, structural-alphabet k-mer seeding as in Foldseek is the clear route to near-linear candidate generation, followed by local verification.

### Cited Findings

**Complexity statements actually published**

- Newman & Cooper give the taxonomy: sequence self-alignment methods are Ω(n²), Smith-Waterman to detect repeats of all periods is Ω(n³), and seed extension is Ω(n), approximating O(n) depending on implementation. Measured XSTREAM runtime rose approximately linearly with length (R² > 0.99, DNA test) — [Newman & Cooper 2007, BMC Bioinformatics 8:382, doi:10.1186/1471-2105-8-382](https://pmc.ncbi.nlm.nih.gov/articles/PMC2233649/)
- CE-Symm and SymD 1.3 both took about 2 s per domain on a benchmark; SymD 1.5b about 4 s — [Myers-Turnbull 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4456030/). RepeatsDB-lite takes "some minutes" per chain — [Hirsh 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6031040/)
- Foldseek decreases computation by four to five orders of magnitude, with 86%, 88% and 133% of the sensitivity of Dali, TM-align and CE — [van Kempen et al. 2024, Nat Biotechnol 42:243, doi:10.1038/s41587-023-01773-0](https://pmc.ncbi.nlm.nih.gov/articles/PMC10869269/)

**Tools** (complexity column: "stated" means published; "inferred" is my reading of the method, not a claim from the paper)

| Tool | Reference | Input | Approach | Complexity |
| --- | --- | --- | --- | --- |
| Heringa & Argos | [Proteins 1993, doi:10.1002/prot.340170407](https://pubmed.ncbi.nlm.nih.gov/8108381/) | Sequence | Top non-overlapping local self-alignments, graph consistency, profile | Inferred ≥ n² |
| RADAR | [Heger & Holm 2000, Proteins 41:224, doi:10.1002/1097-0134(20001101)41:2<224::aid-prot70>3.0.co;2-z](https://pubmed.ncbi.nlm.nih.gov/10966575/) | Sequence | Repeat length from spacing of suboptimal self-alignment traces, border optimisation, iterative profiles | Inferred n² per trace |
| TRUST | [Szklarczyk & Heringa 2004, Bioinformatics 20 Suppl 1:i311, doi:10.1093/bioinformatics/bth911](https://pubmed.ncbi.nlm.nih.gov/15262814/) | Sequence | Suboptimal self-alignments plus transitivity | Inferred ≥ n² |
| HHrep | [Söding et al. 2006, NAR 34:W137, doi:10.1093/nar/gkl130](https://pmc.ncbi.nlm.nih.gov/articles/PMC1538828/) | Profile HMM | HMM self-comparison | Inferred n² |
| HHrepID | [Biegert & Söding 2008](https://pubmed.ncbi.nlm.nih.gov/18245125/) | Profile HMM | HMM-HMM self-comparison, probabilistic transitive merging. Needs an MSA first | Inferred n², plus MSA build |
| T-REKS | [Jorda & Kajava 2009, Bioinformatics 25:2632, doi:10.1093/bioinformatics/btp482](https://pubmed.ncbi.nlm.nih.gov/19671691/) | Sequence | k-means on lengths between identical short strings | Not read. Seed-based, so likely well below n² |
| XSTREAM | [Newman & Cooper 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2233649/) | Sequence | Seed extension plus gap-restricted DP | Stated Ω(n); measured about linear |
| TRF | [Benson 1999, NAR 27:573, doi:10.1093/nar/27.2.573](https://pmc.ncbi.nlm.nih.gov/articles/PMC148217/) | DNA | DNA tool. Method details not read this session | Not verified |
| Swelfe | [Abraham et al. 2008, Bioinformatics 24:1536, doi:10.1093/bioinformatics/btn234](https://pmc.ncbi.nlm.nih.gov/articles/PMC2718673/) | Sequence and structure | Internal repeats, Waterman-Vingron significance | Inferred n² |
| DAVROS | [Murray et al. 2004, Proteins 57:365, doi:10.1002/prot.20202](https://pubmed.ncbi.nlm.nih.gov/15340924/) | Structure | Signal processing on SAP score matrix. Detected 88.7% of LRR and 60% of TIM motifs | Inferred ≥ n² (full matrix) |
| SymD | [Kim et al. 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2894822/) | Structure | Aligns the structure to itself for all circular permutations | Inferred: n alignments, so at least n² and likely n³ |
| RAPHAEL | [Walsh et al. 2012, Bioinformatics 28:3257, doi:10.1093/bioinformatics/bts550](https://pubmed.ncbi.nlm.nih.gov/22962341/) | Structure | Geometric periodicity. 89.5% of solenoids and 97.2% of non-solenoids correct | Not stated in abstract |
| CE-Symm | [Myers-Turnbull 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4456030/); [Bliven 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6504099/) | Structure | CE self-alignment, default TM threshold 0.4. 2.0: TP 76%, FP 2.5%, repeat count right in 89%; found repeats in 69% of RepeatsDB reviewed entries | Inferred ≥ n² |
| ConSole | [Hrabe et al. 2014, BMC Bioinformatics 15:119, doi:10.1186/1471-2105-15-119](https://pmc.ncbi.nlm.nih.gov/articles/PMC4021314/) | Structure | Modularity of contact maps | Inferred n² map |
| TAPO | [Do Viet et al. 2015](https://pubmed.ncbi.nlm.nih.gov/26320412/) | Structure | Periodicity from coordinates, conformational alphabet strings, contact maps, SSE vectors, combined | Not read |
| ReUPred | [Hirsh 2016](https://pubmed.ncbi.nlm.nih.gov/26898549/) | Structure | Iterative search against a Structure Repeat Unit Library. 92% solenoid detection, 89% classification | Library-sized, not self-comparison |
| RepeatsDB-lite | [Hirsh 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6031040/) | Structure | Library-based, TM-score alignment | Minutes per chain |
| STRPsearch | [Mozaffari et al. 2024, Bioinformatics 40:btae690, doi:10.1093/bioinformatics/btae690](https://pmc.ncbi.nlm.nih.gov/articles/PMC11645253/) | Structure | Foldseek against a Tri-Unit Library, TM-align and TM-score profiles for units. Paper notes weaker beta-solenoid performance | Scales to 542,378 models per Clementel 2025 |
| PRIGSA2 | [Chakrabarty & Parekh 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8740836/) | Structure | Contact network (Cα within 7 Å), eigenvector-centrality profile, periodicity | Inferred at least contact-map cost |

- Library-based methods have a compressor-relevant limitation: "the accuracy of RepeatsDB-lite ... strongly depends on the quality of the unit library" — [Paladin 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778985/)

**Structural alphabets and Cα descriptors as seeds**

- 3Di is a 20-state alphabet describing for each residue the geometry with its spatially closest residue, using seven angles, a Cα distance and two sequence-distance features from six Cα coordinates. It has weaker dependence between consecutive letters and more even state frequencies than backbone alphabets. Foldseek then uses the MMseqs2 k-mer and ungapped prefilter, followed by Smith-Waterman on 3Di plus amino-acid scores — [van Kempen 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10869269/)
- Protein Blocks: 16 patterns of five consecutive Cα — [de Brevern et al. 2000, Proteins 41:271, doi:10.1002/1097-0134(20001115)41:3<271::aid-prot10>3.0.co;2-z](https://pubmed.ncbi.nlm.nih.gov/11025540/)
- Cα pseudobond angle and dihedral correlate strongly with fold and clearly define secondary structure — [Oldfield & Hubbard 1994, Proteins 18:324, doi:10.1002/prot.340180404](https://pubmed.ncbi.nlm.nih.gov/8208725/). Reduced representation origin: [Levitt 1976, JMB 104:59, doi:10.1016/0022-2836(76)90004-8](https://pubmed.ncbi.nlm.nih.gov/957439/)
- A related non-local vocabulary: about 600 tertiary motifs describe 50% of the PDB at sub-Angstrom resolution — [Mackenzie et al. 2016, PNAS 113:E7438, doi:10.1073/pnas.1607178113](https://pmc.ncbi.nlm.nih.gov/articles/PMC5127300/)

### Inferences

- Short chains tolerate n² (a 300-residue chain is 90,000 cells), but titin at 34,350 residues gives about 1.2 billion cells per full self-comparison, and SymD-style methods would be far worse. Since AFDB omits such chains, this matters mainly for sequence and for PDB assemblies, and for assemblies inter-chain matching by entity is trivial.
- A practical compressor design: seed with hashed local descriptors over Cα geometry (rounded pseudobond angle and dihedral, or a Protein Blocks 5-mer), vote on offsets to find period, and only then verify candidate unit pairs with Kabsch. Random seed collisions will be a problem in alpha-helical proteins, which is the same trap seen in my controls: helix fragments superpose well regardless of homology. 3Di's non-local letters are better suited to avoid this but depend on neighbours that a sequential decoder may not yet have, which matters if detection must be mirrored on decode. Transmitting the detected map as side information avoids that constraint.
- Encoder-only detection is what matters: decoding needs only unit offsets and transforms, so expensive detection does not slow decompression.

### Gaps

- Most papers state no asymptotic complexity, so the "inferred" entries are my reasoning and should not be cited as published. Published runtime scaling on long proteins was not found for any structural method.
- I could not confirm any benchmark of 3Di, Protein Blocks or Cα-torsion seeds specifically for self-repeat detection or for compression.
- Note that TM-align is itself an iterative dynamic programme, cited here as [Zhang & Skolnick 2005, NAR 33:2302, doi:10.1093/nar/gki524](https://pubmed.ncbi.nlm.nih.gov/15849316/), so TM-score-based unit mapping inherits per-pair quadratic cost.

## How much redundancy comes from identical chains and massive assemblies?

### Takeaway

Two thirds of PDB entries have multiple chains, and identical-chain redundancy is much larger and cleaner than within-chain repeats. About half of sampled cryo-EM homomers are near-exact coordinate copies (under 0.1 Å, with the lower quartile at about 0.001 Å, which is rounding level), while X-ray copies differ by about 0.5 Å. Crystal structures therefore get about 3 bits per coordinate from copying, and EM copies get nearly all of it.

### Cited Findings

**Live PDB statistics, RCSB search API, 2026-12-09** ([search endpoint](https://search.rcsb.org/rcsbsearch/v2/query), experimental entries, 264,432 total)

| Deposited chains | Entries | % of PDB |
| --- | --- | --- |
| ≥ 2 | 174,782 | 66.1 |
| ≥ 4 | 80,590 | 30.5 |
| ≥ 6 | 42,292 | 16.0 |
| ≥ 12 | 16,498 | 6.2 |
| ≥ 24 | 7,070 | 2.7 |
| ≥ 60 | 1,946 | 0.74 |
| ≥ 100 | 704 | 0.27 |
| ≥ 500 | 31 | 0.01 |
| ≥ 1,000 | 14 | 0.01 |

- Among 184,381 entries with exactly one polymer entity, a protein: 96,702 (52.4%) have ≥2 chains, 32,877 ≥4, 12,879 ≥6, 3,514 ≥12, 968 ≥24, 313 ≥60, 66 ≥100 — same endpoint. These counts are deposited chains, so they exclude copies generated only by crystallographic or point-group operators.
- This agrees with 54.6% homomeric among single-polypeptide structures in a non-redundant set — [Bergendahl & Marsh 2017, Sci Rep 7:4932, doi:10.1038/s41598-017-05084-8](https://pmc.ncbi.nlm.nih.gov/articles/PMC5504011/). They find C2 is 66.3% of homomers, D2 19.9%, higher-order cyclic 8.9%, closed symmetry 96.2%, helical 0.2%.
- "Between one-half and two-thirds of known structures are multimeric"; 46% are homo-oligomers in the full set, 60% non-redundant; 85% of complexes are symmetrical; 94% contain four chains or fewer — [Levy et al. 2006, PLoS Comput Biol 2:e155, doi:10.1371/journal.pcbi.0020155](https://pmc.ncbi.nlm.nih.gov/articles/PMC1636673/). Deposited-chain counts now look heavier: 16% of entries have six or more chains. That is not directly comparable with Levy's figure, which counts complexes rather than deposited chains.
- About 80% of complexes in the PDB with at least two chains have quaternary symmetry — [Myers-Turnbull 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4456030/) (cited there as unpublished). Over 50% of PDB structures had NCS relations in March 2011 — [Acta Cryst D 2012, PMC3322604](https://pmc.ncbi.nlm.nih.gov/articles/PMC3322604/) (from a search snippet; authors not confirmed).
- Selection pressures on symmetry and the forms of broken symmetry (quasisymmetry, pleomorphism, pseudosymmetry, mismatch), and "nearly all complexes show local asymmetry at the level of side chain conformation" — [Goodsell & Olson 2000, Annu Rev Biophys Biomol Struct 29:105, doi:10.1146/annurev.biophys.29.1.105](https://pubmed.ncbi.nlm.nih.gov/10940245/). Assembly and evolution: [Levy et al. 2008, Nature 453:1262](https://pubmed.ncbi.nlm.nih.gov/18563089/), [Marsh & Teichmann 2015, Annu Rev Biochem 84:551](https://pubmed.ncbi.nlm.nih.gov/25494300/), [Schweke et al. 2024, Cell 187:999](https://pubmed.ncbi.nlm.nih.gov/38325366/)

**Largest entries by deposited chains, live**

- 36ZA (Jumbo Bacteriophage Goslar): 2,888 chains, 29 entities, 11,167,649 atoms, 16 Å. Next: 9MJN (1,996), 7Y7A (1,792), 8QO0 and 8QO1 (1,668 each), 9FQR (1,574), 8CKB (1,445), then 3J3Q (1,356) — [RCSB](https://www.rcsb.org/structure/36ZA). **3J3Q is no longer the largest**, though it remains a very large single-entity homopolymer.
- 3J3Q: 216 hexamers plus 12 pentamers, 1,356 subunits. 3J3Y: 186 hexamers plus 12 pentamers, 1,176 subunits. RCSB: 2,440,800 and 2,116,800 atoms. All-atom MD-derived model, with average backbone RMSD between all 216 hexamers of 3.6 ± 0.5 Å in the CTD and 2.3 ± 0.4 Å in the NTD — [Zhao et al. 2013, Nature 497:643, doi:10.1038/nature12162](https://pmc.ncbi.nlm.nih.gov/articles/PMC3729984/)
- Other large classes confirmed at RCSB: axonemal 96-nm repeats (9FQR, 8GLV, 9E5C, 9Y6S, 8J07: 974-1,574 chains, 106-165 entities), and nuclear pore models (9AAV, 9A25, 8ZZC). Ribosomes have many unique chains rather than copies (4V6X: 89 chains, 87 entities; 6QZP: 81, 81), so they contribute little chain-copy redundancy except in two-copy crystals (4V88: 162 chains, 85 entities).

**Chain-to-chain RMSD**

- Non-crystallographically related model differences are "largely dependent on the resolution" and by some statistics vary "essentially linearly" with it, from several hundred X-ray structures — [Kleywegt 1996, Acta D 52:842, doi:10.1107/S0907444995016477](https://pubmed.ncbi.nlm.nih.gov/15299650/). Abstract only; numbers not read. See also [Kleywegt & Jones 1995, Structure 3:535](https://pubmed.ncbi.nlm.nih.gov/8590014/).
- 130,000 pairs of identical proteins, including NCS-related ones: backbone RMSD 0 to 1.2 Å for the majority — [Kufareva & Abagyan 2012, Methods Mol Biol 857:231, doi:10.1007/978-1-61779-588-6_10](https://pmc.ncbi.nlm.nih.gov/articles/PMC4321859/). Ensemble widths exceed structure determination error by at least an order of magnitude according to [Burra et al. 2009, PNAS 106:10505, doi:10.1073/pnas.0812152106](https://pubmed.ncbi.nlm.nih.gov/19553204/), so a real conformational floor exists.
- Examples: all chains of a designed armadillo at 0.28 Å; pairs 0.05 Å within and 0.85 Å across — [Reichen 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4756613/).

**Own measurement: chain-to-chain Cα RMSD in random single-entity homomers**

Method. Random sample (seed 20261209) from RCSB of entries with one protein entity, 2-24 chains, under 40,000 atoms. Up to 8 chains per entry; all pairs with at least 20 shared author residue numbers, superposed by Kabsch. Each entry contributes its median pair; the table gives the distribution across entries.

| Bin | Pool | Entries | p10 | p25 | Median Å | p75 | p90 | % < 0.1 Å | % < 0.5 Å | % < 1 Å | % > 2 Å |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| X-ray ≤1.5 Å | 8,789 | 48 | 0.22 | 0.33 | 0.57 | 0.96 | 1.16 | 0 | 44 | 83 | 4 |
| X-ray 1.5-2.0 | 31,821 | 47 | 0.16 | 0.29 | 0.49 | 0.75 | 1.38 | 4 | 51 | 81 | 4 |
| X-ray 2.0-2.5 | 27,327 | 50 | 0.24 | 0.31 | 0.54 | 0.81 | 1.65 | 2 | 44 | 84 | 8 |
| X-ray 2.5-3.0 | 13,140 | 50 | 0.08 | 0.27 | 0.44 | 0.74 | 1.43 | 14 | 52 | 84 | 6 |
| X-ray 3.0-4.0 | 3,971 | 50 | 0.16 | 0.37 | 0.51 | 1.18 | 4.29 | 6 | 44 | 70 | 16 |
| EM ≤3.0 | 3,470 | 50 | 0.001 | 0.001 | 0.10 | 0.35 | 1.22 | 50 | 78 | 88 | 8 |
| EM 3.0-4.0 | 4,370 | 49 | 0.000 | 0.001 | 0.04 | 1.07 | 6.48 | 53 | 71 | 73 | 14 |
| EM 4.0-8.0 | 866 | 50 | 0.001 | 0.001 | 0.008 | 1.36 | 4.13 | 50 | 56 | 70 | 22 |

Named entries, median pair (sampled chains): near-exact copies, 6QJH 0.000; 5O3L, 6CU7, 5OQV, 6SHS, 6JY0, 5WK5 about 0.001-0.002; 5O3T 0.006. Not exact: 2MXU 1.12; 5KK3 2.64; 2LMN 3.36 (all ssNMR); 3J3Q 4.08 and 3J3Y 4.22 (MD-derived). 2N0A gives 21.96 Å because it is full-length alpha-synuclein with long non-fibril termini in the model, so whole-chain RMSD is a poor metric there. Microtubule entries 3J6E, 3J6F, 3J6G, 6DPU and 3JAL gave 1.17-1.37 Å, but those are two- or three-entity entries and my script paired chains by residue number regardless of entity, so the values include alpha-versus-beta tubulin comparisons. They are not NCS measurements and should not be used.

**Restraints that force similarity**

- BUSTER's LSSR restrains distance differences under 5.5 Å between chains, using a function that plateaus so genuinely different parts are not distorted. A test control used superposition-based NCS restraints with σ 0.1 Å — [Smart et al. 2012, Acta D 68:368, doi:10.1107/S0907444911056058](https://pmc.ncbi.nlm.nih.gov/articles/PMC3322596/)
- Phenix's NCS finder default is 2 Å chain_max_rmsd with sequence similarity 0.85 — [Phenix docs](https://phenix-online.org/version_docs/dev-3990/reference/simple_ncs_from_pdb.html)

### Inferences

- Coordinate distribution for homomers is bimodal in EM: about half near-exact copies, likely from symmetry-constrained deposition, and the rest independent. Cases of about 0.001 Å are at PDB coordinate rounding, so a copy plus a transform is effectively lossless. A compressor should test for this first because the gain is about 13 bits per coordinate, against about 3 bits for typical X-ray NCS.
- At 0.5 Å chain-to-chain RMSD, transform overhead (about 110 bits per chain) is negligible since chains are long: a 300-residue chain saves about 2,600 Cα bits. So NCS is worth far more per chain than within-chain repeats.
- My X-ray bins show no resolution trend in median RMSD (0.44-0.57 Å from under 1.5 Å to 4 Å), which differs from Kleywegt's 1996 finding. Plausible reasons are that NCS restraints and shared refinement practice now hide the signal at low resolution, that my medians are dominated by true conformational differences, and that n is about 50 per bin. The p90 and over-2 Å tails do grow at low resolution. This difference needs a larger sample to be claimed.
- Scale matters: entries with 100 or more chains are only 0.27% of entries but are likely to carry a disproportionate share of atoms. An atom-weighted measure may look very different from an entry-weighted one, and I did not compute it.
- Whole-chain RMSD understates exploitable redundancy for hinge motions. A segment-wise transform would capture more, particularly for the X-ray tail and 2N0A-type chains.

### Gaps

- No PDB-wide published survey of NCS chain-to-chain RMSD versus resolution with current data was found. The literature value is Kleywegt 1996 (numbers unread) and Kufareva 2012 (mixed set).
- The share of EM entries using strict symmetry as a declared modelling choice was not determined. My "exact copy" evidence is geometric only.
- Primary sources for strict NCS constraints in refinement, as opposed to restraints, were not read. [Murshudov et al. 2011, REFMAC5, Acta D 67:355](https://pubmed.ncbi.nlm.nih.gov/21460454/) exists but I did not read it for this point.
- Atom-weighted redundancy across the archive was not computed.

## How large do proteins get, and what does AlphaFold DB cover?

### Takeaway

Titin at 34,350 aa is confirmed, and nebulin is 8,525 aa in current UniProt. AlphaFold DB's modelled range is 16-2,700 aa, and I confirmed via API that the giant proteins tested have no entry, so they cannot serve as AFDB test cases.

### Cited Findings

- Live UniProt lengths (reviewed entries): titin Q8WZ42 34,350; MUC16 Q8WXI7 14,507; SYNE1 Q8NF91 8,797; nebulin P20929 8,525; MUC19 Q7Z5P9 8,384; obscurin Q5VST9 7,968; dystonin Q03001 7,570; MUC5B Q9HC84 5,762; MUC2 Q02817 5,289; fibroin heavy chain P05790 5,263; MUC17 Q685J3 4,493 — [UniProt REST](https://rest.uniprot.org/uniprotkb/Q8WZ42?fields=accession,length&format=tsv)
- Nebulin's older literature value is a 773 kDa predicted peptide with 185 modules — [Labeit & Kolmerer 1995](https://pubmed.ncbi.nlm.nih.gov/7739042/). Titin overview: [Labeit & Kolmerer 1995, Science 270:293, doi:10.1126/science.270.5234.293](https://pubmed.ncbi.nlm.nih.gov/7569978/), [Tskhovrebova & Trinick 2003, Nat Rev Mol Cell Biol 4:679](https://pubmed.ncbi.nlm.nih.gov/14506471/). Ig super-motifs in I65-I70 (3B43): [von Castelmur et al. 2008, PNAS 105:1186, doi:10.1073/pnas.0707163105](https://pmc.ncbi.nlm.nih.gov/articles/PMC2234113/). I27 NMR (1TIT): [Improta et al. 1996, Structure 4:323](https://pubmed.ncbi.nlm.nih.gov/8805538/)
- AlphaFold human proteome: "upper length limit of 2,700 residues", attempted for 16-2,700 aa, and the ceiling "does not represent an absolute limit" but was chosen for run times — [Tunyasuvunakool et al. 2021, Nature 596:590, doi:10.1038/s41586-021-03828-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8387240/)
- AFDB: 16-2,700 aa "as well as 1400-residue fragments to cover longer human proteins" — [Varadi et al. 2022, NAR 50:D439, doi:10.1093/nar/gkab1061](https://pmc.ncbi.nlm.nih.gov/articles/PMC8728224/)
- Live test: API returns 404 for titin, nebulin, MUC16, MUC19, MUC2, MUC17, RYR1 (P21817), DYNC1H1 (Q14204), and others tested, and direct file requests for AF-Q8WZ42-F1 and AF-P20929-F1 return 404. UniProt's titin record has no AlphaFoldDB cross-reference but has 64 PDB cross-references — [AFDB API](https://alphafold.ebi.ac.uk/api/prediction/Q8WZ42), [UniProt](https://rest.uniprot.org/uniprotkb/Q8WZ42.json)

**Current AlphaFold DB access**

- Version: v6 on UniProt 2025_03, released 2025-10-21; 241,070,489 structures including 40,054 isoforms; coordinates for 175,082,297 unchanged entries carried over from v4 — [EBI release notes](https://www.ebi.ac.uk/pdbe/news/alphafold-database-release-notes), [CHANGELOG](https://ftp.ebi.ac.uk/pub/databases/alphafold/CHANGELOG.txt). See also [AFDB 2025 paper, NAR 54:D358, doi:10.1093/nar/gkaf1226](https://academic.oup.com/nar/article/54/D1/D358/8340156) and [Fleming et al. 2025, JMB 437:168967](https://pubmed.ncbi.nlm.nih.gov/40133787/).
- **File pattern: `https://alphafold.ebi.ac.uk/files/AF-{ACC}-F1-model_v6.cif`** (also `.bcif`, `.pdb`; PAE at `AF-{ACC}-F1-predicted_aligned_error_v6.json`). The API returns the real URLs in `cifUrl`, `bcifUrl`, `pdbUrl`, `paeDocUrl`, plus `latestVersion`: `https://alphafold.ebi.ac.uk/api/prediction/{ACC}`. Tested live on P02768.
- **Why your request failed. There are two separate causes.** `_v4` is simply gone (404 with a non-curl user agent). And the `/files/` path rejects curl's default user agent with 403 regardless of version, including v6. With a default curl agent I got 403; with `research-notes-client/1.0`, `python-requests/2.32` or `Mozilla/5.0`, v6 returned 200 (565,369 bytes). The API endpoint itself accepted default curl. I could not find documentation of this filter, so it may be deliberate. Using a descriptive agent for a few files seems reasonable, but for bulk work use the FTP or Globus routes instead of relying on it.
- Bulk: `https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/` holds `UP*_v6.tar` proteome tars. The root holds `accession_ids.csv` (8.1 GB; accession, first and last residue, AFDB id, latest version), `sequences.fasta` (110 GB), `diffs.ndjson.gz`, `download_metadata.json`, and Globus access — [FTP README](https://ftp.ebi.ac.uk/pub/databases/alphafold/README.txt)
- Guessed Google Cloud paths for v4 and v6 returned 403 anonymously. I did not find the current documented bucket path, so that route is untested rather than shown to be closed.
- API schema: renamed fields `entryId`→`modelEntityId`, `uniprotStart`→`sequenceStart`, `uniprotEnd`→`sequenceEnd`, `uniprotSequence`→`sequence`, `isReviewed`→`isUniProtReviewed`, `isReferenceProteome`→`isUniProtReferenceProteome`; `paeImageUrl` removed; sunset 25-06-2026 — [EBI breaking changes](https://www.ebi.ac.uk/pdbe/news/breaking-changes-afdb-predictions-api). As observed on 2026-12-09, old fields, including `entryId` and `paeImageUrl`, are still returned, but they are past their sunset, so new code should use the new names.
- P02768's API response also returned non-F1 records: isoforms `AF-P02768-2-F1`, `AF-P02768-3-F1` and a differently named `AF-0000000003692707` (version 1). Selecting `[0]` happened to give the canonical model here, but code should filter on accession and fragment id.

### Inferences

- A long-chain benchmark must come from PDB fragments or the user's own predictions. Titin is usable through 64 PDB cross-references (fragments), with 3B43 the longest I checked (570 aa).
- A random Swiss-Prot sample from AFDB is capped at 2,700 aa, so it will under-represent the longest tandem arrays.

### Gaps

- The FAQ returned no answers through my fetch tool, and I could not confirm whether the 1,400-residue human fragments described by Varadi 2022 still exist in the v6 tar. The API and direct URLs do not expose F1 for titin. Listing the tar (several GB) or `accession_ids.csv` (8.1 GB) would settle it.
- I checked only a handful of giants. The exact maximum modelled length was not determined.
- Nebulin's current 8,525 aa was not reconciled with the 1995 cDNA-based size. Isoform choice may explain it, but I did not check.

## How do you retrieve an unbiased RepeatsDB list today?

### Takeaway

The endpoint moved to `https://repeatsdb.org/api/production/annotations` and needs explicit `limit` (maximum 100) and `skip`. Paging it end to end works, and gave all 47,427 rows on 2026-12-09 in about 5 minutes.

### Cited Findings

- All from [live Swagger spec](https://repeatsdb.org/api/swagger-ui-init.js) and direct tests:
  - `GET /api/production/classification` returns the full tree.
  - `GET /api/production/annotations?limit=100&skip=N` returns `{count, items}`. A `limit` over 100 gives 400, "limit must not be greater than 100". Both parameters are required.
  - Filters: `chain.source` (`RCSB/PDB` 15,165 rows, `AlphaFoldDB` 32,262), `chain.structure` (case-insensitive), `chain.id`, `region.classes` (exact: `3.3.1.1` gives 284, `3.3` gives 6,333). Also `created.by`, `updated.by`, and date ranges. An unknown `reviewed=true` parameter is silently ignored, returning the full count.
  - `GET /api/production/annotations/source/pdb/structure/{id}/chain/{chain}?format=json` redirects (302) to `/annotations/{uuid}?format=json`. Use lowercase `pdb` and follow redirects. `RCSB%2FPDB` as source gave 404. `format=tsv` and `db` returned JSON in my test, and `fasta` redirected.
  - Row fields: `content.loci[]` with `type` (`region`, `unit`), `start`, `end`, `parent`, `class`; `content.chain.{structure,id,source}`; `content.reviewed`, `region_classes`, `features_uniprot`, `features_pfam`.
- The 2025 paper's Swagger URL `https://dev.repeatsdb.org/api/` returned 403 today — [Clementel 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701623/). Use `https://repeatsdb.org/api/`. Website paths such as `/download` and `/help` return the single-page app shell with HTTP 200, not data, so a 200 status is not proof of a file. I found no bulk download file.
- `curl "https://repeatsdb.org/api/production/annotations?limit=100&skip=0"` is a working minimal call.

**Data quality issues found**

- `reviewed` is not a clean manual-curation flag. Rows: AlphaFoldDB true 30,227, null 2,035; RCSB/PDB true 13,565, false 1,576, null 24. The paper describes AFDB entries as predicted, yet most are flagged true. PDB true+false equals the paper's 15,141 "reviewed", so `false` does not mean excluded either.
- `features_uniprot` is empty on all AlphaFoldDB rows; there the accession is `chain.structure`.
- Two (structure, chain) pairs are duplicated (47,427 rows, 47,425 unique).
- Region `class` can be blank or only partly specified (760 regions blank, for example 1PCL, and 3.3 without a clan on DARPins).
- Annotation and tree codes conflict: annotated 4.4.1.2 includes Kelch-like six-blade proteins, while the tree says RCC1.

### Inferences

- "Unbiased" needs defining. Paging gives a complete census of RepeatsDB, not an unbiased sample of repeat proteins. PDB rows are heavily redundant (15,165 chains for 8,974 entries and 4,149 UniProt accessions), and popular targets dominate. To stratify, take one row per UniProt accession per class, then sample with a fixed seed, which is what I did above. Accession deduplication removed most rows (for example ankyrin went from 284 chains to 61 accessions).
- Filtering by `region.classes` is exact, so subtree selection needs client-side prefix matching after a full download.

### Gaps

- No documented versioning or snapshot was found, so record the date and row count. There may be rate limits, though none appeared at 3 concurrent requests.

## Which real PDB IDs and UniProt accessions exemplify each class and family?

### Takeaway

Every ID below was checked against the RCSB GraphQL API on 2026-12-09 and cross-referenced to the RepeatsDB annotation table. At least 6 examples exist for all families except Class I, where none is truly suitable.

### Cited Findings

Title, method, resolution, chains and UniProt come from [RCSB data API](https://data.rcsb.org/graphql). The class column comes from the [RepeatsDB API](https://repeatsdb.org/api/production/annotations?limit=1&skip=0); "absent" means no RepeatsDB row, which does not imply no repeat. UniProt shows the first two accessions in an entry and is not necessarily the repeat chain for complexes.

**Class I candidates (crystalline aggregates; RepeatsDB has 0 entries, so these are analogies, not assignments)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1WFA | WINTER FLOUNDER ANTIFREEZE PROTEIN ISOFORM HPLC6 AT 4 DEGREES | X-ray / 1.7 | 2 | P04002 | absent |
| 1WFB | WINTER FLOUNDER ANTIFREEZE PROTEIN ISOFORM HPLC6 AT-180 DEGREE | X-ray / 1.5 | 2 | P04002 | absent |
| 2PNE | Crystal Structure of the Snow Flea Antifreeze Protein | X-ray / 0.98 | 1 | Q38PT6 | absent |
| 3BOI | Snow Flea Antifreeze Protein Racemate | X-ray / 1.0 | 2 | Q38PT6 | 3.1 |

**Class II collagen triple helix**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1CAG | CRYSTAL AND MOLECULAR STRUCTURE OF A COLLAGEN-LIKE PEPTIDE AT | X-ray / 1.85 | 3 | none listed | absent |
| 1CGD | HYDRATION STRUCTURE OF A COLLAGEN PEPTIDE | X-ray / 1.85 | 3 | none listed | absent |
| 1BKV | COLLAGEN | X-ray / 2.0 | 3 | none listed | absent |
| 1K6F | Crystal Structure of the Collagen Triple Helix Model [(Pro-Pro | X-ray / 1.3 | 6 | Q80BK4 | absent |
| 1V7H | Crystal Structures of Collagen Model Peptides with Pro-Hyp-Gly | X-ray / 1.25 | 3 | none listed | absent |
| 1V4F | Crystal structures of collagen model peptides with pro-hyp-gly | X-ray / 1.26 | 3 | none listed | absent |
| 1QSU | CRYSTAL STRUCTURE OF THE TRIPLE-HELICAL COLLAGEN-LIKE PEPTIDE, | X-ray / 1.75 | 3 | none listed | absent |
| 1ITT | Average Crystal Structure of (Pro-Pro-Gly)9 at 1.0 angstroms R | X-ray / 1.0 | 3 | none listed | absent |
| 1G9W | STRUCTURAL BASIS OF COLLAGEN STABILIZATION INDUCED BY PROLINE | X-ray / 1.3 | 3 | none listed | absent |
| 3HR2 | Low resolution, molecular envelope structure of type I collage | Fiber / 5.16 | 3 | P02466, P02454 | absent |
| 4GYX | The von Willebrand Factor A3 domain binding region of type III | X-ray / 1.49 | 3 | P02461 | 2.1 |

**Class II coiled coil**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 2ZTA | X-RAY STRUCTURE OF THE GCN4 LEUCINE ZIPPER, A TWO-STRANDED, PA | X-ray / 1.8 | 2 | P03069 | absent |
| 1GCL | GCN4 LEUCINE ZIPPER CORE MUTANT P-LI | X-ray / 2.1 | 4 | P03069 | absent |
| 1GK6 | Human vimentin coil 2B fragment linked to GCN4 leucine zipper | X-ray / 1.9 | 2 | P03069, P08670 | absent |
| 3TNU | Heterocomplex of coil 2B domains of human intermediate filamen | X-ray / 3.005 | 2 | P13647, P02533 | absent |
| 2B9C | Structure of tropomyosin's mid-region: bending and binding sit | X-ray / 2.3 | 2 | P04692 | absent |
| 1IC2 | DECIPHERING THE DESIGN OF THE TROPOMYOSIN MOLECULE | X-ray / 2.0 | 4 | P04268 | absent |
| 1C1G | CRYSTAL STRUCTURE OF TROPOMYOSIN AT 7 ANGSTROMS RESOLUTION IN | X-ray / 7.0 | 4 | P42639 | absent |
| 1AQ5 | HIGH-RESOLUTION SOLUTION NMR STRUCTURE OF THE TRIMERIC COILED- | NMR / n/a | 3 | P05099 | absent |
| 1AIK | HIV GP41 CORE STRUCTURE | X-ray / 2.0 | 2 | P04578 | absent |
| 1SFC | NEURONAL SYNAPTIC FUSION COMPLEX | X-ray / 2.4 | 12 | P60881, P32851 +1 more | absent |
| 1FOS | TWO HUMAN C-FOS:C-JUN:DNA COMPLEXES | X-ray / 3.05 | 8 | P05412, P01100 | absent |
| 1COS | CRYSTAL STRUCTURE OF A SYNTHETIC TRIPLE-STRANDED ALPHA-HELICAL | X-ray / 2.1 | 3 | none listed | absent |
| 2OCY | Complex of the guanine exchange factor Sec2p and the Rab GTPas | X-ray / 3.3 | 3 | P07560, P17065 | 2.2 |
| 2XQH | Crystal structure of an immunoglobulin-binding fragment of the | X-ray / 1.99 | 1 | Q9MCI8 | 2.2, 3.1 |

**Class III ankyrin**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1N11 | D34 REGION OF HUMAN ANKYRIN-R AND LINKER | X-ray / 2.7 | 1 | P16157 | 3.3.1.1 |
| 1BD8 | STRUCTURE OF CDK INHIBITOR P19INK4D | X-ray / 1.8 | 1 | P55273 | 3.3.1.1 |
| 1IKN | IKAPPABALPHA/NF-KAPPAB COMPLEX | X-ray / 2.3 | 3 | P25963, P25799 +1 more | 3.3.1.1 |
| 1AWC | MOUSE GABP ALPHA/BETA DOMAIN BOUND TO DNA | X-ray / 2.15 | 4 | Q00422, Q00420 | 3.3.1.1 |
| 1WDY | Crystal structure of ribonuclease | X-ray / 1.8 | 1 | Q05823 | 3.3.1.1 |
| 1OT8 | Structure of the Ankyrin Domain of the Drosophila Notch Recept | X-ray / 2.0 | 3 | P07207 | 3.3.1.1 |
| 1YCS | P53-53BP2 COMPLEX | X-ray / 2.2 | 2 | Q13625, P04637 | 3.3 |

**Class III consensus-designed (DARPin, CTPR, dArmRP)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1N0R | 4ANK: A designed ankyrin repeat protein with four identical co | X-ray / 1.5 | 1 | none listed | absent |
| 1MJ0 | SANK E3_5: an artificial Ankyrin repeat protein | X-ray / 2.031 | 1 | none listed | 3.3 |
| 2QYJ | Crystal structure of a designed full consensus ankyrin | X-ray / 2.05 | 1 | none listed | 3.3 |
| 1SVX | Crystal structure of a designed selected Ankyrin Repeat protei | X-ray / 2.24 | 2 | P0AEX9 | 3.3 |
| 1NA0 | Design of Stable alpha-Helical Arrays from an Idealized TPR Mo | X-ray / 1.6 | 2 | none listed | 3.3 |
| 4DB6 | Designed Armadillo repeat protein (YIIIM3AII) | X-ray / 1.8 | 1 | none listed | 3.3 |
| 4DB8 | Designed Armadillo-repeat Protein | X-ray / 2.5 | 4 | none listed | 3.3 |
| 4DB9 | Designed Armadillo repeat protein (YIIIM3AIII) | X-ray / 2.4 | 6 | none listed | 3.3 |
| 4DBA | Designed Armadillo repeat protein (YIIM3AII) | X-ray / 2.4 | 4 | none listed | absent |
| 5AEI | Designed Armadillo repeat protein YIIIM5AII in complex with pe | X-ray / 1.83 | 6 | none listed | absent |

**Class III TPR**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1A17 | TETRATRICOPEPTIDE REPEATS OF PROTEIN PHOSPHATASE 5 | X-ray / 2.45 | 1 | P53041 | 3.3 |
| 1ELR | Crystal structure of the TPR2A domain of HOP in complex with t | X-ray / 1.9 | 2 | P31948, Q9H2A1 | 3.3 |
| 1ELW | Crystal structure of the TPR1 domain of HOP in complex with a | X-ray / 1.6 | 4 | P31948 | 3.3 |
| 1FCH | CRYSTAL STRUCTURE OF THE PTS1 COMPLEXED TO THE TPR REGION OF H | X-ray / 2.2 | 4 | P50542 | 3.3.2.1 |
| 1W3B | The superhelical TPR domain of O-linked GlcNAc transferase rev | X-ray / 2.85 | 2 | O15294 | 3.3.2.1 |
| 1HH8 | The active N-terminal region of p67phox: Structure at 1.8 Angs | X-ray / 1.8 | 1 | P19878 | 3.3 |
| 1E96 | Structure of the Rac/p67phox complex | X-ray / 2.4 | 2 | P19878, P63000 | 3.3 |
| 2Q7F | Crystal structure of YrrB: a TPR protein with an unusual pepti | X-ray / 2.49 | 2 | O34452 | 3.3 |
| 1IHG | Bovine Cyclophilin 40, monoclinic form | X-ray / 1.8 | 1 | P26882 | 3.3 |

**Class III HEAT**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1B3U | CRYSTAL STRUCTURE OF CONSTANT REGULATORY DOMAIN OF HUMAN PP2A, | X-ray / 2.3 | 2 | P30153 | 3.3.2.2 |
| 1QGK | STRUCTURE OF IMPORTIN BETA BOUND TO THE IBB DOMAIN OF IMPORTIN | X-ray / 2.5 | 2 | P52292, Q14974 | 3.3.3.1 |
| 1IBR | COMPLEX OF RAN WITH IMPORTIN BETA | X-ray / 2.3 | 4 | Q14974, P62826 | 3.3.3.1 |
| 1QBK | STRUCTURE OF THE KARYOPHERIN BETA2-RAN GPPNHP NUCLEAR TRANSPOR | X-ray / 3.0 | 2 | P62826, Q92973 | 3.3.2.2 |
| 2BKU | Kap95p:RanGTP complex | X-ray / 2.7 | 4 | Q06142, P62825 | 3.3.2.2 |
| 1GCJ | N-TERMINAL FRAGMENT OF IMPORTIN-BETA | X-ray / 2.6 | 2 | P70168 | 3.3.2.2 |
| 1U6G | Crystal Structure of The Cand1-Cul1-Roc1 Complex | X-ray / 3.1 | 3 | Q86VP6, P62877 +1 more | 3.3 |
| 3GJX | Crystal Structure of the Nuclear Export Complex CRM1-Snurporti | X-ray / 2.5 | 6 | Q6P5F9, P62826 +1 more | 3.3 |

**Class III ARM**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 3BCT | THE ARMADILLO REPEAT REGION FROM MURINE BETA-CATENIN | X-ray / 2.1 | 1 | Q02248 | 3.3.3.1 |
| 2BCT | THE ARMADILLO REPEAT REGION FROM MURINE BETA-CATENIN | X-ray / 2.9 | 1 | Q02248 | 3.3.3.1 |
| 1BK5 | KARYOPHERIN ALPHA FROM SACCHAROMYCES CEREVISIAE | X-ray / 2.2 | 2 | Q02821 | 3.3.3.1 |
| 1IAL | IMPORTIN ALPHA, MOUSE | X-ray / 2.5 | 1 | P52293 | 3.3.3.1 |
| 1EJL | MOUSE IMPORTIN ALPHA-SV40 LARGE T ANTIGEN NLS PEPTIDE COMPLEX | X-ray / 2.8 | 3 | P52293, P03070 | 3.3.3.1 |
| 1JDH | CRYSTAL STRUCTURE OF BETA-CATENIN AND HTCF-4 | X-ray / 1.9 | 2 | Q9NQB0, P35222 | 3.3.3.1 |
| 1XM9 | Structure of the armadillo repeat domain of plakophilin 1 | X-ray / 2.8 | 1 | Q13835 | 3.3.3.1 |

**Class III LRR**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 2BNH | PORCINE RIBONUCLEASE INHIBITOR | X-ray / 2.3 | 1 | P10775 | 3.2.1.1 |
| 1DFJ | RIBONUCLEASE INHIBITOR COMPLEXED WITH RIBONUCLEASE A | X-ray / 2.5 | 2 | P61823, P10775 | 3.2.1.1 |
| 1A4Y | RIBONUCLEASE INHIBITOR-ANGIOGENIN COMPLEX | X-ray / 2.0 | 4 | P03950, P13489 | 3.2.1.1 |
| 1YRG | THE CRYSTAL STRUCTURE OF RNA1P: A NEW FOLD FOR A GTPASE-ACTIVA | X-ray / 2.66 | 2 | P41391 | 3.2 |
| 1ZIW | Human Toll-like Receptor 3 extracellular domain structure | X-ray / 2.1 | 1 | O15455 | 3.2.1.1 |
| 2Z7X | Crystal structure of the TLR1-TLR2 heterodimer induced by bind | X-ray / 2.1 | 3 | Q15399, O60603 | 3.2.1.1 |
| 3FXI | Crystal structure of the human TLR4-human MD-2-E.coli LPS Ra c | X-ray / 3.1 | 4 | Q9Y6Y9, O00206 | 3.2.1.1 |
| 1O6V | Internalin (INLA, Listeria monocytogenes) - functional domain, | X-ray / 1.5 | 2 | P0DJM0 | 3.2.1.1 |
| 1H6T | Internalin B: crystal structure of fused N-terminal domains. | X-ray / 1.6 | 1 | P0DQD2 | 3.2.1.1 |
| 1XKU | Crystal structure of the dimeric protein core of decorin, the | X-ray / 2.15 | 1 | P21793 | 3.2.1.1 |

**Class III beta-solenoid**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1LXA | UDP N-ACETYLGLUCOSAMINE ACYLTRANSFERASE | X-ray / 2.6 | 1 | P0A722 | 3.1.2.1 |
| 1THJ | CARBONIC ANHYDRASE FROM METHANOSARCINA | X-ray / 2.8 | 3 | P40881 | 3.1.2.1 |
| 2PEC | THE REFINED THREE-DIMENSIONAL STRUCTURE OF PECTATE LYASE C FRO | X-ray / 2.2 | 1 | P11073 | 3.1 |
| 1TSP | CRYSTAL STRUCTURE OF P22 TAILSPIKE PROTEIN: INTERDIGITATED SUB | X-ray / 2.0 | 1 | P12528 | 3.1 |
| 1TYU | STRUCTURE OF TAILSPIKE-PROTEIN | X-ray / 1.8 | 1 | P12528 | 3.1, 3.4.1 |
| 1EZG | CRYSTAL STRUCTURE OF ANTIFREEZE PROTEIN FROM THE BEETLE, TENEB | X-ray / 1.4 | 2 | O16119 | 3.1 |
| 1M8N | Choristoneura Fumiferana (Spruce Budworm) Antifreeze Protein I | X-ray / 2.45 | 4 | Q9GSA6 | 3.1 |
| 1DAB | The Structure of Bordetella Pertussis Virulence Factor P.69 Pe | X-ray / 2.5 | 1 | P14283 | 3.1 |
| 1RMG | RHAMNOGALACTURONASE A FROM ASPERGILLUS ACULEATUS | X-ray / 2.0 | 1 | Q00001 | 3.1 |
| 1PCL | UNUSUAL STRUCTURAL FEATURES IN THE PARALLEL BETA-HELIX IN PECT | X-ray / 2.2 | 1 | P04960 | ? |

**Class IV WD40 propeller**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1TBG | BETA-GAMMA DIMER OF THE HETEROTRIMERIC G-PROTEIN TRANSDUCIN | X-ray / 2.1 | 8 | P02698, P62871 | 4.4.1.1 |
| 1GOT | HETEROTRIMERIC COMPLEX OF A GT-ALPHA/GI-ALPHA CHIMERA AND THE | X-ray / 2.0 | 3 | P02698, P62871 +1 more | 4.4.1.1 |
| 1GP2 | G PROTEIN HETEROTRIMER GI_ALPHA_1 BETA_1 GAMMA_2 WITH GDP BOUN | X-ray / 2.3 | 3 | P63212, P62871 +1 more | 4.4.1.1 |
| 1ERJ | CRYSTAL STRUCTURE OF THE C-TERMINAL WD40 DOMAIN OF TUP1 | X-ray / 2.3 | 3 | P16649 | 4.4.1.1 |
| 2H14 | Crystal of WDR5 (apo-form) | X-ray / 1.48 | 1 | P61964 | 4.4.1.1 |
| 2H9M | WDR5 in complex with unmodified H3K4 peptide | X-ray / 1.9 | 4 | Q6P823, P61964 | 4.4.1.1 |
| 3EMH | Structural basis of WDR5-MLL interaction | X-ray / 1.37 | 2 | Q03164, P61964 | 4.4.1.1 |
| 1P22 | Structure of a beta-TrCP1-Skp1-beta-catenin complex: destructi | X-ray / 2.95 | 3 | P35222, P63208 +1 more | 4.4.1.1 |
| 1NEX | Crystal Structure of ScSkp1-ScCdc4-CPD peptide complex | X-ray / 2.7 | 6 | P07834, P52286 | 4.4.1.1 |
| 1VYH | PAF-AH Holoenzyme: Lis1/Alfa2 | X-ray / 3.4 | 20 | P68402, P63005 | 4.4.1.1 |

**Class IV Kelch propeller**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1U6D | Crystal structure of the Kelch domain of human Keap1 | X-ray / 1.85 | 1 | Q14145 | 4.4.1.2 |
| 1ZGK | 1.35 angstrom structure of the Kelch domain of Keap1 | X-ray / 1.35 | 1 | Q14145 | 4.4.1.2 |
| 1X2R | Structural basis for the defects of human lung cancer somatic | X-ray / 1.7 | 2 | Q60795, Q9Z2X8 | 4.4.1.2 |
| 2XN4 | Crystal structure of the kelch domain of human KLHL2 (Mayven) | X-ray / 1.99 | 2 | O95198 | 4.4.1.2 |
| 2VPJ | Crystal structure of the Kelch domain of human KLHL12 | X-ray / 1.85 | 1 | Q53G59 | 4.4.1.2 |
| 4CH9 | Crystal structure of the human KLHL3 Kelch domain in complex w | X-ray / 1.84 | 4 | Q96J92, Q9UH77 | 4.4.1.2 |
| 1GOF | NOVEL THIOETHER BOND REVEALED BY A 1.7 ANGSTROMS CRYSTAL STRUC | X-ray / 1.7 | 1 | P0CS93 | 4.4.1.2 |
| 1GOG | NOVEL THIOETHER BOND REVEALED BY A 1.7 ANGSTROMS CRYSTAL STRUC | X-ray / 1.9 | 1 | P0CS93 | 4.4.1.2 |
| 1K3I | Crystal Structure of the Precursor of Galactose Oxidase | X-ray / 1.4 | 1 | P0CS93 | 4.4.1.2 |

**Class IV other closed (TIM, beta-barrel, trefoil, alpha-barrel)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1TIM | STRUCTURE OF TRIOSE PHOSPHATE ISOMERASE FROM CHICKEN MUSCLE | X-ray / 2.5 | 2 | P00940 | 4.1.1.1 |
| 1A50 | CRYSTAL STRUCTURE OF WILD-TYPE TRYPTOPHAN SYNTHASE COMPLEXED W | X-ray / 2.3 | 2 | P0A2K1, P00929 | 4.1.1.4 |
| 1AG1 | MONOHYDROGEN PHOSPHATE BINDING TO TRYPANOSOMAL TRIOSEPHOSPHATE | X-ray / 2.36 | 2 | P04789 | 4.1.1.1 |
| 1EMA | GREEN FLUORESCENT PROTEIN FROM AEQUOREA VICTORIA | X-ray / 1.9 | 1 | P42212 | 4.2 |
| 1A18 | PHENANTHROLINE MODIFIED MURINE ADIPOCYTE LIPID BINDING PROTEIN | X-ray / 2.4 | 1 | P04117 | 4.2.1.2 |
| 1BAR | THREE-DIMENSIONAL STRUCTURES OF ACIDIC AND BASIC FIBROBLAST GR | X-ray / 2.7 | 2 | P03968 | 4.3.1 |
| 1WBC | CRYSTALLIZATION AND PRELIMINARY X-RAY STUDIES OF PSOPHOCARPIN | X-ray / 2.95 | 1 | P10822 | 4.3.1 |
| 1AVU | TRYPSIN INHIBITOR FROM SOYBEAN (STI) | X-ray / 2.3 | 1 | P01070 | 4.3.1 |
| 1C3D | X-RAY CRYSTAL STRUCTURE OF C3D: A C3 FRAGMENT AND LIGAND FOR C | X-ray / 1.8 | 1 | P01024 | 4.6.1 |
| 1DCE | CRYSTAL STRUCTURE OF RAB GERANYLGERANYLTRANSFERASE FROM RAT BR | X-ray / 2.0 | 4 | Q08603, Q08602 | 3.2, 3.3.2.1, 4.6.1 |

**Class V Ig/FN3 tandem and other beads**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 3B43 | I-band fragment I65-I70 from titin | X-ray / 3.3 | 1 | Q8WZ42 | 5.5 |
| 2NZI | Crystal structure of domains A168-A170 from titin | X-ray / 2.9 | 2 | Q8WZ42 | 5.4 |
| 1FNF | FRAGMENT OF HUMAN FIBRONECTIN ENCOMPASSING TYPE-III REPEATS 7 | X-ray / 2.0 | 1 | P02751 | 5.4 |
| 1CFB | CRYSTAL STRUCTURE OF TANDEM TYPE III FIBRONECTIN DOMAINS FROM | X-ray / 2.0 | 1 | P20241 | absent |
| 2RIK | I-band fragment I67-I69 from titin | X-ray / 1.6 | 1 | O97791 | absent |
| 2RJM | 3Ig structure of titin domains I67-I69 E-to-A mutated variant | X-ray / 2.0 | 1 | O97791 | absent |
| 2A38 | Crystal structure of the N-Terminus of titin | X-ray / 2.0 | 3 | Q8WZ42 | absent |
| 1YA5 | Crystal structure of the titin domains z1z2 in complex with te | X-ray / 2.445 | 3 | O15273, Q8WZ42 | absent |
| 3LCY | Titin Ig tandem domains A164-A165 | X-ray / 2.5 | 4 | Q8WZ42 | absent |
| 3LPW | Crystal structure of the FnIII-tandem A77-A78 from the A-band | X-ray / 1.65 | 2 | Q8WZ42 | absent |
| 2J8H | Structure of the immunoglobulin tandem repeat A168-A169 of tit | X-ray / 1.99 | 1 | Q8WZ42 | absent |
| 1CUN | CRYSTAL STRUCTURE OF REPEATS 16 AND 17 OF CHICKEN BRAIN ALPHA | X-ray / 2.0 | 3 | P07751 | absent |
| 1AVR | CRYSTAL AND MOLECULAR STRUCTURE OF HUMAN ANNEXIN V AFTER REFIN | X-ray / 2.3 | 1 | P08758 | 5.1.1.1 |
| 1FNH | CRYSTAL STRUCTURE OF HEPARIN AND INTEGRIN BINDING SEGMENT OF H | X-ray / 2.8 | 1 | P02751 | 5.4 |

**Single titin Ig/FN3 modules (no tandem, for comparison)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1TIT | TITIN, IG REPEAT 27, NMR, MINIMIZED AVERAGE STRUCTURE | NMR / n/a | 1 | Q8WZ42 | absent |
| 1WAA | IG27 protein domain | X-ray / 1.8 | 6 | Q8WZ42 | absent |
| 1BPV | TITIN MODULE A71 FROM HUMAN CARDIAC MUSCLE, NMR, 50 STRUCTURES | NMR / n/a | 1 | Q8WZ42 | absent |
| 1G1C | I1 DOMAIN FROM TITIN | X-ray / 2.1 | 2 | Q8WZ42 | absent |
| 1TNM | TERTIARY STRUCTURE OF AN IMMUNOGLOBULIN-LIKE DOMAIN FROM THE G | NMR / n/a | 1 | Q8WZ42 | absent |
| 1NCT | TITIN MODULE M5, N-TERMINALLY EXTENDED, NMR | NMR / n/a | 1 | Q8WZ42 | absent |
| 1TEN | STRUCTURE OF A FIBRONECTIN TYPE III DOMAIN FROM TENASCIN PHASE | X-ray / 1.8 | 1 | P24821 | absent |
| 1TTF | THE THREE-DIMENSIONAL STRUCTURE OF THE TENTH TYPE III MODULE O | NMR / n/a | 1 | P02751 | absent |

**Amyloid and fibril**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 2BEG | 3D Structure of Alzheimer's Abeta(1-42) fibrils | NMR / n/a | 5 | P05067 | absent |
| 2LMN | Structural Model for a 40-Residue Beta-Amyloid Fibril with Two | ssNMR / n/a | 12 | P05067 | absent |
| 2MXU | 42-Residue Beta Amyloid Fibril | ssNMR / n/a | 12 | P05067 | absent |
| 5OQV | Near-atomic resolution fibril structure of complete amyloid-be | EM / 4.0 | 9 | P05067 | absent |
| 5KK3 | Atomic Resolution Structure of Monomorphic AB42 Amyloid Fibril | ssNMR / n/a | 18 | P05067 | absent |
| 2N0A | Atomic-resolution structure of alpha-synuclein fibrils | ssNMR / n/a | 10 | P37840 | absent |
| 6CU7 | Alpha Synuclein fibril formed by full length protein - Rod Pol | EM / 3.5 | 10 | P37840 | absent |
| 5O3L | Paired helical filament in Alzheimer's disease brain | EM / 3.4 | 10 | P10636 | absent |
| 5O3T | Straight filament in Alzheimer's disease brain | EM / 3.4 | 10 | P10636 | absent |
| 6QJH | Cryo-EM structure of heparin-induced 2N4R tau snake filaments | EM / 3.3 | 3 | P10636 | absent |
| 6SHS | Abeta fibril (Morphology I) | EM / 4.4 | 12 | P05067 | absent |
| 1YJP | Structure of GNNQQNY from yeast prion Sup35 | X-ray / 1.8 | 1 | P05453 | absent |
| 2RNM | Structure of The HET-s(218-289) prion in its amyloid form obta | NMR / n/a | 5 | Q03689 | absent |

**Capsid**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 3J3Q | Atomic-level structure of the entire HIV-1 capsid | EM / n/a | 1356 | Q79791 | absent |
| 3J3Y | Atomic-level structure of the entire HIV-1 capsid (186 hexamer | EM / n/a | 1176 | Q79791 | absent |
| 4XFX | Structure of the native full-length HIV-1 capsid protein | X-ray / 2.43 | 1 | P12493 | absent |
| 2BUK | SATELLITE TOBACCO NECROSIS VIRUS | X-ray / 2.45 | 1 | P03606 | absent |
| 2MS2 | THE REFINED STRUCTURE OF BACTERIOPHAGE MS2 AT 2.8 ANGSTROMS RE | X-ray / 2.8 | 3 | P03612 | absent |
| 1CWP | STRUCTURES OF THE NATIVE AND SWOLLEN FORMS OF COWPEA CHLOROTIC | X-ray / 3.2 | 6 | P03601 | absent |
| 2TBV | STRUCTURE OF TOMATO BUSHY STUNT VIRUS. V. COAT PROTEIN SEQUENC | X-ray / 2.9 | 3 | P11795 | absent |
| 4RHV | THE USE OF MOLECULAR-REPLACEMENT PHASES FOR THE REFINEMENT OF | X-ray / 3.0 | 4 | P03303 | absent |
| 1OHF | The refined structure of Nudaurelia capensis omega virus | X-ray / 2.8 | 8 | Q4TVS9, Q4TVT6 | absent |

**Microtubule, flagellar filament, ribosome**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 3J6E | Energy minimized average structure of Microtubules stabilized | EM / 4.7 | 18 | P02554, P02550 | absent |
| 3J6F | Minimized average structure of GDP-bound dynamic microtubules | EM / 4.9 | 18 | P02554, P02550 | absent |
| 3J6G | Minimized average structure of microtubules stabilized by taxo | EM / 5.5 | 18 | P02550, P02554 | absent |
| 6DPU | Undecorated GMPCPP microtubule | EM / 3.1 | 12 | P02554, Q2XVP4 | absent |
| 3JAL | Cryo-EM structure of GMPCPP-microtubule co-polymerized with EB | EM / 3.5 | 14 | Q9UPY8, P02554 +1 more | absent |
| 3JAS | Cryo-EM structure of dynamic GDP-microtubule (14 protofilament | EM / 3.5 | 12 | P02554, Q2XVP4 | absent |
| 1UCU | R-type straight flagellar filament made of full-length flagell | EM / 4.0 | 1 | P06179 | absent |
| 3A5X | L-type straight flagellar filament made of full-length flagell | EM / 4.0 | 1 | P06179 | absent |
| 5WK5 | Cryo-EM structure of P. aeruginosa flagellar filaments A443V | EM / 4.2 | 41 | P72151 | absent |
| 6JY0 | CryoEM structure of S.typhimurium R-type straight flagellar fi | EM / 3.56 | 22 | Q549S3 | absent |
| 4V9F | The re-refined crystal structure of the Haloarcula marismortui | X-ray / 2.404 | 34 | P15825, P12743 +28 more | absent |
| 4V6X | Structure of the human 80S ribosome | EM / 5.0 | 89 | P62273, P05387 +80 more | absent |
| 6QZP | High-resolution cryo-EM structure of the human 80S ribosome | EM / 2.9 | 81 | P18124, P62979 +74 more | absent |
| 4UG0 | STRUCTURE OF THE HUMAN 80S RIBOSOME | EM / 3.6 | 81 | P84098, P62701 +73 more | absent |
| 4V88 | The structure of the eukaryotic ribosome at 3.0 A resolution. | X-ray / 3.0 | 162 | P26786, P05317 +74 more | absent |
| 4Y4O | Crystal structure of the Thermus thermophilus 70S ribosome wit | X-ray / 2.3 | 106 | P60488, Q5SLQ1 +48 more | absent |

**Largest entries by deposited chains (RCSB sort, 2026-12-09)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 36ZA | Jumbo Bacteriophage Goslar | EM / 16.0 | 2888 | A0A482GDI8, A0A482GE41 +26 more | absent |
| 9MJN | Near complete virion structure of bacteriophage PhiTE | EM / 12.7 | 1996 | K9L3Y0, K9L551 +16 more | absent |
| 7Y7A | In situ double-PBS-PSII-PSI-LHCs megacomplex from Porphyridium | EM / 4.3 | 1792 | A0A5J4YX19, A0A343KP28 +73 more | absent |
| 8QO0 | Asymmetric structure of the Borrelia bacteriophage BB1 procaps | EM / 10.62 | 1668 | Q9R3U6, Q9R2Q0 +4 more | absent |
| 8QO1 | Asymmetric structure of the Borrelia bacteriophage BB1 procaps | EM / 9.76 | 1668 | Q9R3U6, Q9R2Q0 +4 more | absent |
| 9FQR | 96-nm repeat of axonemal doublet microtubules from bovine sper | EM / 5.0 | 1574 | Q2T9M0, F6S0F4 +163 more | absent |
| 8CKB | Asymmetric reconstruction of the crAss001 virion | EM / 4.39 | 1445 | A0A385DVS7, A0A385DVL5 +13 more | absent |
| 3J3Q | Atomic-level structure of the entire HIV-1 capsid | EM / n/a | 1356 | Q79791 | absent |
| 8GLV | 96-nm repeat unit of doublet microtubules from Chlamydomonas r | EM / 3.1 | 1177 | P09204, A8IU92 +123 more | absent |
| 3J3Y | Atomic-level structure of the entire HIV-1 capsid (186 hexamer | EM / n/a | 1176 | Q79791 | absent |
| 9E5C | Cryo-EM structure of 96 nm repeat of microtubule doublet from | EM / 3.2 | 1166 | Q387A9, Q57ZX1 +152 more | absent |
| 9AAV | Integrative structure of the human nuclear pore complex nuclea | ? / n/a | 1080 | Q9BTX1, Q8NFH5 +37 more | absent |
| 9Y6S | 96-nm repeat of the Leishmania tarentolae doublet microtubule | EM / 3.7 | 1067 | A0A640KB30, A0A640KF93 +159 more | absent |
| 8J07 | 96nm repeat of human respiratory doublet microtubule and assoc | EM / 4.1 | 974 | O95995, Q96MC2 +101 more | absent |

**Negative controls (non-repeat globular; absent from RepeatsDB)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1UBQ | STRUCTURE OF UBIQUITIN REFINED AT 1.8 ANGSTROMS RESOLUTION | X-ray / 1.8 | 1 | P0CG48 | absent |
| 1CRN | WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION. | X-ray / 1.5 | 1 | P01542 | absent |
| 2LZM | STRUCTURE OF BACTERIOPHAGE T4 LYSOZYME REFINED AT 1.7 ANGSTROM | X-ray / 1.7 | 1 | P00720 | absent |
| 1LYZ | Real-space refinement of the structure of hen egg-white lysozy | X-ray / 2.0 | 1 | P00698 | absent |
| 1MBN | The stereochemistry of the protein myoglobin | X-ray / 2.0 | 1 | P02185 | absent |
| 5PTI | STRUCTURE OF BOVINE PANCREATIC TRYPSIN INHIBITOR. RESULTS OF J | X-ray / 1.0 | 1 | P00974 | absent |
| 7RSA | STRUCTURE OF PHOSPHATE-FREE RIBONUCLEASE A REFINED AT 1.26 ANG | X-ray / 1.26 | 1 | P61823 | absent |
| 2CI2 | CRYSTAL AND MOLECULAR STRUCTURE OF THE SERINE PROTEINASE INHIB | X-ray / 2.0 | 1 | P01053 | absent |
| 1STN | THE CRYSTAL STRUCTURE OF STAPHYLOCOCCAL NUCLEASE REFINED AT 1. | X-ray / 1.7 | 1 | P00644 | absent |
| 2RN2 | STRUCTURAL DETAILS OF RIBONUCLEASE H FROM ESCHERICHIA COLI AS | X-ray / 1.48 | 1 | P0A7Y4 | absent |
| 1PGA | TWO CRYSTAL STRUCTURES OF THE B1 IMMUNOGLOBULIN-BINDING DOMAIN | X-ray / 2.07 | 1 | P06654 | absent |
| 2GB1 | A NOVEL, HIGHLY STABLE FOLD OF THE IMMUNOGLOBULIN BINDING DOMA | NMR / n/a | 1 | P06654 | absent |
| 1BTA | THREE-DIMENSIONAL SOLUTION STRUCTURE AND 13C ASSIGNMENTS OF BA | NMR / n/a | 1 | P11540 | absent |
| 1A2P | BARNASE WILDTYPE STRUCTURE AT 1.5 ANGSTROMS RESOLUTION | X-ray / 1.5 | 3 | P00648 | absent |
| 1AKE | STRUCTURE OF THE COMPLEX BETWEEN ADENYLATE KINASE FROM ESCHERI | X-ray / 2.0 | 2 | P69441 | absent |
| 1HRC | HIGH-RESOLUTION THREE-DIMENSIONAL STRUCTURE OF HORSE HEART CYT | X-ray / 1.9 | 1 | P00004 | absent |
| 4HHB | THE CRYSTAL STRUCTURE OF HUMAN DEOXYHAEMOGLOBIN AT 1.74 ANGSTR | X-ray / 1.74 | 4 | P69905, P68871 | absent |

**Silk-related (no entry covers the crystalline repeats)**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 3UA0 | N-Terminal Domain of Bombyx mori Fibroin Mediates the Assembly | X-ray / 3.0 | 2 | P05790 | absent |
| 3LR2 | Self-assembly of spider silk proteins is controlled by a pH-se | X-ray / 1.7 | 2 | Q05H60 | absent |
| 2K3N | Solution structure of the type 1 repetitive domain (TUSP1-RP1) | NMR / n/a | 1 | Q1I128 | absent |
| 2K3O | Solution structure of the type 2 repetitive domain (TUSP1-RP2) | NMR / n/a | 1 | Q1I128 | absent |

**Rejected controls, kept to warn**

| PDB | Title (RCSB, truncated) | Method / res (Å) | Chains | UniProt | RepeatsDB class |
| --- | --- | --- | --- | --- | --- |
| 1EMA | GREEN FLUORESCENT PROTEIN FROM AEQUOREA VICTORIA | X-ray / 1.9 | 1 | P42212 | 4.2 |
| 1TIM | STRUCTURE OF TRIOSE PHOSPHATE ISOMERASE FROM CHICKEN MUSCLE | X-ray / 2.5 | 2 | P00940 | 4.1.1.1 |
| 1AO6 | CRYSTAL STRUCTURE OF HUMAN SERUM ALBUMIN | X-ray / 2.5 | 2 | P02768 | absent |

**Other corrections and warnings about these lists**

- 1EMA (GFP), 1TIM (triosephosphate isomerase) and 1AO6 (albumin) are poor negative controls even though they are common "globular" picks. GFP and TPI are annotated in RepeatsDB (4.2 and 4.1.1.1). Albumin is absent from RepeatsDB, but it comprises domains I, II and III with internal homology that I recall from the general literature and only partly confirmed from the abstract of [Sugio et al. 1999, Protein Eng 12:439, doi:10.1093/protein/12.6.439](https://pubmed.ncbi.nlm.nih.gov/10388840/). Since P02768 was the AFDB test case, do not use it as a control.
- Several controls are multi-chain, so they carry NCS redundancy and need single-chain extraction: 4HHB has four chains in two entities, 1AKE two chains, 1A2P three.
- 1SLK was a candidate silk entry that does not exist at RCSB and was dropped. 2KJN, 1U5F, 1HYI, 1UAK, 1VIM, 8KIA and 1BG1 were also checked and are unrelated to this purpose, so they were dropped.
- 2RIK and 2RJM map to O97791, not Q8WZ42, in RCSB. Check organism before using them as "human titin".
- 1C1G is 7 Å and 3HR2 is 5.16 Å fibre data; 2BEG, 2RNM and 1TIT are NMR ensembles. Their coordinates' effective precision differs, so they should not be mixed with high-resolution entries when measuring residuals.
- Single-chain deposited entries of symmetric assemblies (1UCU, 3A5X, 1YJP, 2BUK and others) store one asymmetric unit, so whole-object redundancy is invisible unless assemblies are generated.

### Inferences

- A balanced benchmark should stratify on class, method and resolution, and should keep designs separate: their RMSD is 3-4 times lower than natural repeats and would inflate reported gains if pooled.
- Negative controls should be screened with the same detector being tested, since absence from RepeatsDB is only weak evidence. Even small controls yield tight core fragments (1.85-2.36 Å at low coverage).

### Gaps

- **Class I has no suitable examples.** RepeatsDB holds zero class 1 regions. The listed candidates are analogies only: 1WFA and 1WFB are alanine-rich helical antifreeze, 2PNE and 3BOI are glycine-rich snow flea antifreeze. No crystalline poly-Ala or poly-Gly silk-repeat atomic model was found, so fewer than 6 are given.
- RepeatsDB's 2.1 collagen topology holds 3 regions from a single entry (4GYX), so the collagen peptides listed are by title, not RepeatsDB assignment. Similarly coiled-coil and amyloid entries mostly say "absent", and classification for those comes from title and literature.
- Amyloid fibrils and capsids have no RepeatsDB class among those checked. In them the "repeat" is the chain, so they belong to the assembly question, not the tandem one.

## Which citations were verified, and how far?

### Takeaway

Every citation in these notes resolved to a real PubMed, PMC, Crossref or publisher record in this session. Depth varies: treat level C claims as existence-only and level D as requiring a check.

### Cited Findings

- **Level A, full text retrieved and searched** (PMC XML via [NCBI E-utilities](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi)): Clementel 2025; Paladin 2017, 2021; Hirsh 2018; Di Domenico 2014; Björklund 2006; Myers-Turnbull 2014; Bliven 2019; Kim 2010; Newman & Cooper 2007; Hrabe 2014 (no complexity statement found); van Kempen 2024; Levy 2006; Mozaffari 2024; Zhao 2013; Ayoub 2007; Smart 2012; Bergendahl & Marsh 2017; Reichen 2016; Jorda 2010; Delucchi 2020; Parmeggiani 2015; Pellegrini 2015; Tunyasuvunakool 2021; Varadi 2022; Abraham 2008 (short note).
- **Level B, read through a summarising fetch tool, so re-check exact wording**: Kloss 2008; Chakrabarty & Parekh 2022; Kufareva & Abagyan 2012; Pereira & Lupas 2022; AFDB 2025; EBI release notes and breaking-change pages.
- **Level C, abstract or record only**: Kajava 2012; Kajava 2001; Andrade 2001 (both); Marcotte 1999; Chothia & Lesk 1986; Kobe & Kajava 2000, 2001; Heringa & Argos 1993; Heger & Holm 2000; Szklarczyk & Heringa 2004; Biegert & Söding 2008; Jorda & Kajava 2009; Murray 2004; Walsh 2012; Do Viet 2015; Hirsh 2016; de Brevern 2000; Oldfield & Hubbard 1994; Kleywegt 1996; Burra 2009; Goodsell & Olson 2000; Grigoryan & DeGrado 2011; Harbury 1998; Wright 2005; Enkhbayar 2004; Bella 2008; Bella 1994; Groves 1999; Kohl 2003; Main 2003; Parmeggiani 2008; Labeit & Kolmerer 1995 (both); Improta 1996; von Castelmur 2008; Schaper 2014; Monzon 2023; Mackenzie 2016.
- **Level C, existence only with no abstract or content read**: Levitt 1976 (PubMed has no abstract), Kleywegt & Jones 1995, Crick 1953 (Crossref, [doi:10.1107/S0365110X53001964](https://doi.org/10.1107/S0365110X53001964)), Benson 1999, Binz 2003, Park 2015, Levy 2008, Marsh & Teichmann 2015, Schweke 2024, Tskhovrebova & Trinick 2003, Zhang & Skolnick 2005, Söding 2006, Murshudov 2011, Fleming 2025, Zhou 2000 (text beyond one sentence not reviewed).
- **Level D, search snippets only, not independently opened**: galactose oxidase blade values attributed to Li 2004 (publisher returned 403); Liou 2000 "almost identical" wording; [PMC8642563](https://pmc.ncbi.nlm.nih.gov/articles/PMC8642563/) LRR helical values; [PMC3322604](https://pmc.ncbi.nlm.nih.gov/articles/PMC3322604/) NCS prevalence; Phenix `simple_ncs_from_pdb` defaults.
- Corrections to the citations as given in the brief:
  - Kobe & Kajava **2000** is the general solenoid review in TIBS, not an LRR paper. The LRR review is **2001** in COSB.
  - PubMed dates Di Domenico to 2014, while Pellegrini's survey cites it as 2013.
  - Marcotte is 1999, and Pellegrini's survey cites "Marcotte 1998" (a discrepancy in that survey).
  - Crick's Acta Cryst parameterisation paper is 1953; the short Nature piece is [1952, 170:882](https://pubmed.ncbi.nlm.nih.gov/13013241/).
  - Wright 2005's real title is "The importance of sequence diversity in the aggregation and evolution of proteins."

### Inferences

- For anything going into a final report at face value, Level A claims can be used directly. Level B and C numbers quoted above came from the text or abstract as stated. Inferred complexity entries and all "own measurement" entries should be labelled as such.

### Gaps

- Not reachable or not attempted in full: Kobe & Kajava 2000 full text, Kajava 2012 full text, Kleywegt 1996 numbers, Kohl 2003 RMSD figures (the PMC XML had front matter only), Main 2005 (likewise), and Brunette 2015 and Doyle 2015, which were confirmed to exist ([Brunette, Nature 528:580](https://pubmed.ncbi.nlm.nih.gov/26675729/); [Doyle, Nature 528:585](https://pubmed.ncbi.nlm.nih.gov/26675735/)) but whose RMSD values I did not extract.
- Measurement scripts and raw output are in the session scratchpad and will not persist: `/private/tmp/claude-502/-Users-spencerrjenkins-Documents-dataannotation-byop/3b177abd-ccb2-4356-a599-7d8f834b5c77/scratchpad/scripts/`, `/private/tmp/claude-502/-Users-spencerrjenkins-Documents-dataannotation-byop/3b177abd-ccb2-4356-a599-7d8f834b5c77/scratchpad/units_out.json`, `/private/tmp/claude-502/-Users-spencerrjenkins-Documents-dataannotation-byop/3b177abd-ccb2-4356-a599-7d8f834b5c77/scratchpad/ncs_out.json`.

# Rigorous evaluation of compressors on biological data: methodology reference for protein sequence and structure benchmarks

Compiled 2026-12-09. Every citation carries a tag saying how far it was actually checked. A reviewer-facing claim should only lean on a [META] source after someone has read the paper.

- **[FT]** full text obtained; the relevant passage was read directly.
- **[FETCH]** primary page or article fetched, but read through a summarising fetch tool. Re-check exact numbers before quoting them.
- **[ABS]** abstract or publisher record read.
- **[SEC]** the content comes from search excerpts or a secondary source. Existence is confirmed; wording is not.
- **[META]** DOI resolved in Crossref with matching authors, title and venue. The paper's content was NOT read. Any description of its content is flagged as background knowledge.

Items labelled "Derivation" are my own arithmetic or logic. Items under "Inferences" are my reasoning, not findings from a source.

---

## 1. Statistical comparison of algorithms across datasets

### Takeaway

Treat the protein family, not the chain or file, as the unit of inference. Use a paired Wilcoxon signed-rank test per pre-specified comparison with Holm correction, and report a Hodges-Lehmann or mean effect in bits per residue with a family-level cluster-bootstrap CI, plus a matched-pairs rank-biserial correlation. Avoid Nemenyi and other mean-rank post-hoc tests as the primary inference, because the result for A vs B depends on which other compressors are in the pool.

### Cited Findings

**Demšar 2006 (the default reviewers expect)**

- Demšar J. "Statistical Comparisons of Classifiers over Multiple Data Sets." *JMLR* 7:1-30, 2006. No DOI. Recommends the Wilcoxon signed-ranks test for two classifiers, and the Friedman test with post-hoc tests for several. [FT] — [JMLR PDF](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- The paired t-test has three weaknesses in this setting: commensurability of differences across data sets, a need for normality below about 30 data sets, and sensitivity to outliers. Normality tests have little power on the small samples where they matter most (pp. 6-7). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- Geometric mean of relative ratios gets a direct comment: because it equals exp of the mean log difference, it is "essentially the same as the ordinary averages, except that it compares logarithms of scores", and Demšar calls the utility of that transformation "rather questionable" (p. 6). This is a counterweight to section 2. [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- Wilcoxon procedure: rank |d_i|, average ranks for ties, split ranks of d_i = 0 evenly between R+ and R−, ignoring one if their count is odd; T = min(R+, R−) (p. 7). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- Differences "should not be rounded to, say, one or two decimals", since the resulting ties decrease power (p. 7). Wilcoxon assumes commensurability only qualitatively, and outliers have less effect than on the t-test. [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- Friedman's chi-square approximation is valid as a rule of thumb for N > 10 and k > 5, with exact tables otherwise. Iman-Davenport: F_F = (N−1)χ²_F / (N(k−1) − χ²_F), on (k−1, (k−1)(N−1)) df (p. 11). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf); [Iman & Davenport 1980, Commun. Stat. Theory Methods 9(6):571-595, doi:10.1080/03610928008827904](https://doi.org/10.1080/03610928008827904) [META]. Crossref's title field has an OCR error ("fbietkan"), so copy the title from the journal instead.
- Nemenyi critical difference: CD = q_α √(k(k+1)/(6N)), with q_0.05 = 2.343 at k=3, 2.728 at k=5, 3.164 at k=10. For comparison against a control, the Bonferroni-Dunn q_0.05 is 2.241, 2.498, 2.773 (Table 5, p. 12). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- The method's premise is that data sets are independent samples (p. 5; conclusion). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- Foundational tests: [Wilcoxon 1945, Biometrics Bulletin 1(6), Crossref gives only start page 80, doi:10.2307/3001968](https://doi.org/10.2307/3001968) [META]; [Friedman 1937, JASA 32(200):675-701, doi:10.1080/01621459.1937.10503522](https://doi.org/10.1080/01621459.1937.10503522) [META]. Nemenyi (1963) is cited by Demšar; the thesis itself was not independently verified.
- Alternative zero handling: [Pratt 1959, JASA 54(287):655-667, doi:10.1080/01621459.1959.10501526](https://doi.org/10.1080/01621459.1959.10501526) [META].

**Benavoli et al. (the update reviewers increasingly expect)**

- Benavoli A, Corani G, Mangili F. "Should We Really Use Post-Hoc Tests Based on Mean-Ranks?" *JMLR* 17(5):1-10, 2016. The outcome of the mean-ranks test "depends on the pool of algorithms originally included in the experiment", so A vs B can be significant with C, D, E in the pool and not with F, G, H. They recommend tests depending only on the two algorithms compared, such as the sign test or Wilcoxon signed-rank. [FT] — [JMLR](https://jmlr.org/papers/v17/benavoli16a.html)
- The same paper notes that Wilcoxon, unlike the sign test, adds the assumption of a symmetric distribution of differences, and the sign test has low power. [FT] — [JMLR PDF](https://jmlr.org/papers/volume17/benavoli16a/benavoli16a.pdf)
- Benavoli A, Corani G, Demšar J, Zaffalon M. "Time for a Change: a Tutorial for Comparing Multiple Classifiers Through Bayesian Analysis." *JMLR* 18(77):1-36, 2017. Argues for abandoning NHST. Note that Demšar is a co-author, so citing only the 2006 paper looks dated. [FT] — [JMLR](https://jmlr.org/papers/v18/16-305.html)
- It defines a region of practical equivalence (rope); for accuracy they use ±1%, and report P(A ≪ B), P(A = B), P(A ≫ B). The Bayesian signed-rank test does not need the symmetry assumption, and they use a Dirichlet process prior with s = 0.5 (pp. 11-12, 22-23). [FT] — [JMLR PDF](https://jmlr.org/papers/volume18/16-305/16-305.pdf)
- Caution: this tutorial states that Bonferroni "implicitly assumes that these test statistics are independent". That is not a requirement of the correction, which rests on the Boole inequality ([Wikipedia on Holm-Bonferroni](https://en.wikipedia.org/wiki/Holm%E2%80%93Bonferroni_method) [SEC]). Do not repeat the claim. [FT] — [JMLR PDF](https://jmlr.org/papers/volume18/16-305/16-305.pdf)

**Multiplicity**

- Holm S. "A Simple Sequentially Rejective Multiple Test Procedure." *Scandinavian Journal of Statistics* 6(2):65-70, 1979. Protects against type I error for any combination of true hypotheses, with more power than plain Bonferroni. Procedure: order p-values and compare to α/k, α/(k−1), and so on. [SEC] — [Semantic Scholar](https://www.semanticscholar.org/paper/A-Simple-Sequentially-Rejective-Multiple-Test-Holm/b0ebbcf713b3ddf3f94325bc58dc39ff76fdc412). **DOI flag:** the often-quoted 10.2307/4615733 returned 404 at Crossref; cite [JSTOR stable 4615733](http://www.jstor.org/stable/4615733) (not fetched) rather than that DOI.
- [Benjamini & Hochberg 1995, JRSS B 57(1):289-300, doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) [META].
- Benjamini & Yekutieli 2001: BH also controls FDR under positive regression dependency on the subset of true nulls, which includes many-treatments-vs-single-control comparisons and positively correlated multivariate normal statistics. For other dependency, a conservative modification applies; secondary sources give it as level q/Σ(1/i). *Ann. Stat.* 29(4):1165-1188. [ABS] — [doi:10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998); [abstract record](https://hero.epa.gov/reference/6791919/)

**Bootstrap and location estimate**

- [Efron 1979, Ann. Stat. 7(1):1-26, doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552) [META]; [Efron 1987 (BCa), JASA 82(397):171-185, doi:10.1080/01621459.1987.10478410](https://doi.org/10.1080/01621459.1987.10478410) [META].
- [Hodges & Lehmann 1963, Ann. Math. Stat. 34(2):598-611, doi:10.1214/aoms/1177704172](https://doi.org/10.1214/aoms/1177704172) [META].
- The paired Hodges-Lehmann estimator is the median of the n(n+1)/2 Walsh averages (Z_i + Z_j)/2, i ≤ j. Its CI inverts the signed-rank test, so a value lies in the 95% interval exactly when the signed-rank test does not reject it at 5%. It estimates the pseudomedian, which equals the median only under symmetry. R's `wilcox.test(conf.int=TRUE)` returns this. [SEC] — [Geyer, Stat 5601 notes](https://www.stat.umn.edu/geyer/s06/5601/examp/signrank.html)

**Effect size**

- Kerby DS. "The Simple Difference Formula: An Approach to Teaching Nonparametric Correlation." *Comprehensive Psychology* 3, 2014, 11.IT.3.1. The matched-pairs rank-biserial correlation is r = (S_F/S) − (S_U/S) = f − u, where S_F and S_U are favourable and unfavourable rank sums. Worked example: S = 36, S_F = 27, so r = .75 − .25 = .50. [FT] — [doi:10.2466/11.IT.3.1](https://doi.org/10.2466/11.IT.3.1)
- Origin: [Cureton 1956, Psychometrika 21(3):287-290, doi:10.1007/BF02289138](https://doi.org/10.1007/BF02289138) [META].
- The ASA statement on p-values: [Wasserstein & Lazar 2016, Am. Stat. 70(2):129-133, doi:10.1080/00031305.2016.1154108](https://doi.org/10.1080/00031305.2016.1154108) [META].

**Pseudoreplication and clustering**

- Hurlbert 1984 defines pseudoreplication as "the use of inferential statistics to test for treatment effects with data from experiments where either treatments are not replicated (though samples may be) or replicates are not statistically independent". *Ecol. Monogr.* 54(2):187-211. [ABS via search] — [doi:10.2307/1942661](https://doi.org/10.2307/1942661). The concept is itself contested as over-applied in ecology. [SEC] — [PMC6102510](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6102510/)
- Rosner, Glynn, Lee: the ordinary signed-rank test "cannot be used for paired comparisons arising from clustered data". They randomise at cluster level with an adjusted variance, for balanced or unbalanced clusters with exchangeable correlation. Simulations show appropriate type I error for ≥20 clusters. *Biometrics* 62(1):185-192 (Crossref issue date 2005, volume 2006). [ABS] — [doi:10.1111/j.1541-0420.2005.00389.x](https://doi.org/10.1111/j.1541-0420.2005.00389.x)
- Datta & Satten 2008: a within-cluster-resampling signed-rank test. In their simulation only this test maintains correct size under marginal symmetry when cluster size is informative, compared with four other signed-rank tests. *Biometrics* 64(2):501-507. [ABS] — [doi:10.1111/j.1541-0420.2007.00923.x](https://doi.org/10.1111/j.1541-0420.2007.00923.x)
- Field & Welsh 2007: the cluster bootstrap is consistent for variance estimation under both transformation and random-effect models, whereas the residual bootstrap is consistent only under the transformation model. Consistency holds as the number of clusters grows. *JRSS B* 69(3):369-390. [SEC] — [doi:10.1111/j.1467-9868.2007.00593.x](https://doi.org/10.1111/j.1467-9868.2007.00593.x)
- With few clusters, pairs cluster bootstrap over-rejects and wild cluster bootstrap does better, per [Cameron, Gelbach & Miller 2008, Rev. Econ. Stat. 90(3):414-427, doi:10.1162/rest.90.3.414](https://doi.org/10.1162/rest.90.3.414) as summarised in [Cameron & Miller 2015, J. Human Resources 50(2):317-372, doi:10.3368/jhr.50.2.317](https://doi.org/10.3368/jhr.50.2.317). Regression context. [SEC]

### Recommendations

1. **State the estimand first:** the mean or pseudomedian paired difference in bits per residue across independent families. Support: commensurability argument in [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf).
2. **Collapse to one value per family, then test.** Within family f, compute d_f = (total bits_A − total bits_B) / total residues. Run the signed-rank test on {d_f}. This removes the within-family dependence that [Rosner et al.](https://doi.org/10.1111/j.1541-0420.2005.00389.x) warn about, and is simpler to defend than an adjusted variance. Run [Datta & Satten](https://doi.org/10.1111/j.1541-0420.2007.00923.x) as sensitivity if chain-level analysis is retained, because family size is plausibly informative: large repeat families differ from singletons.
3. **Primary comparison set:** new method vs each named baseline, Wilcoxon, Holm-adjusted ([Benavoli 2016](https://jmlr.org/papers/v17/benavoli16a.html); Holm 1979). Add a sign test as a sensitivity check for asymmetry.
4. **Omnibus and diagram:** Friedman with Iman-Davenport and a CD diagram are descriptive at most. If shown, say the inference rests on the pairwise tests.
5. **Exploratory per-family screens:** use BH, or BY if PRDS is not defensible ([Benjamini & Yekutieli 2001](https://doi.org/10.1214/aos/1013699998)).
6. **Report for every comparison:** n families, median and IQR of d_f, HL estimate with CI, rank-biserial r ([Kerby 2014](https://doi.org/10.2466/11.IT.3.1)), raw and Holm p, and the count of wins, losses and exact ties.
7. **CIs:** resample families with replacement ([Field & Welsh 2007](https://doi.org/10.1111/j.1467-9868.2007.00593.x)); recompute the aggregate on each replicate; use at least 10,000 replicates and fix the seed ([Sandve 2013, Rule 6](https://doi.org/10.1371/journal.pcbi.1003285)). The replicate count is a convention rather than a cited requirement.
8. **Do not round** d_f before ranking ([Demšar p. 7](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)).
9. **Optional:** a Bayesian signed-rank with a pre-specified rope in bits per residue, to support equivalence claims ([Benavoli 2017](https://jmlr.org/papers/v18/16-305.html)). The ±1% rope is for accuracy and does not transfer; justify your own.

### Inferences

- Derivation: the smallest two-sided exact Wilcoxon p is 2^(1−N). With five Holm-corrected comparisons at α = .05, the first step needs p ≤ .01, so N ≥ 8 families is the bare minimum before any claim can reach significance. N = 7 gives .0156 and cannot. Plan for well above that; [Rosner et al.](https://doi.org/10.1111/j.1541-0420.2005.00389.x) saw appropriate error at ≥20 clusters.
- Bits per residue is a physically commensurate unit, unlike accuracy across unrelated tasks, so a paired t-test on d_f is less objectionable here than in Demšar's setting. Report it only as a sensitivity analysis.
- Timing data and size data have different noise structure. Compressed size from a deterministic codec has no measurement error, so its only sampling variance is over families. There is no reason to repeat size measurements; repeats belong to timing (section 4).
- Testing thousands of chains gives tiny p-values for trivially small effects. This is the failure reviewers will look for, and family-level collapse plus effect sizes addresses it.

### Gaps

- Holm 1979, BH 1995, Efron 1979 and 1987, Hodges-Lehmann 1963 and Pratt 1959 were confirmed as to existence but not read. Standard descriptions above come from secondary sources.
- I found no paper applying cluster-robust or family-level inference specifically to compressor benchmarks. The transfer from clinical and econometric clustering is my argument.
- The minimum number of families for cluster-bootstrap coverage in this setting is unknown; run a simulation if the family count is under about 20.

---

## 2. Aggregation: means, totals, and normalised metrics

### Takeaway

No single aggregate is correct, because each answers a different question. Report total bits per residue (storage cost of this archive) and the unweighted family-level mean or geometric mean ratio (typical family performance) side by side, and treat the gap between them as a finding. For structures, always pair rate with distortion.

### Cited Findings

- Fleming PJ, Wallace JJ. "How not to lie with statistics: the correct way to summarize benchmark results." *CACM* 29(3):218-221, 1986. "When the arithmetic mean is calculated from normalized numbers, the results are meaningless", whereas the geometric mean is meaningful for normalised numbers. [SEC excerpts] — [doi:10.1145/5666.5673](https://doi.org/10.1145/5666.5673); [DeepDyve copy](https://www.deepdyve.com/lp/acm/how-not-to-lie-with-statistics-the-correct-way-to-summarize-benchmark-dBV0QkFu3l)
- The geomean's scope is contested: [Smith 1988, CACM 31(10):1202-1206, doi:10.1145/63039.63043](https://doi.org/10.1145/63039.63043) [META] and [Mashey 2004, "War of the benchmark means", SIGARCH CAN 32(4):1-14, doi:10.1145/1040136.1040137](https://doi.org/10.1145/1040136.1040137) [META]. A Usenet recollection describes Smith as a rebuttal of the geomean argument. That is weak evidence, so read Smith before relying on it.
- Demšar considers the geometric mean of ratios to be essentially averaging logs, of "rather questionable" utility for testing (p. 6). [FT] — [Demšar 2006](https://www.jmlr.org/papers/volume7/demsar06a/demsar06a.pdf)
- The Sequence Compression Benchmark defines compression ratio as uncompressed size / compressed size. [FETCH] — [Kryukov et al. 2020, GigaScience 9(7), doi:10.1093/gigascience/giaa072](https://doi.org/10.1093/gigascience/giaa072)
- AC2 reports bits per symbol from the actual archive, including a header holding model and network parameters, which "for small sequences … is a significant portion of the final size". [FT] — [Silva, Pratas, Pinho 2021, Entropy 23(5):530, doi:10.3390/e23050530](https://doi.org/10.3390/e23050530)
- Size imbalance example: in Silesia, `mozilla` is 51,220,480 B and `xml` is 5,345,280 B, about 9.6:1 (Table 4.4). [FT] — [Deorowicz 2003](https://sun.aei.polsl.pl/~sdeor/pub/deo03.pdf)
- Structure formats illustrate why the baseline matters: MMTF is about a quarter of PDBx/mmCIF size ([Bradley et al. 2017, PLOS Comput. Biol. 13(6):e1005575, doi:10.1371/journal.pcbi.1005575](https://doi.org/10.1371/journal.pcbi.1005575) [ABS]); BinaryCIF is more than twofold smaller than gzipped CIF, and for the largest structures tenfold vs CIF and fourfold vs gzipped CIF ([Sehnal et al. 2020, PLOS Comput. Biol. 16(10):e1008247, doi:10.1371/journal.pcbi.1008247](https://doi.org/10.1371/journal.pcbi.1008247) [ABS]).
- Foldcomp is lossy, with 0.08 Å reconstruction error reported alongside its threefold ratio gain over the next best method. [ABS] — [Kim, Mirdita, Steinegger 2023, Bioinformatics 39(4), doi:10.1093/bioinformatics/btad153](https://doi.org/10.1093/bioinformatics/btad153)

### Recommendations

1. **Primary metric:** bits per residue (sequence) and bits per atom or per coordinate (structure), computed from real output bytes × 8, headers included ([AC2 practice](https://doi.org/10.3390/e23050530)). The baseline for comparison is log2(20) ≈ 4.32 bits/residue, plus whatever a real alphabet requires.
2. **Report, per method:** total bits per residue; unweighted mean across families; median and IQR. Add the geometric mean ratio only as a normalised summary ([Fleming & Wallace 1986](https://doi.org/10.1145/5666.5673)), and never the arithmetic mean of ratios normalised to a reference.
3. **Report the header or side-information share separately**, since it dominates small families ([AC2](https://doi.org/10.3390/e23050530)).
4. **State the denominator** for structure ratios: a ratio against mmCIF text mostly measures format redundancy ([Bradley 2017](https://doi.org/10.1371/journal.pcbi.1005575); [Sehnal 2020](https://doi.org/10.1371/journal.pcbi.1008247)). Also give bits per atom against a binary fixed-precision baseline.
5. **Lossy results must be rate-distortion points** with RMSD ([Foldcomp](https://doi.org/10.1093/bioinformatics/btad153)), never a bare ratio compared against lossless methods.

### Inferences

- Derivation: total ratio ΣU_i/ΣC_i equals the U-weighted harmonic mean of the per-file ratios r_i = U_i/C_i. Total bits per residue equals the residue-weighted arithmetic mean of per-file bits per residue. So totals are dominated by large files by construction, which explains the "large files dominate" complaint precisely.
- Derivation: GM(A_i/B_i) = GM(A_i)/GM(B_i), so geomean rankings are independent of the normalising reference. This is the mathematical core of the Fleming-Wallace argument, as the means of normalised values differ otherwise.
- Derivation: a concatenated-corpus ratio and a per-file total are different experiments. Concatenation lets a compressor exploit inter-file redundancy. In protein data this can swamp everything, so state which one is used and report both for families.
- Family weighting is a scientific choice: a residue-weighted aggregate answers "what does this cost to store", while a family-weighted one answers "how well does this model work on a new family". For repeat proteins the second is usually the claim being made.

### Gaps

- I found no authoritative source establishing "bits per atom" as a standard metric, or a standard structure baseline. It is used here by analogy to bits per base or residue. State the definition explicitly, including which atoms and what coordinate precision.
- Fleming & Wallace, Smith and Mashey are paywalled and were not read in full here.

---

## 3. Corpus construction, splits, redundancy reduction, pre-registration

### Takeaway

Classic text corpora establish the conventions and contain almost nothing relevant to proteins, so use them only as sanity checks. Build a versioned protein corpus with both natural-redundancy and identity-culled tiers, split dev and test by family rather than chain, stratify by repeat class and length, and freeze the analysis plan before unblinding test results.

### Cited Findings

**General corpora**

- Calgary: [Bell, Witten, Cleary 1989, "Modeling for text compression", ACM Comput. Surv. 21(4):557-591, doi:10.1145/76894.76896](https://doi.org/10.1145/76894.76896) [META]. Deorowicz says it was introduced in 1989 by Bell et al. and "contains some types of data which went out of use" [FT]. **Date conflict:** Wikipedia says created 1987 and the Oxford Text Archive record says 1988 [SEC] — [Wikipedia](https://en.wikipedia.org/wiki/Calgary_corpus); [OTA](https://llds.ling-phil.ox.ac.uk/llds/xmlui/handle/20.500.14106/1250?show=full). Cite the 1989 paper and avoid stating a creation year.
- Canterbury: [Arnold R, Bell T. "A corpus for the evaluation of lossless compression algorithms." Proc. DCC '97, pp. 201-210, doi:10.1109/DCC.1997.582019](https://doi.org/10.1109/DCC.1997.582019) [META]. Crossref supplies no issue date; the year comes from the proceedings title. Deorowicz describes it as a proposed replacement for Calgary, with a later "large Canterbury corpus" including E. coli, for which no known algorithm beats the 2.0 bpc bound by more than 5%, as of his 2003 writing. [FT]
- Silesia: [Deorowicz S. *Universal lossless data compression algorithms*. PhD dissertation, Silesian University of Technology, Gliwice, 2003](https://sun.aei.polsl.pl/~sdeor/pub/deo03.pdf). The 12 files were chosen to be larger than in earlier corpora and to add database, medical image and project-source types (ch. 4, Table 4.4, pp. ~101-104). He advises using Calgary and Silesia separately, to allow comparison with existing results. [FT]; [library record](https://delibra.bg.polsl.pl/dlibra/publication/4705/edition/4451?language=en) [SEC]
- The closest Silesia comes to biological data is two medical images and a chemical database (`mr`, `x-ray`, `nci`); it has no protein data. [FT] — [Deorowicz 2003](https://sun.aei.polsl.pl/~sdeor/pub/deo03.pdf)

**Biological corpora**

- DNAcorpus: [Pratas D, Pinho AJ. "A DNA Sequence Corpus for Compression Benchmark." PACBB 2018; Adv. Intell. Syst. Comput. 803:208-215, doi:10.1007/978-3-319-98702-6_25](https://doi.org/10.1007/978-3-319-98702-6_25) [META]. Cited as both 2018 and 2019 because of the proceedings date. Reported as 15 sequences covering viruses, archaea, bacteria and eukaryota, with 534,263,017 bases. [SEC] — [Semantic Scholar](https://www.semanticscholar.org/paper/A-DNA-Sequence-Corpus-for-Compression-Benchmark-Pratas-Pinho/10ca5c895d8a5f3062128a9e2a3eb107391f123a). **Conflict:** a later survey lists 685,597,124; verify from the archive itself before quoting a size.
- AC: [Hosseini M, Pratas D, Pinho AJ. "AC: A Compression Tool for Amino Acid Sequences." Interdiscip. Sci. 11(1):68-76, 2019, doi:10.1007/s12539-019-00322-1](https://doi.org/10.1007/s12539-019-00322-1) [META].
- AC2's benchmark uses DS1 (UniProt, PDBaa, GRCh38 proteins) and DS2 (16 proteomes: BT, HS, SC, HT, EC, LC, SA, HI, MJ, DA, AP, HA, FM, FV, XV, EP, proposed in its ref. [9], which context indicates is the AC paper). AC2 reports gains of 2-35% on DS1 and 2-13% on DS2, depending on the comparator, and the "smallest sequence (EP)" is its one exception. Competitors: BBB, LZMA, CMIX, NAF, AC. [FT] — [Silva et al. 2021](https://doi.org/10.3390/e23050530)
- SCB: 430 settings of 48 compressors on 27 test data sets. **Internal conflict:** the fetched tables list 26 rows though the text says 27. Protein sets: PDB, Homo sapiens GRCh38 peptides, NCBI Virus RefSeq Protein, UniProtKB Reviewed. Only AC, BLAST and NAF handled protein among specialised sequence compressors. [FETCH] — [Kryukov et al. 2020](https://doi.org/10.1093/gigascience/giaa072)
- Baseline hardness: "Protein is incompressible" reports little Markov dependency in protein and introduces CP. [SEC] — [Nevill-Manning & Witten, Proc. DCC '99, pp. 257-266, doi:10.1109/DCC.1999.755675](https://doi.org/10.1109/DCC.1999.755675). Counter-claim: Hategan A, Tabus I, "Protein is compressible", NORSIG 2004, pp. 192-195 [SEC, no DOI verified] — [ResearchGate](https://www.researchgate.net/publication/4095934_Protein_Is_Compressible). An often-quoted CP figure of 4.19 bits/residue could not be verified; do not use it without the paper.
- Expert-model statistical compressor often used as a protein and DNA comparator: [Cao et al. 2007, XM, DCC, pp. 43-52, doi:10.1109/DCC.2007.7](https://doi.org/10.1109/DCC.2007.7) [META].

**Redundancy and family assignment**

- PISCES: culls by sequence identity and structural criteria, using PSI-BLAST alignments, because BLAST "is unable to identify many relationships below 40% sequence identity and often overestimates sequence identity by aligning only well-conserved fragments". [ABS] — [Wang & Dunbrack 2003, Bioinformatics 19(12):1589-1591, doi:10.1093/bioinformatics/btg224](https://doi.org/10.1093/bioinformatics/btg224). Update: [Wang & Dunbrack 2005, NAR 33:W94-W98, doi:10.1093/nar/gki402](https://doi.org/10.1093/nar/gki402) [META+SEC].
- The current PISCES server uses HHblits and HHsearch, described as meaningful at 15-30% identity, so methods differ from the 2003 paper. Cite the server version and date. [SEC] — [Dunbrack lab](https://dunbrack.fccc.edu/pisces/)
- CD-HIT: [Li & Godzik 2006, Bioinformatics 22(13):1658-1659, doi:10.1093/bioinformatics/btl158](https://doi.org/10.1093/bioinformatics/btl158) [META]; [Fu et al. 2012, Bioinformatics 28(23):3150-3152, doi:10.1093/bioinformatics/bts565](https://doi.org/10.1093/bioinformatics/bts565) [ABS].
- Related: [Hobohm et al. 1992, Protein Sci. 1(3):409-417, doi:10.1002/pro.5560010313](https://doi.org/10.1002/pro.5560010313); [MMseqs2, Steinegger & Söding 2017, Nat. Biotechnol. 35(11):1026-1028, doi:10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988); [Linclust, Steinegger & Söding 2018, Nat. Commun. 9, doi:10.1038/s41467-018-04964-5](https://doi.org/10.1038/s41467-018-04964-5). All [META].
- Family and repeat labels: [Pfam, Mistry et al. 2021, NAR 49(D1):D412-D419, doi:10.1093/nar/gkaa913](https://doi.org/10.1093/nar/gkaa913); [CATH, Sillitoe et al. 2021, NAR 49(D1):D266-D273, doi:10.1093/nar/gkaa1079](https://doi.org/10.1093/nar/gkaa1079); [SCOPe, Fox et al. 2014, NAR 42(D1):D304-D309, doi:10.1093/nar/gkt1240](https://doi.org/10.1093/nar/gkt1240); [RepeatsDB, Paladin et al. 2021, NAR 49(D1):D452-D457, doi:10.1093/nar/gkaa1097](https://doi.org/10.1093/nar/gkaa1097). All [META].

**Overfitting and pre-registration**

- Weber et al.: avoid using the same data for development and evaluation; tuning your own method more than competitors biases the comparison: "comparing one method with default parameters against another with extensive tuning makes for an unfair comparison". Include simple baselines; avoid data sets too easy or too hard to separate methods; share code, data, results. [FETCH] — [Genome Biol. 20:125, 2019, doi:10.1186/s13059-019-1738-8](https://doi.org/10.1186/s13059-019-1738-8)
- Nosek et al.: pre-registration separates prediction from postdiction, with practical strategies for pre-existing data. Directly relevant because public protein data are always pre-existing. [ABS] — [PNAS 115(11):2600-2606, 2018, doi:10.1073/pnas.1708274114](https://doi.org/10.1073/pnas.1708274114)
- Developer-benchmark bias: [Norel, Rice, Stolovitzky 2011, "The self-assessment trap", Mol. Syst. Biol. 7, doi:10.1038/msb.2011.70](https://doi.org/10.1038/msb.2011.70) [META]; [Boulesteix, Lauer, Eugster 2013, "A plea for neutral comparison studies", PLoS ONE 8(4):e61562, doi:10.1371/journal.pone.0061562](https://doi.org/10.1371/journal.pone.0061562) [META]; [Mangul et al. 2019, Nat. Commun. 10, doi:10.1038/s41467-019-09406-4](https://doi.org/10.1038/s41467-019-09406-4) [ABS].

### Recommendations

1. **Sanity-check tier:** run a standard compressor on Calgary, Canterbury or Silesia to confirm your harness reproduces known numbers. Do not present these as evidence for a protein compressor.
2. **Comparison tier:** include the AC2 DS1/DS2 sets and SCB protein sets for continuity with published numbers ([AC2](https://doi.org/10.3390/e23050530); [SCB](https://doi.org/10.1093/gigascience/giaa072)). Include AC, AC2 or NAF plus a general baseline such as xz or zstd, per [Weber 2019](https://doi.org/10.1186/s13059-019-1738-8).
3. **Two redundancy tiers:** native redundancy (what users store) and culled at stated thresholds, for example 90/50/25%. Publish the tool, version, threshold, coverage and date ([PISCES](https://doi.org/10.1093/bioinformatics/btg224); [CD-HIT](https://doi.org/10.1093/bioinformatics/bts565)).
4. **Split by family, never by chain,** and hold out the test partition until parameters are frozen ([Weber 2019](https://doi.org/10.1186/s13059-019-1738-8)). Use Pfam, CATH, SCOPe or RepeatsDB for group assignment.
5. **Stratify and report per stratum:** repeat class, length bin, low-complexity fraction, and experimental vs predicted structures.
6. **Pre-register:** corpus manifest with hashes, estimand, tests, correction, exclusions, and any rope, deposited with a timestamp before test unblinding ([Nosek 2018](https://doi.org/10.1073/pnas.1708274114)). Report deviations openly.
7. **Equal tuning effort:** tune baselines on the same dev split with the same budget, or use the highest documented setting for all and say so ([Weber 2019](https://doi.org/10.1186/s13059-019-1738-8)).

### Inferences

- Identity culling operates between chains. It does nothing to internal repeats within a chain, so it is a reasonably clean way to isolate intra-chain repeat exploitation from inter-chain homology exploitation. Comparing a repeat-aware compressor's gain across tiers separates those two sources. This is the most project-relevant design point here.
- Culling also removes what collection compressors exploit, so a culled-only benchmark would understate tools like LZMA with large dictionaries. That is why both tiers are needed.
- Culled chains remain homologous below threshold, as the PISCES abstract implies by way of BLAST's low-identity blindness. Culling does not produce statistically independent units; family labels are still required.
- Parameter tuning on the same families used for testing is the compression analogue of training-set evaluation, and the AC-family model-level presets make this temptation real.

### Gaps

- I found no published protein compression benchmark with an explicit dev/test family split or pre-registration. A benchmark doing so would be unusual, which helps it and also means no direct precedent exists.
- I found no accepted protein analogue of DNAcorpus with published selection criteria; DS2 is the closest. AC's own text was not read, so DS2's design rationale is unverified.
- CD-HIT's limits at low identity are commonly stated from its short-word filtering, but I did not verify this from the papers. Cite the tool's own documentation if you use the claim.

---

## 4. Timing and memory measurement

### Takeaway

A single-setup timing comparison can be wrong in sign when the effect is small. Measure repeated process executions, randomise layout-affecting setup factors, report a CI on the ratio of times, and treat small speed differences (under about 10%) as unresolved unless setup randomisation supports them. Measure peak RSS in separate runs, from a documented source, with baseline subtraction.

### Cited Findings

- Kalibera T, Jones R. "Rigorous benchmarking in reasonable time." ISMM 2013, pp. 63-74. Repetition is "most needed where most uncertainty arises (whether between builds, between executions or between iterations)". A cost model gives optimal repetition at each level. [FT] — [doi:10.1145/2464157.2464160](https://doi.org/10.1145/2464157.2464160); [accepted manuscript](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)
- Their recommendations: "Report performance changes with effect size confidence intervals"; run a dimensioning experiment per benchmark/platform to set counts for all but the top level, and redo it only if benchmark or platform changes; "Always provide effect size confidence intervals" (eq. 4 for one system, eq. 5 for speedups). [FT] — [Kalibera & Jones 2013](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)
- For ratios they use a Fieller interval, which does not assume normally distributed ratios. Of 90 surveyed papers evaluating execution time, 65 reported ratios and only 3 attempted a ratio CI. [FT] — [Kalibera & Jones 2013](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)
- They do not show counts below 5 executions, as these "could hardly be used to get the variance estimate right". The CI uses only the variance at the highest level, so lower levels can be small. [FT] — [Kalibera & Jones 2013](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)
- The companion report offers a bootstrap alternative that "works for additional metrics, such as the median". [FT] — [Kalibera & Jones, "Quantifying Performance Changes with Effect Size Confidence Intervals", arXiv:2007.10899](https://arxiv.org/abs/2007.10899)
- Mytkowicz T, Diwan A, Hauswirth M, Sweeney PF. "Producing wrong data without doing anything obviously wrong!" ASPLOS 2009, pp. 265-276. Measurement bias is "significant and commonplace". UNIX environment size and link order changed conclusions about -O3 vs -O2. Environment-size bias averaged 1% (Core 2) and 4% (Pentium 4); link order averaged 2% and 8%, and bias was large enough to obscure the 10% median speedup reported across surveyed papers. [FT] — [doi:10.1145/1508244.1508275](https://doi.org/10.1145/1508244.1508275); [PDF](https://users.cs.northwestern.edu/~robby/courses/322-2013-spring/mytkowicz-wrong-data.pdf)
- Their remedies are setup randomisation and causal analysis. Example: 22 link orders × 22 environment sizes = 484 setups, 3 runs each, giving perlbench -O3 speedup 1.007 ± 0.003 at 95%. A larger benchmark suite is not itself a cure: "it is the diversity of the suite". Bias is unpredictable, so the best setup on one machine is not on another. [FT] — [Mytkowicz et al. 2009](https://users.cs.northwestern.edu/~robby/courses/322-2013-spring/mytkowicz-wrong-data.pdf)
- Curtsinger & Berger, STABILIZER: re-randomises code, stack and heap layouts at runtime so layout effects can be controlled; finds the -O3 over -O2 effect on SPEC CPU2006 "indistinguishable from random noise". [FT] — [ASPLOS 2013, pp. 219-228, doi:10.1145/2451116.2451141](https://doi.org/10.1145/2451116.2451141). Crossref truncates the title to "STABILIZER"; take the full title from the ACM record.
- Chen & Revels argue for the minimum as location estimator in noisy short benchmarks, with a model for why timing distributions are nonideal. arXiv preprint. [FT] — [arXiv:1608.04295](https://arxiv.org/abs/1608.04295)
- Other: [Georges, Buytaert, Eeckhout 2007, OOPSLA, pp. 57-76, doi:10.1145/1297027.1297033](https://doi.org/10.1145/1297027.1297033) [META]; [Hoefler & Belli 2015, SC, doi:10.1145/2807591.2807644](https://doi.org/10.1145/2807591.2807644) [META].
- SCB's protocol is a directly citable bio precedent: wall-clock time, input piped into the compressor, decompressed output to /dev/null, 10 runs if the first takes ≤10 s and otherwise 1, memory measured in separate runs from GNU Time's maximum RSS with 1,638 KB subtracted for an empty script. It is on an SSD RAID with hyperthreading off, and wrappers have temp-file I/O included. No RAM disk is mentioned. [FETCH] — [Kryukov et al. 2020](https://doi.org/10.1093/gigascience/giaa072)
- AC2 reports the scaling governor set to performance. [FT] — [Silva et al. 2021](https://doi.org/10.3390/e23050530)
- `ru_maxrss` on Linux is in KiB; for RUSAGE_CHILDREN it is "the resident set size of the largest child, not the maximum resident set size of the process tree"; usage is preserved across execve. [FETCH] — [getrusage(2)](https://man7.org/linux/man-pages/man2/getrusage.2.html)

### Recommendations

1. **Hierarchy:** build > process execution > (in-process iteration, only if used). For a C CLI compressor, iterate at process level. Use at least 5 executions per file/setting ([Kalibera & Jones](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)), and more per a dimensioning run on a subset. A 10-run or 1-run rule is an accepted fallback ([SCB](https://doi.org/10.1093/gigascience/giaa072)).
2. **Report** a ratio with Fieller or bootstrap CI, never a bare mean ratio ([Kalibera & Jones](https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf)).
3. **Randomise** environment size and link order for any claim of a difference below about 10%, or use several builds ([Mytkowicz 2009](https://doi.org/10.1145/1508244.1508275); [Curtsinger & Berger 2013](https://doi.org/10.1145/2451116.2451141)). State explicitly if this was not done.
4. **Interleave** methods and files in random order rather than running each method in a block. This is design practice consistent with the randomisation logic above rather than a quoted recommendation.
5. **Memory:** use separate memory runs so instrumentation does not perturb timing, measure from a named tool, subtract the empty-process baseline, and report compressing and decompressing separately ([SCB](https://doi.org/10.1093/gigascience/giaa072)). For wrapper scripts, remember RUSAGE_CHILDREN reports only the largest child ([getrusage(2)](https://man7.org/linux/man-pages/man2/getrusage.2.html)).
6. **Report the environment:** CPU model, governor, SMT state, kernel, compiler and flags, libc ([AC2](https://doi.org/10.3390/e23050530); [SCB](https://doi.org/10.1093/gigascience/giaa072); [Sandve 2013](https://doi.org/10.1371/journal.pcbi.1003285)).
7. **Reporting speed:** include both compression and decompression, and a size-speed Pareto plot across settings. SCB's transfer-plus-decompression measures are a useful precedent.

### Inferences

- Timing depends on the machine in a way compressed size does not, so size is the claim that survives review and timing should be stated as conditional. Do not run timing statistics on chains with sub-millisecond runtimes, because timer resolution dominates. Use larger aggregate inputs instead.
- Chen & Revels' minimum and Kalibera & Jones's mean-based CI answer different questions. The minimum estimates an intrinsic, noise-free cost for regression tracking; the mean reflects expected cost including non-determinism. Use Kalibera-style CIs for claims in a paper.
- A file-level timing test across corpus files inherits the same pseudoreplication issue as section 1.
- Run timing on a developer laptop only for preliminary work. The user's platform here is macOS, where the units of `ru_maxrss` are, from my background knowledge, bytes rather than KiB. Verify before comparing across platforms.

### Gaps

- **I/O isolation:** I found no peer-reviewed source prescribing tmpfs, page-cache dropping or in-process timing for compressor benchmarks. SCB's approach (pipe in, /dev/null out) is the only verified bio precedent, and it does not clearly exclude reading source data. My suggestion, uncited: put inputs on tmpfs or pre-warm the page cache, write output to tmpfs or /dev/null, and report which was used.
- Georges 2007 and Hoefler & Belli 2015 were verified only as to existence; their guidance is known by reputation here and was not read.
- No verified peak-RSS validation study was found (for example, RSS vs true heap high-water mark).

---

## 5. Negative results and reproducibility

### Takeaway

Publish the failures and near-ties in the same table as the wins, label them as equivalence or inconclusive with intervals rather than as "no difference", and make the claim mechanically reproducible. Round-trip verification is a hard validity gate: any compressed-size number without verified decompression is not a result.

### Cited Findings

- Sandve GK, Nekrutenko A, Taylor J, Hovig E. "Ten Simple Rules for Reproducible Computational Research." *PLoS Comput. Biol.* 9(10):e1003285, 2013. Rules: (1) keep track of how each result was produced; (2) avoid manual data manipulation; (3) archive exact versions of external programs; (4) version control all custom scripts; (5) record intermediate results in standard formats; (6) note random seeds; (7) store raw data behind plots; (8) generate hierarchical output; (9) connect textual statements to underlying results; (10) provide public access to scripts, runs and results. [FETCH] — [doi:10.1371/journal.pcbi.1003285](https://doi.org/10.1371/journal.pcbi.1003285)
- Wilson G et al. "Good enough practices in scientific computing." *PLoS Comput. Biol.* 13(6):e1005510, 2017. Keep raw data unchanged and read-only; script every processing step; "Submit code to a reputable DOI-issuing repository"; provide a small test data set with known output. The paper explicitly leaves out unit tests, CI, branching and code review as advanced, so it is a floor rather than the standard for a C codec. [FETCH] — [doi:10.1371/journal.pcbi.1005510](https://doi.org/10.1371/journal.pcbi.1005510)
- Peng RD. "Reproducible Research in Computational Science." *Science* 334(6060):1226-1227, 2011: reproducibility is a minimum standard when full independent replication isn't possible. [ABS] — [doi:10.1126/science.1213847](https://doi.org/10.1126/science.1213847)
- ACM Artifact Review and Badging v1.1 (24 Aug 2020), as quoted by SIGIR: **Functional** ("documented, consistent, complete, exercisable"), **Reusable**, **Available** ("permanently available for retrieval"), **Results Reproduced** (by others "using, in part, artifacts provided by the author"), **Results Replicated** (by others "without the use of author-supplied artifacts"). [FETCH of a secondary source] — [SIGIR page](https://sigir.org/general-information/acm-sigir-artifact-badging/). **The ACM's own page returned 403:** [ACM policy](https://www.acm.org/publications/policies/artifact-review-and-badging-current). Check it directly before quoting. Search excerpts conflict on the team/setup definitions for reproducibility vs replicability, so rely on the badge wording above.
- Round-trip: SCB pipes decompressed output to md5sum and compares it with the original; any mismatch disqualifies that compressor-setting-dataset combination. [FETCH] — [Kryukov et al. 2020](https://doi.org/10.1093/gigascience/giaa072)
- Numanagić et al. 2016 is a multi-author compression tool comparison in *Nature Methods*, a template for a venue-level benchmark. [META] — [13(12):1005-1008, doi:10.1038/nmeth.4037](https://doi.org/10.1038/nmeth.4037). Also [Bonfield & Mahoney 2013, PLoS ONE 8(3):e59190, doi:10.1371/journal.pone.0059190](https://doi.org/10.1371/journal.pone.0059190) [META].
- Publication and analytic bias: [Rosenthal 1979, Psychol. Bull. 86(3):638-641, doi:10.1037/0033-2909.86.3.638](https://doi.org/10.1037/0033-2909.86.3.638) [META]; [Head et al. 2015, PLOS Biol. 13(3):e1002106, doi:10.1371/journal.pbio.1002106](https://doi.org/10.1371/journal.pbio.1002106) [META].
- Stating practical equivalence becomes possible with a rope. [FT] — [Benavoli et al. 2017](https://jmlr.org/papers/volume18/16-305/16-305.pdf)
- Klees et al. 2018 is also a useful model of how evaluation criticism is framed: 32 papers surveyed, "problems in every evaluation". [FT] — [doi:10.1145/3243734.3243804](https://doi.org/10.1145/3243734.3243804)

### Recommendations

1. **Validity gate:** for every (file, method, setting), decompress in a separate process, compare with `cmp` or a hash, log, and treat failure as a disqualified result that is reported ([SCB](https://doi.org/10.1093/gigascience/giaa072)). Be explicit about what is preserved: headers, case, line wrapping, non-standard residues, and for structures every field or a declared subset.
2. **Report all planned comparisons,** including where the method loses. Say "CI on d includes 0, spanning −x to +y bits/residue" and avoid "no difference" unless an equivalence margin was pre-specified ([Benavoli 2017](https://jmlr.org/papers/v18/16-305.html); [Nosek 2018](https://doi.org/10.1073/pnas.1708274114)).
3. **Log dropped ideas:** keep a dated log of model variants tried and failed. This defends against a charge of hidden forking paths ([Head 2015](https://doi.org/10.1371/journal.pbio.1002106)), and the negative results may be a contribution in their own right, as in [Nevill-Manning & Witten 1999](https://doi.org/10.1109/DCC.1999.755675).
4. **Single-command reproduction** from a pinned container and manifest to every table and figure, with raw per-file CSV ([Sandve Rules 2, 3, 7, 9](https://doi.org/10.1371/journal.pcbi.1003285); [Weber 2019](https://doi.org/10.1186/s13059-019-1738-8)).
5. **Archive with a DOI** the code, corpus manifest and, where licensing permits, corpus ([Wilson 2017](https://doi.org/10.1371/journal.pcbi.1005510)). Target ACM Functional, Reusable and Available levels regardless of venue ([ACM via SIGIR](https://sigir.org/general-information/acm-sigir-artifact-badging/)).
6. **Stable ordering test:** confirm byte-identical compressed output across runs, thread counts and platforms, or state where it isn't.

### Inferences

- A compressor whose gain disappears on the culled tier is a real and publishable finding: it says the gain came from database redundancy rather than repeat modelling.
- Compressed size is unusually amenable to exact reproduction, since a deterministic codec should give byte-identical output. A hash of each compressed output in the supplementary data gives a far stronger reproducibility check than most computational papers can offer.

### Gaps

- No verified paper specifically addresses negative-result reporting in data compression research. The argument is transferred from general science.
- ACM's primary text could not be read in this environment.

---

## 6. Empirical entropy, Kolmogorov complexity, MDL, NCD, and side information

### Takeaway

No computable true lower bound exists for an individual sequence, so do not claim one. nH_k is a bound only for the class of coders using a fixed order-k context, and it goes to zero as k grows, so it needs a model-cost term. A defensible reference is a stated ladder: log2 of alphabet size, H_0, adaptive order-k code length with model cost, then the best real codec's round-tripped output. Every real compressor's output is an upper bound.

### Cited Findings

- [Shannon 1948, Bell Syst. Tech. J. 27(3):379-423, doi:10.1002/j.1538-7305.1948.tb01338.x](https://doi.org/10.1002/j.1538-7305.1948.tb01338.x) [META]. The July part is pp. 379-423, and part two follows in the October issue, which was not separately verified.
- [Cover & Thomas, *Elements of Information Theory*, Wiley, doi:10.1002/047174882X](https://doi.org/10.1002/047174882X) [META]. Crossref gives 2005 for this DOI, while the second edition is usually cited as 2006; check the title page.
- Definition: H_k(T) = (1/|T|) Σ_{u∈Σ^k} |u_T| H_0(u_T), where u_T holds the symbols that follow context u. [SEC] — ["On optimally partitioning a text to improve its compression", arXiv:0906.4692](https://arxiv.org/abs/0906.4692).
- Scope of the bound: nH_k is a lower bound for "any compressor encoding each symbol with a fixed code that depends on the symbol and its k immediately preceding symbols". It is conditional, not universal. [SEC] — [arXiv:0906.4692](https://arxiv.org/abs/0906.4692); ["Compressed Text Indexes: From Theory to Practice!", arXiv:0712.3360](https://arxiv.org/abs/0712.3360). Authors of these two arXiv items were not confirmed; check them before citing.
- 0 ≤ H_k ≤ H_{k−1} ≤ … ≤ H_0 ≤ log σ. [SEC] — same sources.
- Manzini: H_k is "sometimes too conservative"; H_k = 0 when each k-tuple is always followed by the same character; he defines a modified H*_k with nH_k ≤ nH*_k ≤ nH_k + O(σ^k log n). *JACM* 48(3):407-430, 2001. [SEC, excerpts] — [doi:10.1145/382780.382782](https://doi.org/10.1145/382780.382782). See also [Kosaraju & Manzini 2000, SIAM J. Comput. 29(3):893-911, doi:10.1137/S0097539797331105](https://doi.org/10.1137/S0097539797331105) [META].
- Linear-time H_k computation via a suffix array or LCP approach is described in a blog post. [SEC] — [Gog](https://simongog.github.io/lessons/2012/08/26/Calculating_H_k_in_linear_time/)
- Rissanen 1978, "Modeling by shortest data description", *Automatica* 14(5):465-471. [META] — [doi:10.1016/0005-1098(78)90005-5](https://doi.org/10.1016/0005-1098(78)90005-5)
- Sequential estimators: [Krichevsky & Trofimov 1981, IEEE TIT 27(2):199-207, doi:10.1109/TIT.1981.1056331](https://doi.org/10.1109/TIT.1981.1056331); [Cleary & Witten 1984, IEEE Trans. Commun. 32(4):396-402, doi:10.1109/TCOM.1984.1096090](https://doi.org/10.1109/TCOM.1984.1096090). [META]
- Finite-sample entropy estimates: [Paninski 2003, Neural Comput. 15(6):1191-1253, doi:10.1162/089976603321780272](https://doi.org/10.1162/089976603321780272); [Schürmann & Grassberger 1996, Chaos 6(3):414-427, doi:10.1063/1.166191](https://doi.org/10.1063/1.166191). [META]
- NCD: [Li, Chen, Li, Ma, Vitányi 2004, "The Similarity Metric", IEEE TIT 50(12):3250-3264, doi:10.1109/TIT.2004.838101](https://doi.org/10.1109/TIT.2004.838101) [META]; [Cilibrasi & Vitányi 2005, "Clustering by Compression", IEEE TIT 51(4):1523-1545, doi:10.1109/TIT.2005.844059](https://doi.org/10.1109/TIT.2005.844059) [FT].
- Cilibrasi & Vitányi's normal compressor axioms: idempotency C(xx) = C(x) and C(ε) = 0, monotonicity, symmetry, distributivity, all up to required precision (sec. III). [FT] — [CWI PDF](https://homepages.cwi.nl/~paulv/papers/cluster.pdf)
- Pitfall: real compressors break idempotency when objects exceed their window or block. NCD(x,x) approaches 1 once the window or block size is significantly exceeded for gzip, bzip2, pkzip and others, so xy should fit comfortably inside it. [SEC] — [Project Euclid PDF](https://projecteuclid.org/journals/communications-in-information-and-systems/volume-5/issue-4/Common-Pitfalls-Using-the-Normalized-Compression-Distance--What-to/cis/1175791028.pdf); *Commun. Inf. Syst.* 5(4):367-384, 2005, [doi:10.4310/CIS.2005.v5.n4.a1](https://doi.org/10.4310/CIS.2005.v5.n4.a1). **Author order conflict:** the usual citation is Cebrián, Alfonseca, Ortega, while Crossref lists Alfonseca first; check the title page.
- Side information in practice: AC2's header, above. SCB counts every file a wrapped compressor produces towards compressed size and sums multi-file outputs. [FT, FETCH] — [AC2](https://doi.org/10.3390/e23050530); [SCB](https://doi.org/10.1093/gigascience/giaa072)

### Recommendations

1. **Compute a reference ladder per file and per family**, always in bits per residue:
   - log2|Σ| on the observed alphabet.
   - H_0 and H_1, H_2 by plug-in.
   - Adaptive order-k code length under a KT-type estimator ([Krichevsky & Trofimov 1981](https://doi.org/10.1109/TIT.1981.1056331)), which is a real achievable code and needs no separate model cost.
   - Best general-purpose compressor (for example CMIX or xz), and best protein-specific (AC2).
2. **Language to use:** "reference", "order-k empirical entropy", and "a bound for fixed-context coders" ([Manzini 2001](https://doi.org/10.1145/382780.382782)). Never "theoretical limit" or "entropy of protein".
3. **Limit k:** only report plug-in H_k for k well under log_σ n, about 3 for a 200,000-residue collection, because higher values fall towards 0 from sampling. Report the adaptive code length as the honest version.
4. **Account for everything needed to decode** except the generic decoder binary: headers, trained parameters, dictionaries, offsets, wrapping and identifiers. Pretrained models or dictionaries get reported in two ways: (a) as fixed cost amortised over the corpus, and (b) with test-corpus data excluded from training. This is the MDL logic of model cost plus data cost ([Rissanen 1978](https://doi.org/10.1016/0005-1098(78)90005-5), content from background knowledge).
5. **Separate streams:** report sequence stream, identifier stream and layout streams, since headers often dominate FASTA size. Say whether a bits-per-residue figure counts them.
6. **NCD use only as a diagnostic:** use a high-capacity compressor with its window larger than |x| + |y|; first test C(xx) ≈ C(x) on your data ([Cilibrasi & Vitányi 2005](https://doi.org/10.1109/TIT.2005.844059); [Cebrián et al. 2005](https://doi.org/10.4310/CIS.2005.v5.n4.a1)). Do not use NCD as a metric of compressor quality.

### Inferences

- Derivation for the k limit: σ^k distinct contexts exceed n when k > log_σ n. With σ = 20 and n = 2×10^5, log_20 n ≈ 4.07, so k = 3 has 8,000 contexts at about 25 observations each, whereas k = 4 has 160,000 contexts at about 1.25 each, and plug-in H_4 is mostly a sampling artefact.
- A real compressor's verified output length plus the decoder length is an upper bound on Kolmogorov complexity, up to a constant. So the benchmark can only ever show upper bounds tightening. That framing is both correct and easy to defend.
- A repeat-aware method should beat order-k references for repeat proteins and approach them for non-repeat ones. Showing this per stratum is more informative than one headline number. A method that beats the references on non-repeat, culled proteins should be examined closely for leakage or an accounting error.

### Gaps

- Kolmogorov 1965 was not verified in this pass, and the incomputability statement is standard background rather than from a read source. Cite [Cover & Thomas](https://doi.org/10.1002/047174882X) or Li & Vitányi's textbook after checking.
- The NCD formula, NCD(x,y) = (C(xy) − min{C(x),C(y)}) / max{C(x),C(y)}, is stated from background knowledge, because the PDF extraction garbled the equation. Confirm it against the equation in Cilibrasi & Vitányi.
- The relevance of Paninski and of Schürmann & Grassberger to estimator bias is from background knowledge only; neither was read.
- I found no published convention for how to charge pretrained models in protein compression benchmarks. The recommendation is my proposal.

---

## 7. C software quality for scientific code

### Takeaway

The decoder is an untrusted-file parser and should be built that way: a declared C standard, CI runs under ASan and UBSan, coverage-guided fuzz targets on both the decoder and any input parser, a round-trip property under fuzzing, and explicit floating-point flags. If any probability model uses floating point, encoder and decoder agreement must be demonstrated across builds; the safest design is integer or fixed-point model state.

### Cited Findings

**Language standard**

- WG14 lists C17 as ISO/IEC 9899:2018. C23 (ISO/IEC 9899:2024) was published 31 Oct 2024 and is the current standard that supersedes C17. [SEC] — [WG14 project page](https://www.open-std.org/jtc1/sc22/wg14/www/projects); [Wikipedia, C23](https://en.wikipedia.org/wiki/C23_(C_standard_revision)). iso.org returned 403 and was not read. N-numbered free drafts include N3220 for C23 and N2310 for C17 era, per WG14 listing; N1570 for C11 per a secondary source. [SEC]
- C17 corrects defects in C11 without adding new language features, per a secondary site. [SEC] — [flash-gordon.me.uk](https://flash-gordon.me.uk/c-standards/)

**Sanitizers**

- Serebryany K, Bruening D, Potapenko A, Vyukov D. "AddressSanitizer: A Fast Address Sanity Checker." USENIX ATC 2012, pp. 309-318. No DOI. Detects out-of-bounds accesses on heap, stack and globals, and use-after-free; "average slowdown is just 73%"; over 300 previously unknown Chromium bugs. [FETCH] — [USENIX](https://www.usenix.org/conference/atc12/technical-sessions/presentation/serebryany)
- MemorySanitizer: [Stepanov & Serebryany 2015, CGO, pp. 46-55, doi:10.1109/CGO.2015.7054186](https://doi.org/10.1109/CGO.2015.7054186) [META].
- UBSan: `-fsanitize=undefined` covers out-of-bounds indexing, bad shifts, misaligned or null dereference, signed overflow, and float-to-int overflow. It omits `unsigned-integer-overflow` (not UB, but often unintended) and `float-divide-by-zero`, among others. `-fno-sanitize-recover` exits at the first failure, whereas the default mostly reports and continues. [FETCH] — [Clang docs](https://clang.llvm.org/docs/UndefinedBehaviorSanitizer.html)
- Compilers can silently remove code that relies on UB: [Wang, Zeldovich, Kaashoek, Solar-Lezama 2013, "Towards optimization-safe systems", SOSP, pp. 260-275, doi:10.1145/2517349.2522728](https://doi.org/10.1145/2517349.2522728) [META; description from background knowledge].

**Fuzzing**

- [Miller, Fredriksen, So 1990, "An empirical study of the reliability of UNIX utilities", CACM 33(12):32-44, doi:10.1145/96267.96279](https://doi.org/10.1145/96267.96279) [META].
- libFuzzer is in-process and coverage-guided. Targets must accept any input (empty, huge, malformed), never exit, and be deterministic, fast and free of global state changes. Combine it with ASan and optionally UBSan; MSan is experimental. Uses `-merge=1`, `-dict`, and `-max_len`. **Maintenance:** original authors moved to Centipede; libFuzzer gets important bug fixes, with no major new features expected. [FETCH] — [LLVM docs](https://llvm.org/docs/LibFuzzer.html)
- AFL (Zalewski): instrumentation-guided genetic fuzzer with a QEMU mode. The google/AFL repository was archived on 22 March 2024. [FETCH] — [GitHub](https://github.com/google/AFL). AFL++ was not verified in this pass.
- Klees et al. surveyed 32 fuzzing papers and found problems in every evaluation. Guidance: multiple trials (they generally used at least 30), statistical tests (Mann-Whitney), varied seeds including empty, ≥24 h timeouts, and ground-truth bugs rather than "unique crashes". For example, all 57,142 crashing inputs deemed "unique" by coverage profiles were addressed by 9 distinct patches. [FT] — [CCS 2018, pp. 2123-2138, doi:10.1145/3243734.3243804](https://doi.org/10.1145/3243734.3243804)

**Floating point**

- GCC: "The default is -ffp-contract=off for C in a standards compliant mode (-std=c11 or similar), -ffp-contract=fast otherwise." [FETCH] — [GCC Optimize Options](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html)
- Clang: `-ffp-contract` defaults to `on` for C and C++ (same-statement fusion), and the default `-ffp-model=precise` keeps FMA contraction enabled, while `-ffp-model=strict` disables it. [FETCH] — [Clang Users Manual](https://clang.llvm.org/docs/UsersManual.html)
- So the same `-std=c11` source gets contraction off under GCC and on under Clang by default, and an explicit flag is necessary. [Derived from the two preceding items]
- GCC `-Ofast` turns on `-ffast-math`. [FETCH] — [GCC docs](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html)
- Monniaux D. "The pitfalls of verifying floating-point computations." *ACM TOPLAS* 30(3):1-41, 2008. Semantics "may change according to many factors beyond source-code level, such as choices made by compilers". Gives concrete x87 cases: excess precision in registers, double rounding, results changing with optimisation level or inlining, an assertion flipping with -O, and operations from distinct statements becoming fused. SSE is described as the preferred unit. [FT] — [doi:10.1145/1353445.1353446](https://doi.org/10.1145/1353445.1353446); [arXiv:cs/0701192](https://arxiv.org/abs/cs/0701192)
- [Goldberg 1991, ACM Comput. Surv. 23(1):5-48, doi:10.1145/103162.103163](https://doi.org/10.1145/103162.103163) [META]; [IEEE Std 754-2019, doi:10.1109/IEEESTD.2019.8766229](https://doi.org/10.1109/IEEESTD.2019.8766229) [META].

### Recommendations

1. **Declare and enforce the standard:** `-std=c11` or `-std=c17` with `-pedantic-errors -Wall -Wextra -Wconversion`. C23 is now current, but compiler coverage and reader expectations make C11/C17 the conservative choice. Warning flags are engineering judgement rather than a citation.
2. **Floating-point flags on all builds:** `-ffp-contract=off`, with no `-Ofast` and no `-ffast-math` ([GCC](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html); [Clang](https://clang.llvm.org/docs/UsersManual.html); [Monniaux 2008](https://doi.org/10.1145/1353445.1353446)). Target SSE2 or later on x86, and avoid x87.
3. **Prefer integer or fixed-point arithmetic in the entropy coder and model state.** A one-bit disagreement between encoder and decoder destroys the remaining stream, and `-ffp-contract=off` alone does not address `libm` differences across platforms. If floats are needed, freeze them into integers before they reach the coder. [Rationale from Monniaux; design is my judgement]
4. **Cross-compile determinism test:** compress with GCC and decompress with Clang, across -O0 and -O2, x86-64 and arm64. Assert byte-identical output and successful round trip.
5. **CI matrix:** ASan + UBSan with `-fno-sanitize-recover=all` on the full test corpus ([Serebryany 2012](https://www.usenix.org/conference/atc12/technical-sessions/presentation/serebryany); [Clang UBSan](https://clang.llvm.org/docs/UndefinedBehaviorSanitizer.html)); add `unsigned-integer-overflow` and `implicit-conversion` as a review aid, since they are not UB and are omitted by default. Also run MSan where feasible. Do not time sanitizer builds.
6. **Fuzz targets** ([libFuzzer](https://llvm.org/docs/LibFuzzer.html)):
   - decoder with arbitrary compressed bytes;
   - FASTA, PDB and mmCIF parsers with arbitrary bytes;
   - round-trip: decompress(compress(x)) == x, aborting on mismatch.
   Seed with real and malformed files plus the empty file. Report trials, duration and seeds ([Klees 2018](https://doi.org/10.1145/3243734.3243804)). Since libFuzzer is in maintenance mode and AFL's Google repository is archived, record the tool and version used.
7. **Defensive decoder rules (engineering judgement, uncited):** treat all header fields as hostile; use checked arithmetic for sizes; enforce a maximum output size and maximum expansion ratio to prevent decompression bombs; bounds-check every back-reference; validate before allocating; return error codes without `abort()` on bad input; make a magic and version check; add a content checksum; do not use `strcpy` or `sprintf`, or unchecked `fscanf`. Ship seed crashes as regression tests.
8. **Report in the paper:** sanitizer and fuzz results, tool versions, CPU-hours, and bugs found and fixed. These count as evidence that the benchmark is not measuring a buggy codec.

### Inferences

- A compressor with an unsafe memory bug can produce wrong sizes silently, for example via an out-of-bounds read that happens to help prediction, and in a decoder-side parallel path it won't round-trip reliably. So software quality is also a validity issue for the benchmark, in addition to a security one.
- Klees et al.'s statistical guidance applies when you compare fuzzers. For a codec, you're asserting absence of found bugs under stated effort, so report effort honestly and avoid implying correctness.
- `-ffp-contract=off` addresses only FMA contraction, and readers tend to treat it as a full determinism guarantee. Reporting the cross-platform test is what makes the claim verifiable.

### Gaps

- I found no peer-reviewed paper specifically on defensive parsing for scientific file formats, so section 7's parsing rules are unsupported engineering guidance. Language-theoretic security literature may fit but was not verified here.
- Miller 1990, Goldberg 1991, Wang 2013 and Stepanov 2015 were verified for existence only.
- I did not verify any statement that `libm` functions differ across platforms for a specific function; this should be tested rather than assumed, and is the purpose of Recommendation 4.
- ISO's own catalogue page was not accessible, so standard publication dates rest on WG14's page and secondary sources.

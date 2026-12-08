# Marker ascertainment, genetic-length thresholds, and model identifiability in Platt, Harris, and Tishkoff (*Science*, 2026)

**1. Marker ascertainment.** A modern SNP panel erased a simulated 50% X depletion in IBDmix. Restoring only fossil-private homozygotes (−1.99568 LOD per woman) moved X:A from 1.005 to 0.418, close to the realized diploid truth of 0.435. **2. Sequenced genomes.** In 73 NYGC women, restoring callable fossil-private SNPs at effective 0.05 cM brought all three fossil estimates below one (0.705–0.833), with all 95% intervals below 4/3. At the same marker count as the transversion-only set, the uniform mixed-SNP draw gave 1.043, 0.996 and 1.039 for Altai, Chagyrskaya and Vindija. **3. Model identifiability.** The forward mating model admits an equivalent symmetric pairing factor and a paternal reproductive-weight factor `diag(1, 1/6)`. Four reproducible discrepancies concern the reverse mating branch, diploid copy-number clipping, the stated simulation inputs and an upstream missing-tract estimator.

X:A measures the fraction of accessible X sequence covered by called tracts shared with at least two modern women, divided by the corresponding autosomal fraction. [Paper and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/#SD1) · [Article on PubPeer](https://pubpeer.com/publications/91835B5495E57724380A871444D144)

## The density-matched test at both tract-length cutoffs

**Reducing marker count reproduced the rise toward parity at effective 0.05 cM.** In all 12 draw-by-fossil comparisons, the mixed-SNP estimate exceeded the full-restoration estimate, with a paired 95% interval above zero. All 12 paired intervals comparing mixed SNPs with transversions alone included zero. At 50 kb, the primary locally matched draw gave lower ratios than transversions alone for Altai and Chagyrskaya. The other 10 comparisons included zero. The genetic-cutoff result supports marker density as an explanation for much of the observed difference. Agreement at this precision does not establish exact equivalence or exclude error at particular transition sites.

Each mixed-SNP draw added exactly as many sites as the transversion-only arm: **92,038 of 250,747** eligible sites for Altai, **89,867 of 243,815** for Chagyrskaya and **95,063 of 256,955** for Vindija. Draws 01–03 matched counts within chromosome, 10 Mb bin and fossil alternate dosage, including the local count of homozygous differences that carry the negative IBDmix score. Draw 04 sampled uniformly from the full pool and matched the genome-wide count alone. Sampling was without replacement and fixed before scoring. All arms retained the original genotype rows.

| Cutoff | Fossil | Full restoration | Transversions only | Draw 01 | Draw 02 | Draw 03 | Draw 04 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0.05 cM | Altai | 0.833 | 1.037 | 0.999 | 1.037 | 1.046 | 1.043 |
| 0.05 cM | Chagyrskaya | 0.705 | 1.002 | 1.020 | 1.031 | 0.986 | 0.996 |
| 0.05 cM | Vindija | 0.833 | 1.098 | 1.066 | 1.192 | 1.061 | 1.039 |
| 50 kb | Altai | 1.392 | 1.708 | 1.620 | 1.688 | 1.686 | 1.714 |
| 50 kb | Chagyrskaya | 1.321 | 1.760 | 1.642 | 1.660 | 1.747 | 1.681 |
| 50 kb | Vindija | 1.474 | 1.836 | 1.766 | 1.810 | 1.781 | 1.741 |

**Draw 01 minus transversions only.** Paired changes use unrounded X:A ratios and their 95% genomic-window intervals.

| Fossil | Effective 0.05 cM | 50 kb |
|---|---:|---:|
| Altai | -0.039 [-0.111, +0.030] | -0.089 [-0.178, -0.001] |
| Chagyrskaya | +0.018 [-0.082, +0.119] | -0.118 [-0.223, -0.025] |
| Vindija | -0.032 [-0.150, +0.082] | -0.070 [-0.169, +0.023] |

The primary matched draw used seed 2026120701. The other local draws used 2026120702 and 2026120703, and the uniform draw used 2026120704. The spread across local draws measures variation due to site choice. The paired 95% intervals resample the same 10 Mb windows for both arms, conditional on their chosen sites. The experiment uses existing genotype calls, so it cannot independently measure ancient-DNA damage at individual loci.

## What changed in the 73 sequenced women?

| Fossil | At the paper’s 50 kb cutoff, original → restored [95% interval] | At effective 0.05 cM, original → restored [95% interval] |
|---|---:|---:|
| Altai | 1.719 → 1.392 [1.029, 1.774] | 1.081 → 0.833 [0.492, 1.204] |
| Chagyrskaya | 1.797 → 1.321 [0.958, 1.760] | 1.387 → 0.705 [0.457, 0.962] |
| Vindija | 1.894 → 1.474 [1.097, 1.931] | 1.442 → 0.833 [0.543, 1.139] |

All six paired reductions had 95% intervals below zero. At 50 kb, all three restored point estimates exceeded 1 and their intervals included 4/3. At effective 0.05 cM, all three estimates fell below 1 and their intervals excluded 4/3. Only Chagyrskaya’s entire interval fell below 1. Each comparison in the table holds the cutoff fixed. The genetic cutoff uses two-thirds of female X map distances and is applied separately to each woman’s tract.

Adding only sites absent from the **actual deposited catalog** gave effective-cutoff ratios of **0.829, 0.712 and 0.842**. Some reconstructed tract spans covered long exclusions. Clipping the numerator to the same accessible bases as the denominator gave **0.830, 0.667 and 0.803** for the full restoration. These are two separate sensitivity checks. [Deposited sites and masks](https://doi.org/10.5281/zenodo.17944925)

Each added SNP passed both the strict 1000 Genomes accessibility mask and the specimen’s filter. The fossil carried a polarized alternate at depth ≥10 and genotype quality ≥30. All 73 NYGC women had a positive diploid 0/0 call at depth ≥10 and genotype quality ≥20. “Private” means absent in this observed cohort. Original NYGC GATK gVCFs independently corroborated the DRAGEN calls at four restored Altai sites, two each on chr22 and X, for **292/292 person-site confirmations**. The check covers four loci. [Modern WGS and DRAGEN release](https://registry.opendata.aws/ilmn-dragen-1kgp/)

## What changed in the 43-woman subgroup?

The same tract calls were re-aggregated in the 15 ESN, 14 MSL and 14 YRI women from the NYGC cohort. Each comparison uses the same 43 women and requires support from at least two of them. Site discovery and genotype scoring used the full 73-woman cohort.

| Cutoff | Fossil | Original X:A | Restored X:A [95% interval] | Paired change [95% interval] |
|---|---|---:|---:|---:|
| Effective 0.05 cM | Altai | 1.213 | 0.902 [0.501, 1.353] | −0.310 [−0.583, −0.039] |
| Effective 0.05 cM | Chagyrskaya | 1.220 | 0.669 [0.380, 0.998] | −0.552 [−0.838, −0.323] |
| Effective 0.05 cM | Vindija | 1.356 | 0.813 [0.530, 1.109] | −0.543 [−0.785, −0.309] |
| 50 kb | Altai | 1.720 | 1.415 [1.005, 1.869] | −0.305 [−0.513, −0.091] |
| 50 kb | Chagyrskaya | 1.715 | 1.178 [0.814, 1.595] | −0.537 [−0.857, −0.243] |
| 50 kb | Vindija | 1.867 | 1.397 [1.029, 1.847] | −0.470 [−0.870, −0.067] |

All six paired intervals for the change lie below zero. At effective 0.05 cM, the restored Altai interval (0.501–1.353) includes 4/3. This exploratory analysis measures sensitivity to cohort composition. The 43 women overlap the full cohort, and individual Eurasian ancestry was unmeasured. Differences use unrounded ratios. [Subgroup measurements and methods](audit2/publication/cohort-and-figure-response.md)

## Known-truth and same-person controls

| Imposed X pulse ÷ autosomal pulse | Realized diploid X:A | All-site WGS | Modern 258-person catalog | Modern 1,008-person catalog |
|---|---:|---:|---:|---:|
| 1.0 | 0.850 | 0.676 | 1.001 | 1.068 |
| 0.5 | 0.435 | 0.467 | 1.005 | 1.062 |

The simulation used 823 targets, 73 focal women and 258 reference women. Across 48 autosomal and 48 X windows with eight genealogical replicates each, both panels largely erased the response to halving the X pulse. In the depleted scenario, the 258-person filter increased absolute error against realized diploid truth by **0.538 [0.265, 0.672]**. At equal input the difference was **−0.023 [−0.341, 0.383]**. The model imposed a smaller pulse, so it tests recovery of depletion without identifying its evolutionary cause.

On the same depleted genealogies, deleting only fossil-private **homozygotes** raised the all-site estimate from **0.467 to 0.846**. Deleting only private heterozygotes changed it by **0.00087**. Restoring private homozygotes to the 258-person panel lowered **1.005 to 0.418**. At the audited settings fossil 1/1 versus modern 0/0 scored **−1.99568 LOD per woman**, and fossil 0/1 versus modern 0/0 scored zero. Chen et al. explicitly describe retaining archaic-only alternate sites. The sensitivity concerns the markers supplied to the caller. The simulated filtering rules approximate modern discovery. In two audited intervals, thousands of actual deposited SNPs were fixed among the 258 reference individuals. [Chen et al., IBDmix methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805117/) · [Native source used](https://github.com/PrincetonUniversity/IBDmix/tree/6a9d4bc67dcaf602e65cac0fa6191e1e7a1291ef)

In a separate **eight-woman SGDP** comparison at 50 kb, restricting unchanged WGS genotypes to the exact deposited SNP positions moved X:A **0.876 → 1.536**, **0.219 → 1.622** and **0.351 → 1.625**. The women represented eight populations, including two southern African groups. The simulation and NYGC restoration establish that the effect can arise outside SGDP. They leave room for sample size or genotype errors to affect the magnitude in SGDP. [SGDP](https://doi.org/10.1038/nature18964)

## Which replication could the authors perform?

The 2026 array cohort comprised **37 !Xoo, 21 Ju|’hoansi and 15 Chabu women**. The NYGC comparison used different women from ESN, GWD, LWK, MSL and YRI. The earlier Fan/Harris WGS collection does include all three original populations, with **15 people per population** before kinship filtering. Harris Table S1 retained **15, 12 and 12**, respectively, counting both sexes. NIH lists 72 women in the full 180-person cohort. The public records reviewed did not establish target-population female counts, individual overlap with the array participants, or the availability of invariant-site genotypes on non-PAR X. The documented controlled release lists a joint VCF. [Fan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10568978/) · [Harris Table S1, p. 12](https://ars.els-cdn.com/content/image/1-s2.0-S0960982223013155-mmc1.pdf#page=12) · [NIH WGS release manifest](https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs003096/phs003096.v1.p1/manifest/)

The discriminating comparison would use the **same eligible WGS women** at deposited sites, at all callable sites and with fossil-private homozygotes restored. It would report both tract cutoffs, the number of informative women per population, and matched-size calibration for the two-woman support rule. The original array alone cannot establish individual homozygous-reference genotypes at unassayed sites absent from the imputation reference.

## Other reproducibility findings

| Item | Verified observation | What it establishes |
|---|---|---|
| Forward 6:1 reproductive model | With rows and columns ordered resident, hybrid, the successful-pair weights are proportional to `[[7, 2], [12, 7]] = [[7, 12], [12, 42]] × diag(1, 1/6)`. The left factor `[[7, 12], [12, 42]]` is symmetric and varies by pairing type. | Sixfold lower hybrid-male reproductive success gives identical successful-pair probabilities in this parameterization. Partial hybrid-male subfertility is one possible post-mating reproductive asymmetry, directly relevant to Table 1. Historical fertility remains unmeasured. With fixed reproductive contributions, 6:1 female-to-male founder donor fractions and equal sex-group sizes give 26/21 ≈ 1.2381. |
| Reverse branch, Fig. S3A | The released branch gives one mixed pairing a 1/2 acceptance probability where an exclusive branch gives 1/7. Over 2,500 generation-14 replicates, the mean changed from 0.5513 to **0.2146**. | Correcting the branch strengthens simulated depletion of Neanderthal ancestry in modern humans. Fig. 1 estimates modern-human ancestry in Neanderthals. The branch repair leaves the forward model and its factorization unchanged. |
| Perturbation, Fig. S2B | Under nonzero perturbation, an expected diploid copy count of two can produce at most one. With one explicit ploidy-normalized repair, the forward mean changed from 1.3904 to 1.4791. | The published bands agree with the saved notebook output. Original cached arrays would be needed to establish exact plot provenance. |
| Simulation inputs | Supplement p. 2 describes 500,000 individuals per sex and 3% initial ancestry. The released primary code and Fig. S2A caption use 2,500 per sex and 5%. | A 200-fold population-size discrepancy and a separate 3% versus 5% discrepancy. |
| Missing-length estimator | The 2023 script uses a partial first moment where the number of missing tracts requires a conditional mean. For exponential rate r and threshold t, the latter divides by 1 − exp(−rt). | The upstream short-tract calculation changes. Propagation into the 2026 X:A ratios remains unestablished. |
| Tables 2 and S1 | Assuming common weights and Combined = union, 73/312 tested hg19 track combinations were feasible in all fossils within rounding on the published specimen masks. All 73 required >1× enrichment on multiply annotated bases and 71/73 required >2× in Chagyrskaya. | These are conditional lower bounds. The exact feature BED files, pooling rules and table-generation code would identify the relevant design. |

[2026 supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/#SD1) · [Simulation concept DOI](https://doi.org/10.5281/zenodo.17944779) · [Tagged simulation release](https://doi.org/10.5281/zenodo.18601188) · [Harris et al. and upstream estimator](https://pmc.ncbi.nlm.nih.gov/articles/PMC10841429/)

## Data and verification

The archived report, analysis code and measurements are available in [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.24961536) and the [GitHub release](https://github.com/r3l1c7/neanderthal-xa-audit/releases/tag/v1.0.0).

- **Density controls:** [genome-wide ratios](audit2/tiebreaker/density/ratios.tsv), [paired differences](audit2/tiebreaker/density/paired-contrasts.tsv), [matching strata](audit2/tiebreaker/density/matching-strata.tsv) and [10 Mb window counts](audit2/tiebreaker/density/coverage-windows.tsv.gz).
- **Initial restoration and known truth:** [paired empirical ratios](audit2/tiebreaker/restoration/paired-ratios.tsv), [clipped estimates](audit2/tiebreaker/restoration/mask-clipped-ratios.tsv), [simulation results](audit2/tiebreaker/simulation/results.md) and [native single-site scores](audit2/tiebreaker/native-mechanism-lods.tsv).
- **Additional checks:** [SGDP site contrast](audit2/followup/site-selection-contrasts.tsv), [model and code checks](audit2/publication/secondary-evidence.txt), and [annotation overlap certificates](audit2/annotations/strict-overlap-certificates.tsv).
- **Verification:** [recalculate the reported ratios](VERIFY.md).

## Question for the authors

In the same eligible sequenced women from the !Xoo, Ju|’hoansi and Chabu populations, does the X:A excess persist when the analysis moves from deposited markers to all callable sites, including fossil-private homozygotes, at each tract cutoff? A precise result above 4/3 would support the paper’s empirical interpretation. A comparable decline would extend the ascertainment finding to the study populations. Wide intervals would leave the magnitude unresolved. [Original-population WGS collection, phs003096](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003096.v1.p1)

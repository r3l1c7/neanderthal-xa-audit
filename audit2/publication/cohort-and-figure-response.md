# What a correction to Fig. S3A would settle

Correcting the reverse mating branch strengthens simulated depletion. In 2,500 generation-14 replicates, mean X:A moved from 0.5513 to 0.2146. The correction warrants revisiting the paper’s description of the simulated effect as “not as extreme.” The paper also invokes depletion in functional regions when discussing Faster-X. Whether the corrected simulation accounts for the observed magnitude requires a quantitative comparison. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/) · [Model reconstruction](https://github.com/r3l1c7/neanderthal-xa-audit/blob/21e81daf75522cee41f22147d0ed2e0b4fd29a93/audit2/publication/secondary-evidence.txt)

Fig. S3A models Neanderthal ancestry entering modern humans. The empirical headline concerns modern-human ancestry in Neanderthal fossils. Correcting the reverse simulation leaves open two questions. How sensitive is the empirical X excess to marker ascertainment in the study populations? Which observations distinguish behavioral preference from differential reproductive success? The published forward model permits a symmetric pairing factor followed by sixfold lower hybrid-male reproductive weight, giving exactly the same distribution of successful parental pairs. This identifies an alternative explanation and supplies no direct measurement of historical male fertility. [Published audit](https://github.com/r3l1c7/neanderthal-xa-audit/tree/21e81daf75522cee41f22147d0ed2e0b4fd29a93)

## Exploratory within-cohort check

I re-aggregated the existing NYGC calls in 43 women from ESN (15), MSL (14) and YRI (14). The original and restored arms use the same women, fossil masks, genomic windows and two-woman support requirement. The restoration sites and genotype scoring were determined in the full 73-woman analysis. Restricting support to the 43 women leaves those choices fixed. I first reproduced the archived full-cohort covered bases for every chromosome window, fossil, arm and cutoff used here. [Full-cohort measurements](https://github.com/r3l1c7/neanderthal-xa-audit/tree/21e81daf75522cee41f22147d0ed2e0b4fd29a93/audit2/tiebreaker/restoration)

| Cutoff | Fossil | Original X:A | Restored X:A [95% interval] | Paired change [95% interval] |
|---|---|---:|---:|---:|
| Effective 0.05 cM | Altai | 1.213 | 0.902 [0.501, 1.353] | −0.310 [−0.583, −0.039] |
| Effective 0.05 cM | Chagyrskaya | 1.220 | 0.669 [0.380, 0.998] | −0.552 [−0.838, −0.323] |
| Effective 0.05 cM | Vindija | 1.356 | 0.813 [0.530, 1.109] | −0.543 [−0.785, −0.309] |
| 50 kb | Altai | 1.720 | 1.415 [1.005, 1.869] | −0.305 [−0.513, −0.091] |
| 50 kb | Chagyrskaya | 1.715 | 1.178 [0.814, 1.595] | −0.537 [−0.857, −0.243] |
| 50 kb | Vindija | 1.867 | 1.397 [1.029, 1.847] | −0.470 [−0.870, −0.067] |

Changes use unrounded ratios. The 95% intervals use 10,000 paired resamples of 10 Mb windows within X and autosomes. All six paired intervals lie below zero. The genetic-cutoff Altai interval for the restored ratio includes 4/3. These results establish that the restoration effect persists when support is restricted to these three populations. Individual Eurasian ancestry was unmeasured, and the subset overlaps the full cohort. Chen et al. explicitly analyzed autosomes only, so their published calls cannot supply a corresponding chrX mask. Even a separately generated X-inclusive mask would test sensitivity to *detected* overlapping tracts. [Chen et al., whole-genome sequence methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805117/)

## Question for the authors

In eligible sequenced women from the !Xoo, Ju|’hoansi and Chabu populations, how do X:A and its paired uncertainty change between deposited sites, all callable sites and restored fossil-private homozygotes at each tract cutoff? Please report participant overlap with the array study, the number of eligible women per population, evidence of callable reference genotypes on non-PAR X, and the effect of sample size on the two-woman sharing rule. A stable excess above 4/3 with adequate precision would support the robustness of the reported signal. A comparable decline would extend the observed ascertainment sensitivity to the study populations. Wide intervals would leave the magnitude unresolved. The exact Table 2/S1 annotation intervals and pooling code would allow the functional-depletion argument to be tested separately. [Original-population WGS study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10568978/) · [Published specimen masks](https://doi.org/10.5281/zenodo.17944925)

# Known-truth test of modern marker ascertainment

## What the ratios measure

The input parameter is the probability that a Neanderthal lineage traces back through a human-to-Neanderthal pulse at 250,000 years. The equal-pulse scenario sets this probability to 3% on both X and autosomes. The depleted-X scenario sets X to 1.5% and keeps autosomes at 3%. The second model specifies a depleted copy-level ancestry fraction directly. It does not simulate a fitness coefficient, reproductive preference or viability mechanism.

For a fossil, the copy-level truth counts both introgressed homologs and divides by two. The diploid-footprint truth counts a base once if either homolog is introgressed. Each is divided by the same group-specific analyzed core length. The called footprint is the fraction of that length covered by IBDmix tracts from at least two distinct focal women. Because the called footprint is a union over a diploid fossil, the primary accuracy comparison uses realized diploid truth. We also compare against realized copy truth and against the input pulse ratio. An equal input pulse can produce a realized diploid ratio below one.

## Design

The 96 physical GRCh37 windows, masks, sex-specific assumptions, recombination maps, mutation model, structured modern demography and seeds come from the archived 823-target experiment. Each of 48 autosomal and 48 non-PAR X windows covers 2 Mb. Each window is simulated eight times with a seed of base_seed + 7919 × replicate, and the central 1.8 Mb is scored. Each chromosome compartment contributes 691.2 Mb per fossil. The denominator is physical core length in all arms. The masks affect per-site LOD evidence during calling. All 73 focal target women, 258 reference women, 750 auxiliary target women, four Altai-age diploid founders and the two later diploid fossils are sampled on each tree sequence. The Altai shared-grandmother pedigree and its matched outbred control reuse the original gene-dropping procedure. Chagyrskaya and Vindija use their directly sampled homologs.

Within a scenario the genealogy, mutations, masks, focal genotypes and fossil are identical across site sets. Across scenarios X uses the same seeds, genomic windows and pedigree procedure, with the single pulse parameter changed. The X trees can diverge after the changed event. Both scenarios reuse all 384 autosomal window-replicates exactly. Across the two scenarios there are 1,152 unique generated window-replicates. The scripts read the public simulation model in its original location. The depleted-X function substitutes a single 0.015 constant in the pulse event and explicitly verifies the realized demography object before drawing conclusions.

## Site sets

| Table arm | Eligibility for scoring |
| --- | --- |
| full | A variant across the 73 focal women plus the focal fossil. This includes fixed differences between the groups and omits rows invariant across the analyzed participants. |
| ref_poly | A variant among 258 reference women, using exact focal WGS genotypes. This matches the earlier matched_WGS definition if all reference polymorphisms are emitted by Beagle. The archived program maps every emitted position to the input reference. All per-window reference counts, emitted counts, archived calls and truth are verified here. The archive retains the scoring tables and discards temporary Beagle VCFs. Direct byte comparison of those original site lists is therefore unavailable. |
| full_intersect_ref | A full-arm row that is also polymorphic among the 258. Removing rows from full has a slightly different definition from rebuilding the table from the reference catalogue. |
| full_drop_hom / full_drop_het / full_drop_both | Starting from full, remove only fossil 1/1, only fossil 0/1, or both classes at which the allele coded 1 is absent from all 73 focal and all 258 reference women. |
| ref_add_hom / ref_add_het / ref_add_both | Starting from the 258-woman catalogue, add only those same fossil-private categories. |
| catalog1008 | A variant across the 258 reference plus 750 auxiliary women, without using the focal women or fossil for discovery. |
| full_intersect_catalog1008 | A full-arm row also discovered in those 1,008 women. |
| catalog1008_add_hom | Starting from the 1,008-person catalogue, restore only fossil 1/1 differences at which all 1,008 discovery women and 73 focal women carry 0/0. |

The binary mutation model starts with allele 0 at every site. A derived allele absent among the sampled modern women can still exist elsewhere. The 1,008-person discovery sample is disjoint from the 73 focal women and contains additional representatives of the modeled modern target populations. The 258- and 1,008-person catalogues are simulated ascertainment proxies. Their construction does not reproduce every site in the deposited empirical catalogue. Each arm uses the true, unimputed genotypes of the same focal women. Beagle was run in the archived study design, and the saved full_WGS and matched_WGS results are the parity controls for this experiment.

The native gt_lods executable directly checks the single-site scores with 73 identical focal genotypes. The recovered opposite-homozygote case gives a LOD of −1.99568 at fossil 1/1 versus all modern 0/0, and symmetrically at fossil 0/0 versus all modern 1/1. Fossil heterozygotes at modern-fixed positions yield zero. A separate polymorphic-modern control uses 73 focal heterozygotes versus fossil 1/1 and yields +0.00432 LOD per woman. The source implementation retains opposing-homozygote evidence at rows below the minor-allele cutoff and inside the short BED masks. The site counts also record the reverse modern-fixed-derived orientation separately. Adding or deleting a zero-LOD row can still alter a native exclusive interval endpoint, since IBDmix can use the next row coordinate.

## Calling and uncertainty

Each of 12 arms uses the existing official IBDmix executable, LOD threshold 4 and default error parameters. Each segment must span at least 50 kb before trimming to the core. Duplicate intervals from one focal individual cannot supply the required support of two distinct individuals. A true-positive base is called and falls within the true diploid footprint. A false-positive base is called outside that footprint. Sensitivity divides true positives by all true footprint bases. The false-positive rate divides false positives by all analyzed bases outside the true footprint (FP + TN). Precision divides true positives by all called bases. The output checks the identity called fraction = truth fraction × sensitivity + (1 − truth fraction) × false-positive rate in each group.

The equal-footprint diagnostic also substitutes the pooled true prevalence from X and autosomes into that identity for each chromosome group. It then takes the X-to-autosome ratio of the two standardized call fractions. This calculation holds truth prevalence constant while allowing sensitivity and false-positive rate to differ.

The signed error is called X:A minus true X:A. Absolute error is its magnitude. For a paired absolute-error contrast below zero, the first method is closer to the chosen truth. Bootstrap intervals use 4,000 common draws with seed 619833. Within X and autosomes, 48 physical windows are sampled with replacement independently, holding all eight genetic replicates, fossils and scoring arms of each selected window together. Estimates and both sides of every contrast are recalculated within the same draw. Intervals describe uncertainty across this finite physical-window design, conditional on its demographic model, masks and samples. Per-replicate results also measure absolute error for each of eight separate 96-window estimates, against each replicate's own realized truth, then average these errors. A bootstrap draw with an undefined per-replicate A denominator is excluded from that secondary contrast, and the finite-draw count is reported. The primary ratios pool all eight replicates before division. Wherever reported, the three-fossil result sums base counts across Altai with the half-sibling pedigree, Chagyrskaya and Vindija before forming ratios. These related fossils share the simulated early history and are kept together in the bootstrap.

## Reproduction and files

The [verification guide](../../../VERIFY.md) describes how to recompute the reported ratios from the archived block measurements. During the original Ubuntu run, expanded_sets.py generated each block, summarize.py pooled the measurements, check_repeat.py tested repeatability and write_results.py generated the results document. Completed block files are atomically committed, with the 258 and 1,008 results saved separately so either can resume. The buffered runner reuses exact masks across site arms and removes mask intervals containing no simulated site. Independent reruns compare the original serializer and current buffer path.

| Output | Contents |
| --- | --- |
| results.md | Interpretation and selected tables |
| summary.tsv | Chromosome ratios, component rates, signed and absolute errors with 95% paired-window bootstrap intervals |
| paired-contrasts.tsv | Site-set changes and differences in absolute errors against diploid, copy and pulse targets |
| pulse-response.tsv | Change in each arm and realized X:A between the two pulse scenarios |
| components.tsv | Raw true, called, true-positive, false-positive, true-negative and false-negative bp, per chromosome group |
| site-counts.tsv | Counts of gained and lost sites and private homozygous and heterozygous alleles, across full 2 Mb windows |
| replicate-errors.tsv / replicate-error-contrasts.tsv | Accuracy for individual simulation replicates and mean absolute-error contrasts |
| all-block-results.tsv.gz | All original per-window, per-replicate and per-fossil measurements. Autosomes appear once. |
| validation.json / repeat-check.tsv / input-code-sha256.tsv | Archive and manifest checks, exact deterministic reruns, versions and input hashes |
| native-private-lods.tsv | Fixed-genotype positive and negative controls from the official LOD executable |

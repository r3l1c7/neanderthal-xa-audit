# Density-matched all-SNP controls

These controls change which restored rows enter the caller. Each run retains every original GT row for the same 73 women. The pools consist of previously recovered, high-quality, polarized fossil-derived sites at which all 73 women have independent homozygous-reference evidence. The genotype table adds one sorted row per selected site, preserving the fossil's observed dosage and writing 0 for each woman.

## Sampling

Seeds were recorded in preregistered-seeds.txt. All selections were saved before native scoring. The source restoration's transversion subset sets the target number of added sites, excluding the unchanged baseline rows. Strata use GRCh37 positions in half-open 10,000,000-base windows and doses 1 and 2.

| Fossil | All restored SNPs available | Rows per draw | Fossil homozygous derived in each locally matched draw |
| --- | ---: | ---: | ---: |
| Altai | 250,747 | 92,038 | 57,166 |
| Chagyrskaya | 243,815 | 89,867 | 59,214 |
| Vindija | 256,955 | 95,063 | 57,791 |

local1 is the prespecified primary. local2 and local3 repeat its design with independent seeds. Each uniformly samples without replacement within every fossil, chromosome, 10 Mb window and dosage. global1 uniformly samples without replacement across all eligible sites of each fossil, meeting its exact genome-wide target. Both transitions and transversions can be drawn. The draw labels, PCG64 seeds, ordering and seed-stream specification are in manifest.json. matching-strata.tsv and matching-by-chromosome.tsv record the observed counts. draw-verification.tsv records hashes of the selected GRCh37 positions, and calls/chr*.*/draws.npz gives the sorted zero-based indices in the corresponding archived pool.

## Calling and measurement

The same native Windows build of IBDmix produced every new tract run. Initial runs used ordinary temporary GT files. stream_control.py delivers the identical bytes through bounded Windows pipes for subsequent runs, limiting disk traffic. On Altai chromosome 22, both local1 and global1 produced byte-identical tract files through the two input routes. Both routes read the unchanged genotype table, verify its header, original row count and SHA-256, and interleave the selected rows in genomic order. Each run uses its original chromosome- and fossil-specific mask, a LOD threshold of 4, minor allele count parameter 1, archaic error 0.01, modern error maximum 0.0025 and error proportion 2. All 73 samples are included, with the fossil in column five. Altai chromosome 22 and X full-restoration and transversion calls are repeated as cross-platform checks against archived raw tracts, including their ordering and printed LODs.

For each duration rule, the numerator is the number of genomic bases covered by qualifying tracts in at least two distinct women. Genetic tracts must lie within the original GRCh37 map bounds and span at least 0.05 cM, with X map distances multiplied by 2/3. The physical threshold is at least 50,000 bp. X:A divides the X shared fraction by the corresponding pooled autosomal shared fraction. The denominators are the original accessible-base counts.

coverage-windows.tsv.gz contains numerators and denominators at the 10 Mb block level. shared_bp reproduces the original numerator convention. clipped_bp removes overlaps between these same shared spans and the long exclusions used for the denominator. ratios.tsv gives both versions and their 95% percentile intervals. paired-contrasts.tsv reports differences in X:A, always computed as the named arm minus the named comparator. draw-spread.tsv gives each of the three locally matched replicate ratios and their range and sample standard deviation. The single genome-wide draw is reported separately.

The archived bootstrap resamples the 16 X windows and 300 autosomal windows separately, drawing each compartment's original number of windows with replacement. It uses 10,000 draws and seed 779119. An identical window draw applies to every arm in each comparison, so the paired difference interval accounts for their shared genomic data. These are block-bootstrap intervals conditional on a given sample of restored rows. The three matched draws show the additional variation from sampling sites.

## Files and verification

design.py defines the draws, run_control.py runs the stock caller, summarize_control.py calculates block-level coverage, ratios and contrasts, and verify_control.py independently validates membership and input preservation. inputs.tsv records source hashes. selection-verification.json reports a byte-for-byte merge check against the archived implementation using 70,000 original rows. verification.json is written after all native calls and summaries pass their integrity checks. These random subsets control added-site density within the observed high-quality pool. A residual difference between mutation classes can also reflect genomic location or sequence context within a matched stratum.

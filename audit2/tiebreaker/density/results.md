# Density-matched restoration results

All four draws added 92,038 sites for Altai, 89,867 for Chagyrskaya and 95,063 for Vindija. The genome-wide draw samples uniformly within each fossil. The three locally matched draws also preserve the transversion counts in every chromosome, 10 Mb window and fossil dosage class.

At 0.05 cM, reducing the number of restored sites moved X:A toward the transversion-only estimate in all three fossils. All 12 paired intervals comparing the four random draws with transversions include zero. All 12 comparing those draws with full restoration lie above zero. Site density can account for this shift in the observed cohort. The paired intervals show the range of residual differences compatible with these data.

X:A measures the fraction covered by tracts shared by at least two women on X divided by that fraction on pooled autosomes. Brackets show 95% paired-window bootstrap intervals.

## At least 0.05 cM

| Fossil | Full restoration | Transversions | Genome-wide random | Primary local match | Three local draws, min–max |
| --- | ---: | ---: | ---: | ---: | ---: |
| Altai | 0.833 | 1.037 | 1.043 [0.734, 1.352] | 0.999 [0.664, 1.342] | 0.999–1.046 |
| Chagyrskaya | 0.705 | 1.002 | 0.996 [0.748, 1.254] | 1.020 [0.775, 1.266] | 0.986–1.031 |
| Vindija | 0.833 | 1.098 | 1.039 [0.776, 1.306] | 1.066 [0.821, 1.308] | 1.061–1.192 |

| Fossil | Genome-wide minus transversions | Local minus transversions | Genome-wide minus full | Local minus full |
| --- | ---: | ---: | ---: | ---: |
| Altai | 0.005 [-0.062, 0.067] | -0.039 [-0.111, 0.030] | 0.209 [0.063, 0.380] | 0.165 [0.034, 0.320] |
| Chagyrskaya | -0.006 [-0.104, 0.101] | 0.018 [-0.082, 0.119] | 0.292 [0.168, 0.426] | 0.315 [0.173, 0.457] |
| Vindija | -0.059 [-0.156, 0.018] | -0.032 [-0.150, 0.082] | 0.207 [0.088, 0.329] | 0.233 [0.112, 0.350] |

## At least 50 kb

| Fossil | Full restoration | Transversions | Genome-wide random | Primary local match | Three local draws, min–max |
| --- | ---: | ---: | ---: | ---: | ---: |
| Altai | 1.392 | 1.708 | 1.714 [1.316, 2.143] | 1.620 [1.241, 2.031] | 1.620–1.688 |
| Chagyrskaya | 1.321 | 1.760 | 1.681 [1.278, 2.157] | 1.642 [1.249, 2.110] | 1.642–1.747 |
| Vindija | 1.474 | 1.836 | 1.741 [1.382, 2.165] | 1.766 [1.408, 2.196] | 1.766–1.810 |

| Fossil | Genome-wide minus transversions | Local minus transversions | Genome-wide minus full | Local minus full |
| --- | ---: | ---: | ---: | ---: |
| Altai | 0.006 [-0.058, 0.073] | -0.089 [-0.178, -0.001] | 0.322 [0.185, 0.472] | 0.227 [0.117, 0.348] |
| Chagyrskaya | -0.079 [-0.237, 0.070] | -0.118 [-0.223, -0.025] | 0.359 [0.207, 0.530] | 0.321 [0.168, 0.476] |
| Vindija | -0.095 [-0.204, 0.010] | -0.070 [-0.169, 0.023] | 0.267 [0.076, 0.462] | 0.292 [0.096, 0.494] |

At 50 kb, the primary local draw falls below transversions for Altai and Chagyrskaya with paired intervals excluding zero. Both additional local draws for these fossils, and all three genome-wide count-only comparisons, have intervals that include zero.

The intervals resample 16 X and 300 autosomal blocks in 10,000 paired draws. The range across the three local draws measures variation from site sampling separately. The genome-wide count-only control has one draw. Windows share the original denominator definitions, and an accompanying sensitivity analysis clips both numerators and denominators to accessible sequence.

Input hashes and sampling details are in README.md and inputs.tsv. The underlying 10 Mb counts, ratios, and paired contrasts are in coverage-windows.tsv.gz, ratios.tsv, and paired-contrasts.tsv.

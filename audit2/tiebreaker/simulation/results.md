# Which site set recovers known X-to-autosome ancestry?

**Equal input pulse.** Across the three simulated fossils, the realized diploid X:A footprint was 0.850 and copy truth was 0.933. Full WGS called 0.676, the 258-person catalogue called 1.001, and the 1,008-person catalogue called 1.068. The 258-person filter changed absolute error versus diploid truth by -0.023 [-0.341, +0.383] (95% paired window interval).
The paired interval crosses zero, leaving the relative accuracy of these two estimates unresolved in this scenario.

**Half-sized X pulse.** Across the three simulated fossils, the realized diploid X:A footprint was 0.435 and copy truth was 0.483. Full WGS called 0.467, the 258-person catalogue called 1.005, and the 1,008-person catalogue called 1.062. The 258-person filter changed absolute error versus diploid truth by +0.538 [+0.265, +0.672] (95% paired window interval).
The paired interval favors full WGS for recovery of the pooled diploid footprint.

## Recovery against each fossil’s realized truth

The last column is the 258-person absolute error minus full-WGS absolute error against the realized diploid footprint. Negative values favor restriction. The outbred Altai row is a matched pedigree control and is excluded from the pooled result.

| Input copy X:A | Fossil | True copy | True diploid | Full | 258 | 1,008 | Δ absolute error [95%] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | Altai, half siblings | 0.928 | 0.828 | 0.638 | 1.001 | 1.055 | -0.017 [-0.390, +0.389] |
| 1 | Altai, outbred | 0.900 | 0.816 | 0.683 | 1.000 | 1.053 | +0.052 [-0.316, +0.390] |
| 1 | Chagyrskaya | 0.896 | 0.848 | 0.748 | 0.996 | 1.072 | +0.047 [-0.291, +0.373] |
| 1 | Vindija | 0.976 | 0.876 | 0.650 | 1.004 | 1.077 | -0.098 [-0.439, +0.361] |
| 1 | Three fossils pooled | 0.933 | 0.850 | 0.676 | 1.001 | 1.068 | -0.023 [-0.341, +0.383] |
| 0.5 | Altai, half siblings | 0.488 | 0.429 | 0.417 | 1.000 | 1.044 | +0.560 [+0.191, +0.705] |
| 0.5 | Altai, outbred | 0.480 | 0.430 | 0.491 | 0.997 | 1.040 | +0.506 [+0.254, +0.655] |
| 0.5 | Chagyrskaya | 0.470 | 0.450 | 0.587 | 1.005 | 1.070 | +0.418 [+0.142, +0.624] |
| 0.5 | Vindija | 0.491 | 0.427 | 0.400 | 1.009 | 1.074 | +0.554 [+0.170, +0.719] |
| 0.5 | Three fossils pooled | 0.483 | 0.435 | 0.467 | 1.005 | 1.062 | +0.538 [+0.265, +0.672] |

The choice of truth target changes the error. These pooled values subtract each target from the corresponding called ratio.

| Input pulse | Sites | Error vs diploid | Error vs copy | Error vs imposed pulse ratio |
| --- | --- | --- | --- | --- |
| Equal | Full | -0.174 | -0.257 | -0.324 |
| Equal | 258 | +0.151 | +0.068 | +0.001 |
| Equal | 1,008 | +0.218 | +0.135 | +0.068 |
| Half X | Full | +0.031 | -0.016 | -0.033 |
| Half X | 258 | +0.569 | +0.522 | +0.505 |
| Half X | 1,008 | +0.627 | +0.580 | +0.562 |

## What the private sites contribute

A homozygous fossil difference absent from all focal and reference women gives every focal woman −1.99568 LOD. At a heterozygous fossil difference the native likelihood contribution is zero. Changes to zero-score rows can affect the next-row coordinate used at a tract boundary. Each row below changes only the stated eligibility rule. Values pool the three fossils.

| Site set | Equal pulse, called X:A [95%] | Half X pulse, called X:A [95%] |
| --- | --- | --- |
| Full WGS | 0.676 [0.489, 0.930] | 0.467 [0.334, 0.647] |
| Full minus private 1/1 | 0.874 [0.741, 1.041] | 0.846 [0.715, 1.006] |
| Full minus private 0/1 | 0.677 [0.490, 0.932] | 0.467 [0.335, 0.649] |
| Full minus both | 0.875 [0.740, 1.041] | 0.846 [0.715, 1.006] |
| 258-person catalogue | 1.001 [0.866, 1.157] | 1.005 [0.872, 1.161] |
| 258 plus private 1/1 | 0.611 [0.441, 0.841] | 0.418 [0.287, 0.589] |
| 258 plus private 0/1 | 1.001 [0.866, 1.157] | 1.005 [0.872, 1.161] |
| 258 plus both | 0.611 [0.441, 0.841] | 0.418 [0.287, 0.589] |
| Full ∩ 258 | 1.003 [0.868, 1.161] | 1.007 [0.873, 1.164] |
| 1,008-person catalogue | 1.068 [0.927, 1.228] | 1.062 [0.925, 1.219] |
| Full ∩ 1,008 | 1.070 [0.928, 1.231] | 1.065 [0.926, 1.221] |
| 1,008 plus private 1/1 | 0.677 [0.493, 0.922] | 0.452 [0.325, 0.625] |

**Equal pulse.** The full-to-258 shift was +0.325 [+0.116, +0.494]. Removing only private homozygotes from full shifted the ratio by +0.198 [+0.012, +0.356], and removing only private heterozygotes shifted it by +0.00125 [-0.00004, +0.00462]. Restoring only private homozygotes to the 258-person set shifted the ratio by -0.389 [-0.557, -0.191]. These interventions use different starting marker sets.

**Half X pulse.** The full-to-258 shift was +0.538 [+0.384, +0.685]. Removing only private homozygotes from full shifted the ratio by +0.379 [+0.231, +0.514], and removing only private heterozygotes shifted it by +0.00087 [-0.00002, +0.00319]. Restoring only private homozygotes to the 258-person set shifted the ratio by -0.587 [-0.737, -0.435]. These interventions use different starting marker sets.

## True and false coverage

TP and FP are megabases summed across the three modeled fossils, which share genealogies. Sensitivity is TP divided by true footprint bp. FPR is FP divided by all non-footprint bp. Total analyzed sequence covers 2,073.6 Mb per compartment when pooling fossils. The detailed table includes FN and TN.

| Pulse | Sites | X TP / FP (Mb) | A TP / FP (Mb) | Sensitivity X / A | FPR X / A |
| --- | --- | --- | --- | --- | --- |
| Equal | Full | 10.66 / 9.39 | 20.04 / 9.63 | 17.4% / 27.8% | 0.5% / 0.5% |
| Equal | Full − hom | 33.62 / 345.59 | 42.01 / 391.65 | 54.9% / 58.2% | 17.2% / 19.6% |
| Equal | Full − het | 10.66 / 9.39 | 20.03 / 9.57 | 17.4% / 27.8% | 0.5% / 0.5% |
| Equal | 258 | 35.40 / 695.00 | 45.22 / 684.81 | 57.8% / 62.7% | 34.5% / 34.2% |
| Equal | 1,008 | 38.37 / 709.91 | 46.24 / 654.56 | 62.6% / 64.1% | 35.3% / 32.7% |
| Equal | 258 + hom | 9.27 / 8.46 | 19.70 / 9.30 | 15.1% / 27.3% | 0.4% / 0.5% |
| Half X | Full | 5.69 / 8.15 | 20.04 / 9.63 | 18.1% / 27.8% | 0.4% / 0.5% |
| Half X | Full − hom | 18.13 / 348.53 | 42.01 / 391.65 | 57.8% / 58.2% | 17.1% / 19.6% |
| Half X | Full − het | 5.69 / 8.15 | 20.03 / 9.57 | 18.1% / 27.8% | 0.4% / 0.5% |
| Half X | 258 | 19.76 / 713.65 | 45.22 / 684.81 | 62.9% / 62.7% | 34.9% / 34.2% |
| Half X | 1,008 | 21.51 / 722.94 | 46.24 / 654.56 | 68.5% / 64.1% | 35.4% / 32.7% |
| Half X | 258 + hom | 5.52 / 6.59 | 19.70 / 9.30 | 17.6% / 27.3% | 0.3% / 0.5% |

Under the half-X pulse, false positives made up 97.3% of called X bp and 93.8% of called autosomal bp for the 258-person catalogue. The corresponding full-WGS shares were 58.9% and 32.5%. The catalogue ratio is therefore strongly influenced by coverage outside introgressed sequence in both compartments.

## Response to genuine X depletion

The input X pulse fell from 3% to 1.5% with identical autosomal data. Each entry is the depleted scenario minus the equal scenario. The bootstrap holds the physical windows, seeds and specimen grouping together across scenarios.

| Estimator | Change in X:A [95%] |
| --- | --- |
| Realized diploid footprint | -0.414 [-0.593, -0.270] |
| Realized copy truth | -0.450 [-0.653, -0.288] |
| Full calls | -0.209 [-0.355, -0.096] |
| 258-person calls | +0.004 [-0.019, +0.028] |
| 1,008-person calls | -0.005 [-0.030, +0.017] |
| 258 plus private 1/1 calls | -0.194 [-0.337, -0.076] |

## Accuracy across eight repeated 96-window experiments

Each replicate gets its own realized diploid target before calculating absolute error. The final column counts repeats in which the restricted catalogue had smaller absolute error than full. Intervals for the mean error difference use physical-window bootstrap draws that keep all eight repeats.

| Pulse | Catalogue | Catalogue mean error | Full mean error | Difference [95%] | Catalogue closer |
| --- | --- | --- | --- | --- | --- |
| Equal | 258 | 0.418 | 0.247 | +0.171 [-0.150, +0.491] | 3 / 8 |
| Equal | 1,008 | 0.417 | 0.247 | +0.171 [-0.152, +0.506] | 3 / 8 |
| Half X | 258 | 0.537 | 0.175 | +0.362 [+0.147, +0.575] | 2 / 8 |
| Half X | 1,008 | 0.596 | 0.175 | +0.421 [+0.177, +0.619] | 2 / 8 |

This experiment tests whether a caller recovers a known X deficit under the specified demography and ascertainment. The imposed X pulse represents a depleted starting fraction. Distinguishing faster-X selection, mating patterns and other causes of a real historical difference requires evidence beyond these two parameter settings. The deposited human marker catalogue can contain sites monomorphic among the 258 selected reference women. The independent 1,008-person discovery proxy gives a sensitivity check on that sampling assumption.

All 6,144 archived neutral full and matched rows were checked per window, seed and fossil against 11 fields. The original neutral point estimates and bootstrap limits were independently reproduced for calls, diploid and copy truth, sensitivity and FPR. Exact inputs, native LOD checks, component counts and code are listed in [Methods](methods.md).

"""Reproduce the final-generation S3A 6:1 band with and without the branch correction.

Runs the notebook's zero-perturbation inheritance and parent rejection rules.
Each replicate gets an independent deterministic seed. Numba compiles the loops.
"""
import argparse
from pathlib import Path

import numpy as np
from numba import njit, prange, set_num_threads


@njit
def simulate(seed, corrected, copies_per_sex=2500, generations=15):
    np.random.seed(seed)
    ratio = 1 / 6
    p = ratio / (1 + ratio)
    ancestry = 0.05
    male_share = 1 - p
    males = np.zeros((copies_per_sex, 2))
    females = np.zeros_like(males)
    males[:int(copies_per_sex * ancestry * male_share * 2), 0] = 2
    males[:int(copies_per_sex * ancestry * male_share * 2), 1] = 1
    females[:int(copies_per_sex * ancestry * (1 - male_share) * 2)] = 2
    for gen in range(generations - 1):
        sons = np.empty_like(males)
        daughters = np.empty_like(females)
        for child in range(2 * copies_per_sex):
            while True:
                mom = np.random.randint(copies_per_sex)
                dad = np.random.randint(copies_per_sex)
                mother_is_hybrid = females[mom, 0] / 2 >= 0.25
                father_is_hybrid = males[dad, 0] / 2 >= 0.25
                draw = np.random.random()
                if mother_is_hybrid and not father_is_hybrid:
                    accepted = draw < (p if corrected else max(0.5, p))
                elif father_is_hybrid and not mother_is_hybrid:
                    accepted = draw >= p
                else:
                    accepted = draw < 0.5
                if accepted:
                    break
            autosome = (females[mom, 0] + males[dad, 0]) / 2
            maternal_x = females[mom, 1] / 2
            if child < copies_per_sex:
                sons[child, 0] = autosome
                sons[child, 1] = maternal_x
            else:
                i = child - copies_per_sex
                daughters[i, 0] = autosome
                daughters[i, 1] = males[dad, 1] + maternal_x
        males = sons
        females = daughters
    # The notebook stores its two totals in integer arrays before forming the ratio.
    x = int(np.sum(males[:, 1]) + np.sum(females[:, 1]))
    a = int(np.sum(males[:, 0]) + np.sum(females[:, 0]))
    return (4 * x) / (3 * a) if a else np.nan


@njit(parallel=True)
def replicate_many(seeds, corrected):
    values = np.empty(len(seeds))
    for i in prange(len(seeds)):
        values[i] = simulate(seeds[i], corrected)
    return values


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--replicates", type=int, default=2500)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    set_num_threads(args.threads)
    seeds = np.arange(args.replicates, dtype=np.int64) + 490000
    original = replicate_many(seeds, False)
    corrected = replicate_many(seeds, True)
    np.savetxt(args.output, np.column_stack((seeds, original, corrected)),
               header="seed,original,corrected", comments="", delimiter=",",
               fmt=["%d", "%.12g", "%.12g"])
    for name, values in [("original", original), ("corrected", corrected)]:
        print(name, "replicates", len(values), "finite", np.isfinite(values).sum(),
              "mean", np.mean(values), "q025, median, q975",
              np.quantile(values, [0.025, 0.5, 0.975]))


if __name__ == "__main__":
    main()


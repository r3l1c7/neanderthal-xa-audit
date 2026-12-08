"""A scale sensitivity for the forward S2B 6:1 model with sigma=0.2.

The vectorized rejection sampler gives each offspring independent candidate
parents with replacement. Its random stream differs from the released notebook.
"""
import argparse
import csv
from pathlib import Path
import numpy as np


def perturb(expectation, copies, normalized, rng):
    scale = copies if normalized else 1
    fraction = expectation / scale
    varies = (fraction != 0) & (fraction != 1)
    # Only the second lognormal is used in the released function. Retaining
    # both draws here also preserves its marginal distribution for each update.
    noise = rng.lognormal(0, 0.2, (int(varies.sum()), 2))[:, 1]
    result = fraction.copy()
    result[varies] = np.minimum(1, fraction[varies] * noise)
    return result * scale


def run(seed, normalized):
    n = 2500
    partner_rng, noise_rng = map(np.random.default_rng, np.random.SeedSequence(seed).spawn(2))
    male = np.zeros((n, 2))
    female = np.zeros((n, 2))
    male[:int(n * 0.05 * (1 - 6/7) * 2)] = [2, 1]
    female[:int(n * 0.05 * (6/7) * 2)] = [2, 2]
    for generation in range(14):
        mother_indices, father_indices = [], []
        remaining = 2 * n
        while remaining:
            size = 2 * remaining + 16
            moms = partner_rng.integers(n, size=size)
            dads = partner_rng.integers(n, size=size)
            draw = partner_rng.random(size)
            hm = female[moms, 0] >= 0.5
            hd = male[dads, 0] >= 0.5
            accepted = np.where(hm & ~hd, draw < 6/7, np.where(~hm & hd, draw >= 6/7, draw < 0.5))
            keep = np.flatnonzero(accepted)[:remaining]
            mother_indices.append(moms[keep])
            father_indices.append(dads[keep])
            remaining -= len(keep)
        mothers = female[np.concatenate(mother_indices)]
        fathers = male[np.concatenate(father_indices)]
        autosomes = perturb((mothers[:, 0] + fathers[:, 0])/2, 2, normalized, noise_rng)
        sons_x = perturb(mothers[:n, 1]/2, 1, normalized, noise_rng)
        daughters_x = perturb(fathers[n:, 1] + mothers[n:, 1]/2, 2, normalized, noise_rng)
        male = np.column_stack([autosomes[:n], sons_x])
        female = np.column_stack([autosomes[n:], daughters_x])
    x = int(male[:, 1].sum() + female[:, 1].sum())
    a = int(male[:, 0].sum() + female[:, 0].sum())
    return (4*x)/(3*a)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicates', type=int, default=256)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    outcomes = [(seed, run(seed, False), run(seed, True))
                for seed in range(800000, 800000 + args.replicates)]
    with args.output.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['seed', 'released_scale', 'ploidy_normalized_scale'])
        writer.writerows(outcomes)
    for i, label in ((1, 'released'), (2, 'normalized')):
        values = np.array([row[i] for row in outcomes])
        print(label, len(values), values.mean(), np.quantile(values, [.025, .5, .975]))

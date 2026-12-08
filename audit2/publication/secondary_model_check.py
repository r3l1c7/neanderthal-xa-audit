"""Deterministic counterpart of the deposited zero-perturbation pairing model.

Run with Python 3, NumPy and SciPy. Sex-specific distributions are indexed by
autosomal donor fraction. Each bin holds its probability and its first moment
of donor X ancestry per X copy. The ratio is a ratio of population means.
"""
from fractions import Fraction

import numpy as np
from scipy.signal import fftconvolve


def trajectory(bias, original_branch, generations=14):
    p = bias / (1 + bias)
    hybrid_mother = max(0.5, p) if original_branch else p
    weights = np.array([[0.5, 1 - p], [hybrid_mother, 0.5]])
    donor_female = 0.1 * p
    donor_male = 0.1 * (1 - p)
    f = np.array([1 - donor_female, donor_female])
    m = np.array([1 - donor_male, donor_male])
    xf = np.array([0., donor_female])
    xm = np.array([0., donor_male])
    ratios = []
    for generation in range(generations + 1):
        fraction = np.linspace(0, 1, len(f))
        autosome_mean = (f + m) @ fraction / 2
        x_mean = (2 * sum(xf) + sum(xm)) / 3
        ratios.append(x_mean / autosome_mean)
        if generation == generations:
            break
        is_hybrid = fraction >= 0.25
        supports = [~is_hybrid, is_hybrid]
        size = 2 * len(f) - 1
        offspring = np.zeros(size)
        mother_x = np.zeros(size)
        father_x = np.zeros(size)
        convolve = np.convolve if size <= 128 else fftconvolve
        for i, fs in enumerate(supports):
            for j, ms in enumerate(supports):
                w = weights[i, j]
                offspring += w * convolve(f * fs, m * ms)
                mother_x += w * convolve(xf * fs, m * ms)
                father_x += w * convolve(f * fs, xm * ms)
        mass = offspring.sum()
        f = m = offspring / mass
        xf = (mother_x + father_x) / (2 * mass)
        xm = mother_x / mass
        assert np.isclose(f.sum(), 1) and np.min(f) > -1e-12
    return ratios


if __name__ == "__main__":
    q = Fraction
    # Rows and columns are resident and donor/hybrid, in that order.
    W = [[q(1, 2), q(1, 7)], [q(6, 7), q(1, 2)]]
    S = [[q(1, 6), q(2, 7)], [q(2, 7), q(1)]]
    male_fertility = [q(1), q(1, 6)]
    assert all(W[i][j] == 3 * S[i][j] * male_fertility[j]
               for i in range(2) for j in range(2))
    print("cross-product ratio", W[0][0] * W[1][1] / (W[0][1] * W[1][0]))
    fixed = (2 * q(6) + 1) / 3 / ((q(6) + 1) / 2)
    print("initial 6:1 pulse X:A with equal per-capita contribution", fixed, float(fixed))
    for bias in (6, 1/6):
        for original in (True, False):
            ratios = trajectory(bias, original)
            print(f"bias={bias:.6g}, original_branch={original}, "
                  f"generation 0={ratios[0]:.8f}, generation 14={ratios[-1]:.8f}")

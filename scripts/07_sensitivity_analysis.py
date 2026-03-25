#!/usr/bin/env python3
"""
07_sensitivity_analysis.py — P(mass gap/BH) sensitivity for HD 147438.

The companion classification depends critically on M1.
This script varies M1 prior, width, and threshold to map the space.

Outputs:
  results/sensitivity_results.json
"""

import json, os
import numpy as np
from scipy.optimize import brentq

P_DAYS = 483.584
ECC = 0.46925
K1 = 23.636

N_DRAWS = 50_000
SEED = 42


def mass_function(P, K1, e):
    return 1.0385e-7 * (1 - e**2)**1.5 * K1**3 * P


def run_mc(M1_best, M1_sigma, threshold, fM, seed=SEED):
    rng = np.random.default_rng(seed)
    m1_draws = rng.lognormal(
        mean=np.log(M1_best) - 0.5 * (M1_sigma / M1_best)**2,
        sigma=M1_sigma / M1_best,
        size=N_DRAWS
    )
    cos_i = rng.uniform(0, 1, N_DRAWS)
    sin_i = np.sqrt(1 - cos_i**2)

    m2_draws = []
    for m1, si in zip(m1_draws, sin_i):
        fM_eff = fM / si**3
        try:
            m2 = brentq(lambda m2: m2**3 / (m1 + m2)**2 - fM_eff,
                        0.01, 5000.0)
            m2_draws.append(m2)
        except (ValueError, RuntimeError):
            continue

    m2_arr = np.array(m2_draws)
    if len(m2_arr) == 0:
        return 0.0, 0.0, [0.0, 0.0]
    p = 100.0 * np.mean(m2_arr > threshold)
    median = float(np.median(m2_arr))
    ci68 = [float(np.percentile(m2_arr, 16)),
            float(np.percentile(m2_arr, 84))]
    return round(p, 1), round(median, 1), [round(c, 1) for c in ci68]


def main():
    fM = mass_function(P_DAYS, K1, ECC)
    print(f'f(M) = {fM:.4f} Msun\n')

    configs = []

    # 1. Fiducial: M1=5.0±1.5, threshold=3 (above NS)
    for thr in [2.3, 3.0, 5.0]:
        label = f'M2 > {thr} Msun, M1=5.0+/-1.5 (fiducial G5 II/III)'
        p, med, ci = run_mc(5.0, 1.5, thr, fM)
        configs.append({
            'label': label, 'threshold': thr,
            'M1': 5.0, 'M1_sigma': 1.5,
            'P_above': p, 'M2_median': med, 'M2_68ci': ci,
        })

    # 2. Higher M1 = 7.0±2.0 (if SpT is earlier)
    for thr in [3.0, 5.0]:
        label = f'M2 > {thr} Msun, M1=7.0+/-2.0 (earlier type)'
        p, med, ci = run_mc(7.0, 2.0, thr, fM)
        configs.append({
            'label': label, 'threshold': thr,
            'M1': 7.0, 'M1_sigma': 2.0,
            'P_above': p, 'M2_median': med, 'M2_68ci': ci,
        })

    # 3. Lower M1 = 3.5±1.0 (if less luminous)
    for thr in [2.3, 3.0]:
        label = f'M2 > {thr} Msun, M1=3.5+/-1.0 (lower mass)'
        p, med, ci = run_mc(3.5, 1.0, thr, fM)
        configs.append({
            'label': label, 'threshold': thr,
            'M1': 3.5, 'M1_sigma': 1.0,
            'P_above': p, 'M2_median': med, 'M2_68ci': ci,
        })

    # 4. Pipeline M1 = 8.5±2.5
    for thr in [3.0, 5.0]:
        label = f'M2 > {thr} Msun, M1=8.5+/-2.5 (pipeline value)'
        p, med, ci = run_mc(8.5, 2.5, thr, fM)
        configs.append({
            'label': label, 'threshold': thr,
            'M1': 8.5, 'M1_sigma': 2.5,
            'P_above': p, 'M2_median': med, 'M2_68ci': ci,
        })

    # 5. Wide prior M1=5.0±2.5
    label = 'M2 > 3 Msun, M1=5.0+/-2.5 (wide prior)'
    p, med, ci = run_mc(5.0, 2.5, 3.0, fM)
    configs.append({
        'label': label, 'threshold': 3.0,
        'M1': 5.0, 'M1_sigma': 2.5,
        'P_above': p, 'M2_median': med, 'M2_68ci': ci,
    })

    print(f'{"Configuration":<55} {"P(>thr)":>7} {"M2 med":>7} {"68% CI":>15}')
    print('-' * 90)
    for c in configs:
        ci_str = f'[{c["M2_68ci"][0]:.1f}, {c["M2_68ci"][1]:.1f}]'
        print(f'{c["label"]:<55} {c["P_above"]:>6.1f}% '
              f'{c["M2_median"]:>6.1f} {ci_str:>15}')

    basedir = os.path.dirname(__file__)
    outpath = os.path.join(basedir, '..', 'results',
                           'sensitivity_results.json')
    with open(outpath, 'w') as f:
        json.dump(configs, f, indent=2)
    print(f'\n✓ Saved: {outpath}')


if __name__ == '__main__':
    main()

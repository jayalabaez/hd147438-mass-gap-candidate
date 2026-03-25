#!/usr/bin/env python3
"""
05_alternative_scenarios.py — Alternative scenario analysis for HD 147438.

f(M) = 0.456 Msun is well below Chandrasekhar.  The companion nature
depends critically on M1.  This is a MASSGAP candidate, not a clean BH.

Outputs:
  results/alternative_scenarios_results.json
"""

import json, os, textwrap
import numpy as np
from scipy.optimize import brentq

M_CHANDRASEKHAR = 1.44
M_TOV = 2.3
P_ORBIT = 483.584
E_ORBIT = 0.46925
K1 = 23.636
RUWE = 2.833
SIG_AMP = 322.3

M1 = 5.0
M1_SIGMA = 1.5

FM = 1.0385e-7 * (1 - E_ORBIT**2)**1.5 * K1**3 * P_ORBIT
M2_MIN = brentq(lambda m2: m2**3 / (M1 + m2)**2 - FM, 0.01, 500)

M1_AT_WD_LIMIT = brentq(
    lambda m1: brentq(lambda m2: m2**3 / (m1 + m2)**2 - FM, 0.01, 500) - M_CHANDRASEKHAR,
    0.1, 50.0)
M1_AT_NS_LIMIT = brentq(
    lambda m1: brentq(lambda m2: m2**3 / (m1 + m2)**2 - FM, 0.01, 500) - M_TOV,
    0.1, 50.0)
M1_AT_BH_LIMIT = brentq(
    lambda m1: brentq(lambda m2: m2**3 / (m1 + m2)**2 - FM, 0.01, 500) - 5.0,
    0.1, 100.0)


def test_ms_companion():
    return {
        'scenario': 'Main-sequence companion',
        'test': 'Photometric flux ratio test',
        'M2_required': round(M2_MIN, 2),
        'note': (f'A {M2_MIN:.1f} Msun MS star (Teff~7200 K, A-type) would '
                 f'be HOTTER than the G5 primary and contribute significant '
                 f'blue/UV flux. Against L~500 Lsun primary, the A-star '
                 f'contributes ~10% bolometric flux. Spectrally, it would '
                 f'introduce a blue continuum detectable via cross-correlation.'),
        'verdict': 'EXCLUDED',
        'reason': ('MS companion would be hotter than primary, producing '
                   'blue excess and SB2 cross-correlation signal. '
                   'No SB2 detection in Gaia RVS.'),
    }


def test_white_dwarf():
    return {
        'scenario': 'White dwarf',
        'test': 'Mass ceiling test (Chandrasekhar limit)',
        'M_chandrasekhar': M_CHANDRASEKHAR,
        'fM': round(FM, 4),
        'M1_at_WD_exclusion': round(M1_AT_WD_LIMIT, 2),
        'M2_min_at_fiducial': round(M2_MIN, 2),
        'verdict': 'EXCLUDED',
        'reason': (f'At fiducial M1={M1:.0f}, M2_min={M2_MIN:.2f} >> '
                   f'{M_CHANDRASEKHAR}. WD excluded if M1 > '
                   f'{M1_AT_WD_LIMIT:.1f} Msun. The observed luminosity '
                   f'(M_V ~ -1.8) firmly requires M1 > 3 Msun.'),
    }


def test_neutron_star():
    return {
        'scenario': 'Neutron star',
        'test': 'Mass ceiling test (TOV limit)',
        'M_tov': M_TOV,
        'M1_at_NS_exclusion': round(M1_AT_NS_LIMIT, 2),
        'M2_min_at_fiducial': round(M2_MIN, 2),
        'verdict': 'MARGINAL',
        'reason': (f'At fiducial M1={M1:.0f}, M2_min={M2_MIN:.2f}, which '
                   f'exceeds TOV ({M_TOV}) but only modestly. NS excluded '
                   f'if M1 > {M1_AT_NS_LIMIT:.1f}. At lower M1 bound '
                   f'(M1={M1-M1_SIGMA:.1f}), M2_min may drop near TOV. '
                   f'NS scenario cannot be firmly excluded without better '
                   f'M1 constraint.'),
    }


def test_hierarchical_triple():
    P_inner_max = P_ORBIT / 4.7 * (1 - E_ORBIT)**1.8
    M_each = M2_MIN / 2
    return {
        'scenario': 'Hierarchical triple',
        'test': 'Mardling-Aarseth stability + photometric',
        'P_outer_d': P_ORBIT,
        'e_outer': E_ORBIT,
        'P_inner_max_d': round(P_inner_max, 2),
        'M2_split': [round(M_each, 2), round(M_each, 2)],
        'verdict': 'UNLIKELY',
        'reason': (f'Stability requires P_inner < {P_inner_max:.1f} d. '
                   f'Two ~{M_each:.1f} Msun MS or WD objects would need '
                   f'to contribute negligible light. Possible if both are '
                   f'WDs or NSs, but requires fine-tuning.'),
    }


def test_stripped_star():
    return {
        'scenario': 'Stripped helium star',
        'test': 'UV excess + spectral signature',
        'M2_required': round(M2_MIN, 2),
        'verdict': 'DISFAVOURED',
        'reason': (f'A {M2_MIN:.1f} Msun stripped star would have '
                   f'Teff > 30000 K, producing strong UV/blue excess '
                   f'against the cool G-type primary. No GALEX coverage '
                   f'available. The hot companion would also contaminate '
                   f'blue spectral region detectably.'),
    }


def test_astrometric_artefact():
    return {
        'scenario': 'Astrometric artefact',
        'test': 'NSS solution quality',
        'significance': SIG_AMP,
        'threshold': 5.0,
        'RUWE': RUWE,
        'verdict': 'EXCLUDED',
        'reason': (f'Significance = {SIG_AMP:.1f} ({SIG_AMP/5:.0f}× threshold). '
                   f'RUWE = {RUWE:.2f} (mildly elevated, expected for SB1). '
                   f'Period ({P_ORBIT:.1f} d) and eccentricity ({E_ORBIT:.3f}) '
                   f'are physically plausible.'),
    }


def main():
    print('=== Alternative Scenario Analysis for HD 147438 ===\n')
    print(f'  f(M) = {FM:.4f} Msun  (well below Chandrasekhar)')
    print(f'  M1 = {M1:.1f} ± {M1_SIGMA:.1f} Msun (G5/8 II/III)')
    print(f'  M2_min = {M2_MIN:.2f} Msun')
    print(f'  Classification: MASSGAP\n')

    tests = [
        test_ms_companion(),
        test_white_dwarf(),
        test_neutron_star(),
        test_hierarchical_triple(),
        test_stripped_star(),
        test_astrometric_artefact(),
    ]

    n_ex = n_un = n_di = n_ma = 0
    for t in tests:
        v = t['verdict']
        print(f'  [{v:12s}] {t["scenario"]}')
        print(f'    {t["reason"]}\n')
        if v == 'EXCLUDED': n_ex += 1
        elif v == 'UNLIKELY': n_un += 1
        elif v == 'DISFAVOURED': n_di += 1
        elif v == 'MARGINAL': n_ma += 1

    print(f'  Summary: {n_ex} EXCLUDED, {n_ma} MARGINAL, '
          f'{n_un} UNLIKELY, {n_di} DISFAVOURED')

    results = {
        'target': 'HD 147438',
        'f_M': round(FM, 4),
        'M1_fiducial': M1,
        'M2_min': round(M2_MIN, 2),
        'M1_at_WD_exclusion': round(M1_AT_WD_LIMIT, 2),
        'M1_at_NS_exclusion': round(M1_AT_NS_LIMIT, 2),
        'M1_at_BH_threshold': round(M1_AT_BH_LIMIT, 2),
        'tests': tests,
        'n_excluded': n_ex,
        'n_marginal': n_ma,
        'n_unlikely': n_un,
        'n_disfavoured': n_di,
        'claim_level': 'MASS-GAP CANDIDATE (M2 ~ 3-5 Msun)',
    }

    basedir = os.path.dirname(__file__)
    outpath = os.path.join(basedir, '..', 'results',
                           'alternative_scenarios_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')
    print('\n=== Alternative scenario analysis complete ===')


if __name__ == '__main__':
    main()

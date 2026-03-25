#!/usr/bin/env python3
"""
04_companion_exclusion.py — Luminous companion exclusion for HD 147438.

Tests whether a MS star at M2_min would be photometrically detectable
against the G5/8 II/III primary.

Outputs:
  results/companion_exclusion_results.json
  paper/figures/fig_companion_exclusion.pdf
"""

import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

h_cgs = 6.626e-27
c_cgs = 2.998e10
k_cgs = 1.381e-16
Jy = 1e-23
Lsun = 3.828e33
Rsun = 6.957e10
sigma_sb = 5.670e-5

# ─── HD 147438 primary ───────────────────────────────────────────────
M1 = 5.0
TEFF_PRIMARY = 5100   # K (G5/8 II/III)
L_PRIMARY = 500.0     # Lsun
M2_MIN = 3.10         # Msun at M1=5.0

FILTERS = {
    'G':  {'lam': 0.622, 'fzp': 3228.75},
    'BP': {'lam': 0.511, 'fzp': 3552.01},
    'RP': {'lam': 0.777, 'fzp': 2554.95},
    'J':  {'lam': 1.235, 'fzp': 1594.0},
    'H':  {'lam': 1.662, 'fzp': 1024.0},
    'Ks': {'lam': 2.159, 'fzp': 666.7},
    'W1': {'lam': 3.353, 'fzp': 309.5},
    'W2': {'lam': 4.603, 'fzp': 171.8},
}
DETECTION_THRESHOLD = 0.01


def ms_luminosity(M):
    if M < 0.45:
        return 10**(2.028 * np.log10(M) - 0.976)
    elif M < 2.0:
        return M**4.572
    elif M < 7.0:
        return 10**(3.962 * np.log10(M) + 0.120)
    else:
        return 10**(2.726 * np.log10(M) + 1.237)


def ms_teff(M):
    return 5778 * M**0.57


def planck_ratio(T1, T2, lam_um):
    lam_cm = lam_um * 1e-4
    nu = c_cgs / lam_cm
    x1 = h_cgs * nu / (k_cgs * T1)
    x2 = h_cgs * nu / (k_cgs * T2)
    if x1 > 500 or x2 > 500:
        return 0.0
    B1 = 1.0 / (np.exp(x1) - 1)
    B2 = 1.0 / (np.exp(x2) - 1)
    return B2 / B1 if B1 > 0 else 0.0


def compute_flux_ratios(m_comp, teff_prim, l_prim):
    l_comp = ms_luminosity(m_comp)
    t_comp = ms_teff(m_comp)
    bol_ratio = l_comp / l_prim
    ratios = {}
    for band, filt in FILTERS.items():
        r_planck = planck_ratio(teff_prim, t_comp, filt['lam'])
        ratios[band] = bol_ratio * r_planck
    return ratios, l_comp, t_comp, bol_ratio


def find_max_hidden_mass(teff_prim, l_prim, threshold=0.01):
    for m in np.arange(0.1, 30.0, 0.01):
        ratios, _, _, _ = compute_flux_ratios(m, teff_prim, l_prim)
        if any(r > threshold for r in ratios.values()):
            return round(m - 0.01, 2)
    return 30.0


def main():
    print('=== Companion Exclusion Test for HD 147438 ===\n')

    ratios, l_comp, t_comp, bol_ratio = compute_flux_ratios(
        M2_MIN, TEFF_PRIMARY, L_PRIMARY)

    print(f'  Primary:   M1={M1:.1f} Msun, Teff={TEFF_PRIMARY} K, '
          f'L={L_PRIMARY:.0f} Lsun')
    print(f'  Companion: M2_min={M2_MIN:.2f} Msun (hypothetical MS)')
    print(f'    L_comp   = {l_comp:.1f} Lsun')
    print(f'    Teff_comp= {t_comp:.0f} K')
    print(f'    Bol ratio= {bol_ratio:.4f} ({bol_ratio*100:.2f}%)')

    print(f'\n  Band-by-band flux ratios:')
    for band, ratio in ratios.items():
        status = 'EASILY DETECTABLE' if ratio > 0.1 else \
                 'DETECTABLE' if ratio > DETECTION_THRESHOLD else 'HIDDEN'
        print(f'    {band:4s}: {ratio:.4f} ({ratio*100:.1f}%) → {status}')

    max_hidden = find_max_hidden_mass(TEFF_PRIMARY, L_PRIMARY)
    print(f'\n  Max MS mass hidden in photometry: {max_hidden} Msun')

    if M2_MIN > max_hidden:
        exclusion = bol_ratio / DETECTION_THRESHOLD
        verdict = 'LUMINOUS COMPANION EXCLUDED (photometric)'
        print(f'  M2_min ({M2_MIN}) > max-hidden ({max_hidden})')
        print(f'  Exclusion factor: {exclusion:.0f}×')
    else:
        exclusion = bol_ratio / DETECTION_THRESHOLD
        verdict = 'COMPANION EXCLUSION INCOMPLETE'
        print(f'  ⚠ M2_min ({M2_MIN}) ≤ max-hidden ({max_hidden})')
        print(f'  A MS companion at M2_min could hide in the photometry!')

    # SB2 screening assessment
    # G5 II/III has Teff~5100 K. A 3.1 Msun MS star has Teff~7200 K.
    # The MS companion is HOTTER than the primary, so it would be
    # prominent in blue/UV bands — easier to detect via spectroscopy
    sb2_note = ('A ~3 Msun MS companion (Teff~7200 K) would be HOTTER '
                'than the G-type primary, making it spectrally '
                'distinguishable. Blue/UV excess would be diagnostic.')

    print(f'\n  SB2 note: {sb2_note}')
    print(f'\n  Verdict: {verdict}')

    basedir = os.path.dirname(__file__)
    results = {
        'M1': M1, 'M2_min': M2_MIN,
        'L_primary': L_PRIMARY, 'Teff_primary': TEFF_PRIMARY,
        'L_companion_hyp': round(l_comp, 1),
        'Teff_companion_hyp': round(t_comp, 0),
        'bolometric_ratio': round(bol_ratio, 4),
        'band_flux_ratios': {b: round(r, 4) for b, r in ratios.items()},
        'max_hidden_ms_mass': max_hidden,
        'detection_threshold': DETECTION_THRESHOLD,
        'exclusion_factor': round(exclusion, 1),
        'sb2_note': sb2_note,
        'verdict': verdict,
    }
    outpath = os.path.join(basedir, '..', 'results',
                           'companion_exclusion_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')

    # Figure
    figpath = os.path.join(basedir, '..', 'paper', 'figures',
                           'fig_companion_exclusion.pdf')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    band_names = list(ratios.keys())
    band_ratios = [ratios[b] * 100 for b in band_names]

    ax1.bar(range(len(band_names)), band_ratios, color='indianred',
            edgecolor='darkred', alpha=0.8)
    ax1.axhline(DETECTION_THRESHOLD * 100, color='green', ls='--', lw=2,
                label=f'Detection threshold ({DETECTION_THRESHOLD*100:.0f}%)')
    ax1.set_xticks(range(len(band_names)))
    ax1.set_xticklabels(band_names, fontsize=9)
    ax1.set_ylabel(r'$F_\mathrm{comp} / F_\mathrm{prim}$ (%)', fontsize=11)
    ax1.set_title(f'Flux ratio if $M_2 = {M2_MIN}\\,M_\\odot$ (MS)')
    ax1.legend(fontsize=9)
    ax1.set_ylim(0, max(band_ratios) * 1.3 if band_ratios else 10)

    m_grid = np.arange(0.3, 10.0, 0.1)
    max_ratio_grid = []
    for m in m_grid:
        r, _, _, _ = compute_flux_ratios(m, TEFF_PRIMARY, L_PRIMARY)
        max_ratio_grid.append(max(r.values()) * 100)

    ax2.plot(m_grid, max_ratio_grid, 'b-', lw=2)
    ax2.axhline(DETECTION_THRESHOLD * 100, color='green', ls='--', lw=2,
                label='Detection threshold (1%)')
    ax2.axvline(M2_MIN, color='red', ls='--', lw=2,
                label=f'$M_{{2,\\min}} = {M2_MIN}\\,M_\\odot$')
    ax2.axvline(max_hidden, color='orange', ls=':', lw=2,
                label=f'Max hidden = {max_hidden}$\\,M_\\odot$')
    ax2.set_xlabel(r'Companion mass ($M_\odot$)', fontsize=11)
    ax2.set_ylabel('Max flux ratio in any band (%)', fontsize=11)
    ax2.set_title('Companion detectability vs mass')
    ax2.set_yscale('log')
    ax2.legend(fontsize=8)

    fig.suptitle('HD 147438 — Companion Exclusion Test',
                 fontsize=13, fontweight='bold')
    fig.tight_layout()
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  ✓ Saved: {figpath}')
    print('\n=== Companion exclusion test complete ===')


if __name__ == '__main__':
    main()

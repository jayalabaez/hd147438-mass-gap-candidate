#!/usr/bin/env python3
"""
06_make_figures.py — Publication figures for HD 147438 mass-gap paper.

Outputs:
  paper/figures/fig1_system_overview.pdf
  paper/figures/fig5_cmd_hrd.pdf
  paper/figures/fig6_confirmation_checklist.pdf
"""

import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib.gridspec as gridspec

BASEDIR = os.path.join(os.path.dirname(__file__), '..')
FIGDIR = os.path.join(BASEDIR, 'paper', 'figures')

# ─── HD 147438 data ──────────────────────────────────────────────────
RA, DEC = 246.196041, -53.582118
L_GAL, B_GAL = 331.41, -2.95
G_MAG = 7.392
BP_RP = 1.170
PLX = 1.2663
DIST = 789.7
TEFF = 5100
L_SOL = 500.0
M1 = 5.0
M2_MIN = 3.10
P_ORB = 483.584
E_ORB = 0.46925
K1 = 23.636
FM = 0.456
A_V = 0.03
SIG_AMP = 322.3
RUWE = 2.833

PHOTOMETRY = {
    'G': (7.392, 0.622), 'BP': (7.892, 0.511), 'RP': (6.722, 0.777),
    'J': (5.832, 1.235), 'H': (5.339, 1.662), 'Ks': (5.180, 2.159),
    'W1': (5.134, 3.353), 'W2': (5.018, 4.603),
}


def fig1_system_overview():
    fig = plt.figure(figsize=(12, 5))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.2, 1, 0.8], wspace=0.3)

    ax1 = fig.add_subplot(gs[0])
    theta = np.linspace(0, 2 * np.pi, 300)
    a = 1.0
    e = E_ORB
    r = a * (1 - e**2) / (1 + e * np.cos(theta))
    x = r * np.cos(theta)
    y = r * np.sin(theta)
    ax1.plot(x, y, 'b-', lw=2, label='Orbit')
    ax1.plot(0, 0, 'ko', ms=10, label=f'Dark comp. ({M2_MIN:.1f} $M_\\odot$)')
    ax1.plot(a * (1 - e), 0, '*', color='goldenrod', ms=15,
             label=f'G5 II/III ({M1:.0f} $M_\\odot$)')
    ax1.set_xlim(-2.0, 2.0)
    ax1.set_ylim(-2.0, 2.0)
    ax1.set_aspect('equal')
    ax1.legend(fontsize=8, loc='lower left')
    ax1.set_title(f'Orbital Configuration (e={E_ORB:.3f})', fontsize=11)
    ax1.set_xlabel('Relative position')
    ax1.set_ylabel('Relative position')

    ax2 = fig.add_subplot(gs[1])
    bands = sorted(PHOTOMETRY.keys(), key=lambda b: PHOTOMETRY[b][1])
    lams = [PHOTOMETRY[b][1] for b in bands]
    mags = [PHOTOMETRY[b][0] for b in bands]
    ax2.plot(lams, mags, 'rs-', ms=8, lw=1.5, label='Observed')
    ax2.invert_yaxis()
    ax2.set_xlabel(r'Wavelength ($\mu$m)', fontsize=11)
    ax2.set_ylabel('Magnitude', fontsize=11)
    ax2.set_title('Multi-band Photometry', fontsize=11)
    ax2.set_xscale('log')
    for b, l, m in zip(bands, lams, mags):
        ax2.annotate(b, (l, m), textcoords='offset points',
                     xytext=(0, 8), fontsize=7, ha='center')

    ax3 = fig.add_subplot(gs[2])
    ax3.axis('off')
    props = [
        ('HD 147438', '', 14, 'bold'),
        ('', '', 6, 'normal'),
        ('RA, Dec:', f'{RA:.4f}, {DEC:.4f}', 9, 'normal'),
        ('l, b:', f'{L_GAL:.1f}, {B_GAL:.1f}', 9, 'normal'),
        ('Distance:', f'{DIST:.0f} pc', 9, 'normal'),
        ('SpT:', 'G5/8 II/III (E)', 9, 'normal'),
        ('T_eff:', f'~{TEFF} K', 9, 'normal'),
        ('A_V:', f'~{A_V:.2f} mag', 9, 'normal'),
        ('', '', 6, 'normal'),
        ('Orbital:', '', 10, 'bold'),
        ('P:', f'{P_ORB:.2f} d', 9, 'normal'),
        ('e:', f'{E_ORB:.3f}', 9, 'normal'),
        ('K1:', f'{K1:.1f} km/s', 9, 'normal'),
        ('f(M):', f'{FM:.3f} Msun', 9, 'normal'),
        ('', '', 6, 'normal'),
        ('Derived:', '', 10, 'bold'),
        ('M1:', f'~{M1:.0f} Msun (SpT)', 9, 'normal'),
        ('M2,min:', f'{M2_MIN:.2f} Msun', 9, 'normal'),
        ('Class:', 'MASSGAP', 9, 'normal'),
    ]
    y = 0.98
    for label, val, fs, fw in props:
        if val:
            ax3.text(0.05, y, label, fontsize=fs, fontweight=fw,
                     transform=ax3.transAxes, va='top',
                     fontfamily='monospace')
            ax3.text(0.55, y, val, fontsize=fs,
                     transform=ax3.transAxes, va='top')
        else:
            ax3.text(0.05, y, label, fontsize=fs, fontweight=fw,
                     transform=ax3.transAxes, va='top')
        y -= 0.048

    fig.suptitle('HD 147438 — Mass-Gap Companion Candidate',
                 fontsize=14, fontweight='bold', y=1.02)
    fig.tight_layout()
    out = os.path.join(FIGDIR, 'fig1_system_overview.pdf')
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  ✓ {out}')


def fig5_cmd_hrd():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5))

    bp_rp_ms = np.array([-0.3, -0.15, 0.0, 0.2, 0.4, 0.6, 0.8,
                          1.0, 1.2, 1.5, 2.0, 2.5, 3.0])
    G_ms = np.array([-2, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5,
                      5.5, 6.5, 7.5, 9.0, 10.5, 12.0])
    ax1.plot(bp_rp_ms, G_ms, 'k-', lw=1, alpha=0.5, label='MS (schematic)')

    # Giant branch (schematic)
    bp_rp_gb = np.array([0.8, 1.0, 1.1, 1.2, 1.3, 1.5])
    G_gb = np.array([2.0, 1.0, 0.0, -1.0, -2.0, -3.0])
    ax1.plot(bp_rp_gb, G_gb, 'k--', lw=1, alpha=0.5, label='Giant branch')

    G_abs = G_MAG - 5 * np.log10(DIST / 10)
    ax1.plot(BP_RP, G_abs, 'r*', ms=15, zorder=5, label='HD 147438')
    ax1.annotate(f'G5/8 II/III\n$M_G={G_abs:.1f}$', (BP_RP, G_abs),
                 textcoords='offset points', xytext=(15, -15), fontsize=9,
                 arrowprops=dict(arrowstyle='->', color='red'))

    ax1.invert_yaxis()
    ax1.set_xlabel(r'$G_\mathrm{BP} - G_\mathrm{RP}$ (mag)', fontsize=11)
    ax1.set_ylabel(r'$M_G$ (mag)', fontsize=11)
    ax1.set_title('Colour–Magnitude Diagram', fontsize=11)
    ax1.legend(fontsize=8)

    teff_ms = np.array([30000, 20000, 15000, 10000, 8000, 6500,
                         5778, 5000, 4000, 3500, 3000])
    L_ms = np.array([1e5, 1e4, 2000, 250, 50, 6, 1, 0.3, 0.05, 0.02, 0.005])
    ax2.plot(np.log10(teff_ms), np.log10(L_ms), 'k-', lw=1, alpha=0.5,
             label='MS (schematic)')
    ax2.plot(np.log10(TEFF), np.log10(L_SOL), 'r*', ms=15, zorder=5,
             label=f'HD 147438 (G5/8 II/III)')
    ax2.annotate(f'L={L_SOL:.0f} $L_\\odot$', (np.log10(TEFF), np.log10(L_SOL)),
                 textcoords='offset points', xytext=(15, 10), fontsize=9,
                 arrowprops=dict(arrowstyle='->', color='red'))
    ax2.set_xlabel(r'$\log\,T_\mathrm{eff}$ (K)', fontsize=11)
    ax2.set_ylabel(r'$\log\,L/L_\odot$', fontsize=11)
    ax2.set_title('Hertzsprung–Russell Diagram', fontsize=11)
    ax2.invert_xaxis()
    ax2.legend(fontsize=8)
    ax2.set_xlim(4.6, 3.4)
    ax2.set_ylim(-2, 6)

    fig.suptitle('HD 147438 — Stellar classification',
                 fontsize=13, fontweight='bold')
    fig.tight_layout()
    out = os.path.join(FIGDIR, 'fig5_cmd_hrd.pdf')
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  ✓ {out}')


def fig6_confirmation_checklist():
    checks = [
        ('C1: Gaia quality', 'PASS', f'RUWE={RUWE:.2f}, sig={SIG_AMP:.0f}'),
        ('C2: Orbit solution', 'PASS', f'P={P_ORB:.1f}d, e={E_ORB:.3f}, K1={K1:.1f}'),
        ('C3: Mass function', 'OPEN', f'f(M)={FM:.3f} << Chandrasekhar'),
        ('C4: Spectral type', 'OPEN', 'G5/8 II/III (quality E, unconfirmed)'),
        ('C5: HR diagram', 'PASS', f'L~{L_SOL:.0f} Lsun, M1~{M1:.0f} (consistent)'),
        ('C6: Extinction', 'PASS', f'A_V~{A_V:.2f} (low, B-V consistent)'),
        ('C7: SED fit', 'PASS', 'Colours match G5 giant'),
        ('C8: Companion light', 'OPEN', 'MS exclusion marginal at M2_min'),
        ('C9: X-ray', 'OPEN', 'Non-detection (dormant)'),
        ('C10: UV excess', 'FAIL', 'No GALEX coverage'),
        ('C11: Mass posterior', 'PASS', 'P(>NS) high at fiducial M1'),
        ('C12: Alt. scenarios', 'OPEN', 'NS marginal; 3/6 excluded'),
        ('C13: Independent RV', 'FAIL', 'Not yet obtained'),
    ]

    fig, ax = plt.subplots(figsize=(9, 7))
    ax.axis('off')
    ax.set_xlim(0, 10)
    ax.set_ylim(-len(checks) - 0.5, 1.5)

    ax.text(0.5, 1, 'Check', fontsize=11, fontweight='bold')
    ax.text(3.5, 1, 'Result', fontsize=11, fontweight='bold')
    ax.text(5.5, 1, 'Detail', fontsize=11, fontweight='bold')
    ax.axhline(0.5, color='black', lw=1.5, xmin=0.02, xmax=0.98)

    colours = {'PASS': '#27ae60', 'FAIL': '#e74c3c', 'OPEN': '#f39c12'}

    for i, (name, status, detail) in enumerate(checks):
        y = -i
        ax.text(0.5, y, name, fontsize=10, va='center')
        colour = colours.get(status, 'grey')
        circle = Circle((4.0, y), 0.25, facecolor=colour,
                        edgecolor='black', lw=1)
        ax.add_patch(circle)
        ax.text(4.0, y, status[0], fontsize=8, fontweight='bold',
                ha='center', va='center', color='white')
        ax.text(5.5, y, detail, fontsize=9, va='center')

    n_pass = sum(1 for _, s, _ in checks if s == 'PASS')
    n_open = sum(1 for _, s, _ in checks if s == 'OPEN')
    n_fail = sum(1 for _, s, _ in checks if s == 'FAIL')
    y_bot = -len(checks)
    ax.axhline(y_bot + 0.5, color='black', lw=1.5, xmin=0.02, xmax=0.98)
    ax.text(0.5, y_bot - 0.3,
            f'Score: {n_pass}P / {n_open}O / {n_fail}F — '
            f'Verdict: MASS-GAP CANDIDATE (SpT + RV follow-up needed)',
            fontsize=10, fontweight='bold', color='#f39c12')

    fig.suptitle('HD 147438 — Confirmation Checklist',
                 fontsize=14, fontweight='bold')
    fig.tight_layout()
    out = os.path.join(FIGDIR, 'fig6_confirmation_checklist.pdf')
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close()
    print(f'  ✓ {out}')


def main():
    os.makedirs(FIGDIR, exist_ok=True)
    print('=== Generating figures for HD 147438 ===\n')
    fig1_system_overview()
    fig5_cmd_hrd()
    fig6_confirmation_checklist()

    for fname in ['fig_sed_extinction.pdf',
                  'fig_mass_posterior.pdf',
                  'fig_companion_exclusion.pdf']:
        path = os.path.join(FIGDIR, fname)
        if os.path.exists(path):
            print(f'  ✓ {fname} (from prior script)')
        else:
            print(f'  ⚠ {fname} not found — run the corresponding script')

    print(f'\n=== Figure generation complete ===')


if __name__ == '__main__':
    main()

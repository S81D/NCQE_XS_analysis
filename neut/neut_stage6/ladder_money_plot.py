#!/usr/bin/env python3
"""ladder_money_plot.py: the paper's cross-section figure (NCQE_XS_analysis_v3/09_xs_money_plot.py, draw step) with
rung-B NEUT extractions added as open markers like the base-GENIE diamond, values from ladder_xs.py. Like the base-GENIE
point they carry no error bars (user, 2026-12-07); their data and MC statistical uncertainties are in ladder.json.

Point sets (--points):
  nucdeex_magenta (default, 2026-12-08): as nucdeex in magenta (user: purple is hard to see); file ..._nucdeex_magenta.png
  nucdeex: R3 (NEUT + NucDeEx) only, at the ANNIE median energy like the base-GENIE diamond (all extractions use the
          same BNB flux), purple; file NCQE_comparison_median_<layout>_nucdeex.png
  v1:     the 2026-12-07 figure: R2 (base NEUT) and R3, 0.07 GeV left of the ANNIE bar; file ..._neut.png

The drawing code is 09's `draw`, copied line for line (09 is not changed or imported, its file name starts with a digit);
the only additions are the two markers and their legend entries. Closure: with --no-neut the PNG must be byte-identical
to 09's own output for the same budget (checked 2026-12-07 against plots/NCQE_comparison_median_systv5_column.png).
Inputs as 09: v3 inputs/xs_predictions.json, inputs/t2kflux_2020/, results/07_budget.json (all read-only).

Usage: ladder_money_plot.py --tag ladder_v1 [--points nucdeex_magenta|nucdeex|v1] [--layout column|wide]
       [--no-neut --out PATH]
"""
import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.ticker import MultipleLocator
from scipy.signal import savgol_filter
from scipy.interpolate import PchipInterpolator

PROJECT = Path(__file__).resolve().parents[1]
V3 = Path("/workspace/hep/ANNIE/NCQE_XS_analysis_v3")
sys.path.insert(0, str(V3))
sys.path.insert(0, "/workspace/hep/common")
from lib import paths  # noqa: E402
from lib.flux_energy import summary, read_t2k  # noqa: E402
from hep_provenance import write_sidecar  # noqa: E402

PRED = os.path.join(paths.INPUTS_DIR, 'xs_predictions.json')
BUDGET = os.path.join(paths.RESULTS_DIR, '07_budget.json')
T2K = dict(val=1.70, err_down=0.42, err_up=0.54, stat=0.17, x=0.82, x_lo=0.50, x_hi=1.75)   # as 09
# NEUT point sets (same colours and markers as ladder_figures.py): (rung, legend label, marker, colour), x offset in GeV
# from the ANNIE point, marker size (x K), zorder, legend anchor height (09's is 0.165; each extra entry needs ~0.07),
# file suffix. In line, R3 (2.83) sits on the ANNIE lower stat cap (2.81): it is drawn above the data bar (zorder 100 >
# 99), open and as large as the base diamond, so the bar shows through it as it does through the diamond.
POINT_SETS = {
    'nucdeex': dict(points=(('R3', 'NEUT + NucDeEx deexcitation', '^', '#8e44ad'),), dx=0.0, size=8, zorder=100,
                    legend_y=0.095, suffix='nucdeex'),
    'nucdeex_magenta': dict(points=(('R3', 'NEUT + NucDeEx deexcitation', '^', '#ff00ff'),), dx=0.0, size=8,
                            zorder=100, legend_y=0.095, suffix='nucdeex_magenta'),
    'v1': dict(points=(('R2', 'NEUT, built-in deexcitation', 's', '#e69f00'),
                       ('R3', 'NEUT + NucDeEx deexcitation', '^', '#8e44ad')), dx=-0.07, size=7, zorder=98,
               legend_y=0.02, suffix='neut'),
}


def load_budget(path):                                  # 09's load_budget (v3 branch only)
    R = json.load(open(path))
    return dict(sigma=R['sigma'], stat=R['stat'], up=R['total'][0], down=R['total'][1], genie=R['sigma_genie'],
                base=R['sigma_base'])


def draw(out, budget_path, placement, column, neut=None, pset=None):
    """09's draw; `neut` = {rung: sigma} adds the markers of POINT_SETS[pset] (None: 09's figure unchanged)."""
    ps = POINT_SETS[pset] if neut else None
    P = json.load(open(PRED))
    B = load_budget(budget_path)
    t2k = dict(T2K)
    font = {'family': 'serif', 'size': 8 if column else 12}
    mpl.rc('font', **font)
    mpl.rcParams['mathtext.fontset'] = 'cm'
    mpl.rcParams['figure.figsize'] = (5, 4)

    gsp = P['genie_spline']
    GeV_vals = np.asarray(gsp['E_p'])
    total_nu_O16_xs = np.asarray(gsp['xs_p']) + np.interp(GeV_vals, gsp['E_n'], gsp['xs_n'])
    fl_mu, fl_e, edges = (np.asarray(P['fv_flux'][k]) for k in ('numu', 'nue', 'edges'))
    total_flux = fl_mu / 1e6 + fl_e / 1e6
    bin_centers = 0.5 * (edges[:-1] + edges[1:])
    cum = np.cumsum(total_flux); tot = total_flux.sum()
    median_energy = bin_centers[np.argmax(cum >= tot / 2)]
    E_lower = bin_centers[np.argmax(cum >= tot * 0.16)]
    E_upper = bin_centers[np.argmax(cum >= tot * 0.84)]
    mean_energy = np.sum(bin_centers * total_flux) / tot
    below, above = bin_centers < mean_energy, bin_centers >= mean_energy
    sd_lo = np.sqrt(np.sum(total_flux[below] * (bin_centers[below] - mean_energy) ** 2) / total_flux[below].sum())
    sd_hi = np.sqrt(np.sum(total_flux[above] * (bin_centers[above] - mean_energy) ** 2) / total_flux[above].sum())
    x_pt, x_err = mean_energy, [[sd_lo], [sd_hi]]
    if placement == 'median':
        s_bnb = summary(edges, fl_mu + fl_e)
        x_pt, x_err = s_bnb['median'], [[s_bnb['median'] - s_bnb['q16']], [s_bnb['q84'] - s_bnb['median']]]
        s_t2k = summary(*read_t2k('t2kflux_2020_plus250kA_runcond_sk.txt')[:2])
        t2k.update(x=s_t2k['median'], x_lo=s_t2k['q16'], x_hi=s_t2k['q84'])
    xs_spline_avg = np.sum(np.interp(bin_centers, GeV_vals, total_nu_O16_xs) * total_flux) / tot
    nt = P['neut']
    neut_gs = sum(r['gs'] * r['phi_gs'] for r in nt.values()) / sum(r['phi_gs'] for r in nt.values())
    neut_fv = sum(r['fv'] * r['phi_fv'] for r in nt.values()) / sum(r['phi_fv'] for r in nt.values())
    neut_sigma_combined = neut_gs
    Es = np.array([s['E'] for s in P['neut_scan']]); sig = np.array([s['sigma'] for s in P['neut_scan']])
    sm = savgol_filter(sig, window_length=7, polyorder=2)
    spl = PchipInterpolator(np.concatenate(([0.0], Es)), np.concatenate(([0.0], sm)))
    neut_E_fine = np.linspace(0.0, Es.max(), 400)
    neut_sigma_fine = spl(neut_E_fine)
    GENIE_FLUX_AVG = B['genie']
    data_val = B['sigma']
    stat_abs = data_val * B['stat'] / 100
    err_up, err_down = data_val * B['up'] / 100, data_val * B['down'] / 100
    deexc_alt_val = B['base']

    # ---------------- plot (styling unchanged from the PRD draft-1 figure)
    K = 0.65 if column else 1.0
    fig, ax = plt.subplots(figsize=(3.375, 3.25) if column else (7, 4.5))
    ax2 = ax.twinx()
    flux_hist = ax2.hist(bin_centers, bins=len(bin_centers), weights=total_flux, color='black', alpha=0.1, zorder=1,
                         label='BNB ' + r'$\nu$' + ' Flux')
    ax2.set_ylabel(''); ax2.set_yticks([]); ax2.spines['right'].set_visible(False)
    genie_line, = ax.plot(GeV_vals, total_nu_O16_xs, color='#0066ff', linewidth=1, linestyle='dashed', label='GENIE 3.0.6', zorder=9)
    genie_pt = ax.errorbar(x_pt, GENIE_FLUX_AVG, xerr=x_err, fmt='o', color='#0066ff', ecolor='#0066ff', markersize=5 * K,
                           elinewidth=2 * K, capsize=4 * K, alpha=0.85, zorder=10, label='GENIE flux-averaged')
    neut_line, = ax.plot(neut_E_fine, neut_sigma_fine / 1e-38, color='#cc3333', linestyle='dotted', linewidth=1.5, zorder=8, label='NEUT 6.1.4')
    neut_pt = ax.errorbar(x_pt, neut_sigma_combined / 1e-38, xerr=x_err, fmt='s', color='#cc3333', ecolor='#cc3333',
                          markersize=5 * K, elinewidth=2 * K, capsize=4 * K, alpha=0.85, zorder=10, label='NEUT flux-averaged')
    ax.errorbar(x_pt, data_val, xerr=x_err, yerr=stat_abs, fmt='ko', markersize=6 * K, elinewidth=1.5 * K, capsize=5 * K, zorder=99)
    data_pt = ax.errorbar(x_pt, data_val, yerr=[[err_down], [err_up]], fmt='none', ecolor='k', elinewidth=1 * max(K, 0.8),
                          capsize=5 * K, zorder=11, label='ANNIE ' + r'$2.57 \times 10^{20}$' + ' POT')
    deexc_pt, = ax.plot(x_pt, deexc_alt_val, marker='D', markerfacecolor='none', markeredgecolor='cyan',
                        markeredgewidth=1.2 * max(K, 0.8), markersize=8 * K, linestyle='none', zorder=98, label='Base GENIE deexcitation')
    # ---- added: the NEUT extractions, open markers like the base-GENIE diamond, no error bars
    neut_handles = []
    for rung, label, marker, color in (ps['points'] if neut else ()):
        h, = ax.plot(x_pt + ps['dx'], neut[rung], marker=marker, markerfacecolor='none', markeredgecolor=color,
                     markeredgewidth=1.2 * max(K, 0.8), markersize=ps['size'] * K, linestyle='none', zorder=ps['zorder'],
                     label=label)
        neut_handles.append(h)
    ax.errorbar(t2k['x'], t2k['val'], xerr=[[t2k['x'] - t2k['x_lo']], [t2k['x_hi'] - t2k['x']]], yerr=t2k['stat'], fmt='^',
                color='#2ca02c', ecolor='#2ca02c', markersize=6 * K, elinewidth=1.2 * K, capsize=4 * K, zorder=13)
    t2k_pt = ax.errorbar(t2k['x'], t2k['val'], yerr=[[t2k['err_down']], [t2k['err_up']]], fmt='^', color='#2ca02c',
                         ecolor='#2ca02c', markersize=6 * K, elinewidth=1 * max(K, 0.8), capsize=4 * K, alpha=0.85, zorder=11,
                         label='T2K ' + r'$14.94 \times 10^{20}$' + ' POT')
    ax.set_xlabel(r'$E_\nu$' + ' [GeV]', loc='right', fontsize=9 if column else 14)
    ax.set_ylabel(r'$\sigma_{\text{NCQE}}$' + ' [' + r'$10^{-38} \text{cm}^{2}$' + ']', loc='top', fontsize=9 if column else 14)
    ax.set_xlim([0, 3]); ax.set_ylim([0, 5])
    ax.tick_params(axis='x', which='both', direction='in', top=True)
    ax.tick_params(axis='y', which='both', direction='in', right=True)
    ax.xaxis.set_major_locator(MultipleLocator(0.5)); ax.xaxis.set_minor_locator(MultipleLocator(0.1))
    ax2.set_xlim(ax.get_xlim())
    ax.legend(handles=[genie_line, genie_pt, neut_line, neut_pt, deexc_pt] + neut_handles + [data_pt, t2k_pt, flux_hist[2][0]],
              **(dict(fontsize=5.6, loc='lower right', bbox_to_anchor=(1.0, ps['legend_y'] if neut else 0.165), frameon=False, borderaxespad=0.2,
                      handlelength=1.6, labelspacing=0.22, borderpad=0.2) if column else
                 dict(fontsize=9, frameon=False, loc='upper left', bbox_to_anchor=(1.0, 1.02))))
    plt.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    plt.savefig(out, dpi=300, bbox_inches='tight', pad_inches=.03 if column else .3, facecolor='w')
    plt.close(fig)
    return dict(placement=placement, plotted_x=x_pt, x_err=x_err, genie_flux_avg=GENIE_FLUX_AVG, neut_gs=neut_gs / 1e-38,
                data=data_val, stat=stat_abs, err_up=err_up, err_down=err_down, base=deexc_alt_val, t2k=t2k,
                neut_extractions=neut or {})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', default=None, help='ladder_xs.py tag (results/stage6_ladder/<tag>/ladder.json)')
    ap.add_argument('--layout', choices=('column', 'wide'), default='column')
    ap.add_argument('--points', choices=tuple(POINT_SETS), default='nucdeex_magenta')
    ap.add_argument('--placement', choices=('median', 'mean'), default='median')
    ap.add_argument('--no-neut', action='store_true', help="09's figure unchanged (closure test); needs --out")
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    column = a.layout == 'column'
    if a.no_neut:
        if not a.out:
            raise SystemExit('--no-neut needs --out')
        draw(a.out, BUDGET, a.placement, column)
        print(f'saved {a.out} (no NEUT points)')
        return
    lad = PROJECT / 'results/stage6_ladder' / a.tag / 'ladder.json'
    L = json.loads(lad.read_text())
    if not L['checks']['all_exact_checks_pass']:
        raise SystemExit('ladder.json: exact checks did not all pass')
    B = load_budget(BUDGET)
    for r_, ref in (('R1', B['sigma']), ('R0', B['base'])):        # the ladder's GENIE rungs = the budget's points
        if not np.isclose(L['rungs'][r_]['sigma'], ref, rtol=1e-9):
            raise SystemExit(f'{r_} in ladder.json ({L["rungs"][r_]["sigma"]}) differs from 07_budget.json ({ref})')
    ps = POINT_SETS[a.points]
    out = a.out or str(lad.parent / f'NCQE_comparison_median_{a.layout}_{ps["suffix"]}.png')
    if os.path.exists(out):
        raise SystemExit(f'{out} exists: never overwritten')
    vals = draw(out, BUDGET, a.placement, column, neut={r: L['rungs'][r]['sigma'] for r, *_ in ps['points']},
                pset=a.points)
    vjson = os.path.splitext(out)[0] + '_values.json'
    json.dump(vals, open(vjson, 'w'), indent=1, default=float)
    write_sidecar([Path(out), Path(vjson)], inputs=[Path(PRED), Path(BUDGET), lad, Path(paths.INPUTS_DIR) / 't2kflux_2020'],
                  params=dict(tag=a.tag, layout=a.layout, placement=a.placement, points=a.points, neut_dx_GeV=ps['dx'],
                              neut_error_bars='none (user, 2026-12-07)',
                              drawing_code='copy of 09_xs_money_plot.draw + NEUT markers'))
    print(f'saved {out}; ' + ', '.join(f'{r} {v:.3f}' for r, v in vals['neut_extractions'].items()))


if __name__ == '__main__':
    main()

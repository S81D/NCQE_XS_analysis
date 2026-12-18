#!/usr/bin/env python3
"""Cross-check raised by the independent review of 2026-12-13: the +-1 sigma bunch-window cut (in_win) is also drawn
anew in each processing, like the first-26-bunch cut. Here both are relaxed for the MC rate ratios (option (2) of
PLAN.md section 8 otherwise unchanged: ratios variant / reference on the common runs, applied to the paper's CV yields,
D_off-beam and D_sky fixed, paired bootstrap 10^4).

  part A  is in_win drawn anew? v1.0 and k44 share WCSim events (same event numbers), so their clusters pair by
          (run, event): compare P(in window in both) with the same-draw and independent-draw expectations.
  part B  in_win fraction per category and sample (unweighted, all runs): homogeneity across the six samples
          (chi-square, approximate; low power for small categories).
  part C  shifts with keep = every preselected cluster (no in_win, no in26) next to the relaxed-26 ones (in_win kept).

Reads the selection caches of detvar_xs.py; writes nothing.
    python3 -I diagnostics/nowindow_2026-12-13.py > results/xs_shift/full_v1/diag/nowindow_2026-12-13.log
"""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2_contingency

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import detvar_xs as D  # noqa: E402

TAGS = ["v10", "k44", "bic", "inclxx", "rce095", "rce105"]
NBOOT = 10000
Z = {t: D.load_sel(t) for t in TAGS}
data = D.load_data()


def masks(sel):
    cat, onu = sel["cat"], sel["oofv_nu"]
    return [cat == 0, onu, cat == 1, cat == 2, cat == 3, (cat == 4) & ~onu, cat == 5]


def matrix(sel, runs, keep):
    w = np.where(np.isfinite(sel["w"]), sel["w"], 0.0) * keep
    idx = np.searchsorted(runs, sel["run"])
    M = np.zeros((len(runs), 7))
    for j, m in enumerate(masks(sel)):
        M[:, j] = np.bincount(idx, weights=w * m, minlength=len(runs)) * (D.ALPHA_SCALING if j == D.EXT else 1.0)
    return M


# ------------------------------------------------------------------------------------------------ part A
a, b = Z["v10"], Z["k44"]
ka, kb = a["run"] * 1_000_000 + a["ce"], b["run"] * 1_000_000 + b["ce"]
_, ia, ib = np.intersect1d(ka, kb, return_indices=True)
wa, wb = a["in_win"][ia], b["in_win"][ib]
pa, pb = wa.mean(), wb.mean()
print(f"part A: {len(ia)} clusters paired by (run, event) between v1.0 and k44; same category: "
      f"{np.mean(a['cat'][ia] == b['cat'][ib]):.4f}; corr of cluster times {np.corrcoef(a['t'][ia], b['t'][ib])[0, 1]:.3f}")
print(f"  P(in window): v1.0 {pa:.3f}, k44 {pb:.3f}; P(both) {np.mean(wa & wb):.3f} vs {min(pa, pb):.3f} if the same "
      f"draw and {pa * pb:.3f} if independent")

# ------------------------------------------------------------------------------------------------ part B
print("\npart B: in_win fraction of the preselected clusters (unweighted), all runs of each sample")
print(f"  {'category':11s}" + "".join(f"{t:>9s}" for t in TAGS) + "   chi2/dof   p (6 samples)   p (5, no v10)")
for j, c in enumerate(D.CATS):
    table, fr = [], []
    for t in TAGS:
        s = Z[t]
        m = masks(s)[j]
        n_in = int((m & s["in_win"]).sum())
        table.append([n_in, int(m.sum()) - n_in])
        fr.append(n_in / max(m.sum(), 1))
    table = np.array(table)
    chi, p, dof, _ = chi2_contingency(table)
    _, p5, _, _ = chi2_contingency(table[1:])
    print(f"  {c:11s}" + "".join(f"{x:9.3f}" for x in fr) + f"   {chi:5.1f}/{dof}   {p:13.3f}   {p5:13.3f}"
          + f"   (n preselected: {int(table.sum(1).min())}-{int(table.sum(1).max())})")

# ------------------------------------------------------------------------------------------------ part C
Y_cv, f_cv = D.cv_base(data)
print(f"\npart C: rate ratios applied to the CV yields (f_CV {f_cv:.4f}); paired bootstrap std, {NBOOT} replicas")
PAIRS = [("k44", "v10"), ("bic", "v10"), ("inclxx", "v10"), ("rce095", "v10"), ("rce105", "v10"),
         ("bic", "inclxx"), ("rce095", "rce105")]
rng = np.random.default_rng(D.SEED)
print(f"  {'a vs b':17s} {'runs':>5s}  {'relaxed-26 (in_win kept)':>25s}  {'no window, no 26-bunch':>25s}   "
      f"no-window rate ratio: sig, OOFV_nu, NCother, OOFV_other, Ext")
for a_, b_ in PAIRS:
    runs = np.intersect1d(Z[a_]["runs"], Z[b_]["runs"])
    sa, _ = D.subset(Z[a_], runs)
    sb, _ = D.subset(Z[b_], runs)
    one = np.ones(len(runs))
    cells = []
    for keep_a, keep_b in ((sa["in_win"], sb["in_win"]), (np.ones(len(sa["w"]), bool), np.ones(len(sb["w"]), bool))):
        Ma, Mb = matrix(sa, runs, keep_a), matrix(sb, runs, keep_b)
        d0, r0 = D.relaxed_deltas(one, Ma, Mb, Y_cv, f_cv, data)
        bs = []
        for start in range(0, NBOOT, 500):
            k = rng.multinomial(len(runs), one / len(runs), size=500).astype(float)
            bs.append(D.relaxed_deltas(k, Ma, Mb, Y_cv, f_cv, data)[0]["all"])
        bs = np.concatenate(bs)
        cells.append(f"{100 * float(d0['all']):+7.2f} ± {100 * np.std(bs[np.isfinite(bs)], ddof=1):5.2f} %")
    print(f"  {a_ + ' vs ' + b_:17s} {len(runs):5d}  {cells[0]:>25s}  {cells[1]:>25s}   "
          + " ".join(f"{r0[i]:.3f}" for i in (0, 1, 2, 5, 6)))

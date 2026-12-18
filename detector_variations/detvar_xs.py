#!/usr/bin/env python3
"""Cross-section shifts of the Empirical-model detector variations (XS_EXTRACTION_PLAN.md; PLAN.md decisions D6, D7).

    delta = sigma_variant / sigma_ref - 1, both from the v3 adopted extraction (paper Eq. 26) on the runs both have.

The v3 code is used unchanged: lib/selection.mc_select_file (selection), lib/extraction (yields, Eq. 26, Eq. 28) and,
for the re-fitted skyshine, stage_b of 08_systematics.py (imported, not copied). Data-side terms (N_obs, D_CIT,
alpha_dirt = 0.27) are the same for every variant. D_sky: (a) fixed at the CV value = primary (D7); (b) re-fitted with
the variant's sideband prediction, to see how it varies.

    python3 -I detvar_xs.py select --dir DIR --tag TAG [--workers 14]
        selection per MC_<run>.root in DIR (full ntuples or skims) -> results/xs_shift/cache/sel_<TAG>.npz
    python3 -I detvar_xs.py data
        data-side inputs from the v3 data selection -> results/xs_shift/cache/data_inputs.npz (checked against 08)
    python3 -I detvar_xs.py skim-closure --full DIR --skim DIR --out NAME
        selection on the skims == selection on the full files, and every kept branch identical (D7 condition)
    python3 -I detvar_xs.py extract --variant TAG [--ref v10] [--pot-dir DIR] [--nboot 10000] --out NAME
        signed shift with D_sky (a) and (b), paired bootstrap over runs -> results/xs_shift/NAME.json
    python3 -I detvar_xs.py extract --variant TAG [--ref v10] --relaxed-26 [--nboot 10000] --out NAME
        the user's choice of 2026-12-13 (PLAN.md section 8): MC over the whole spill (first-26-bunch cut dropped, since
        each processing draws the bunch times anew); per-category rate ratios variant / reference applied to the
        paper's CV yields, D_off-beam and D_sky fixed; also External fixed, signal side only, background only
    python3 -I detvar_xs.py validate [--pot-dir DIR]
        V1 v1.0 reproduces the adopted extraction; V2 v1.0 against itself gives 0; V3 POT bookkeeping on a 95 % subset;
        V4 one-sample run bootstrap of v1.0 reproduces 08's MC statistics
    python3 -I detvar_xs.py summary --bic NAME --inclxx NAME --rce095 NAME --rce105 NAME --out NAME
        signed shifts and the D7 candidate budget terms (lists them, does not choose)

Per-run POT: pot_<run>.csv (GENIE-016-empirical-model/genie/POT, value = 2nd field of the 1st line). Without
--pot-dir every run gets MC_POT_Empirical / 3922 and the result is flagged provisional.
"""
import argparse
import datetime
import importlib.util
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

HERE = Path(__file__).resolve().parent
V3 = Path("/workspace/hep/ANNIE/NCQE_XS_analysis_v3")
V10 = Path("/workspace/hep/ANNIE/NCQE-GENIE-samples/MC_GENIE-O16")           # MC_toolchain/v1.0, the v3 CV
OUT = HERE / "results" / "xs_shift"
CACHE = OUT / "cache"
sys.path.insert(0, str(V3))
from lib import selection as SEL                       # noqa: E402  (v3, unchanged)
from lib import extraction as X                        # noqa: E402
from lib.constants import MC_POT_Empirical, ALPHA_SCALING   # noqa: E402
sys.path.insert(0, "/workspace/hep/common")
from hep_provenance import write_sidecar               # noqa: E402

J08 = V3 / "results" / "08_systematics.json"
J07 = V3 / "results" / "07_budget.json"
SEL_KEYS = ("ce", "t", "in_win", "in26", "cat", "w", "oofv_nu", "oofv_nubar")
CATS = ("sig", "OOFV_nu", "NCother", "CC", "nubar", "OOFV_other", "Ext")      # column order of the per-run matrix
N_RUNS_V10 = 3922
MC_STAT_CV = 0.0518                                    # 08 delta method, adopted CV (reference-values.md)
SEED = 20261209


# ---------------------------------------------------------------------------------------------------- inputs
def run_files(directory):
    """{run: path} of the MC_<run>.root files directly in `directory`."""
    out = {}
    for p in Path(directory).iterdir():
        m = re.fullmatch(r"MC_(\d+)\.root", p.name)
        if m:
            out[int(m.group(1))] = p
    return dict(sorted(out.items()))


def _select_one(item):
    run, path = item
    sel, truth = SEL.mc_select_file(str(path))
    return run, sel, truth


def load_sel(tag):
    path = CACHE / f"sel_{tag}.npz"
    if not path.exists():
        sys.exit(f"{path} missing: run `select` for {tag} first")
    return dict(np.load(path, allow_pickle=False))


def load_data():
    path = CACHE / "data_inputs.npz"
    if not path.exists():
        sys.exit(f"{path} missing: run `data` first")
    z = dict(np.load(path, allow_pickle=False))
    d = {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z}
    d["d_cit"] = d["pre_raw"] * SEL.LIVE_SIG / (SEL.PREBEAM[1] - SEL.PREBEAM[0])     # as 08 stage_a
    return d


def pot_per_run(runs, pot_dir):
    """POT of each run (same order as `runs`), whether it is provisional (uniform, no CSVs), and the runs whose CSV
    has no usable number. Of the 4000 pot_<run>.csv, 48 hold "<run>," or "<run>,POT" (45 of them v1.0 runs) and 12
    hold truncated numbers ("1", "11", "1.1281", "1.13565e+11", ...; all v1.0 runs); the valid values lie within
    1.09e17-1.17e17. By the user's decision (2026-12-09) runs without a usable value get the mean POT of the other
    runs of the same set; "usable" = a number within 0.5-1.5 x the median of the set."""
    if pot_dir is None:
        return np.full(len(runs), MC_POT_Empirical / N_RUNS_V10), True, []
    vals = np.full(len(runs), np.nan)
    for i, r in enumerate(runs):
        with open(Path(pot_dir) / f"pot_{r}.csv") as fh:
            field = fh.readline().strip().split(",")[1]
        try:
            vals[i] = float(field)
        except ValueError:                                  # empty or "POT": filled below
            pass
    ratio = vals / np.nanmedian(vals)
    missing = ~((ratio > 0.5) & (ratio < 1.5))              # NaN compares False, so it counts as missing
    vals[missing] = vals[~missing].mean()
    return vals, False, [int(r) for r in np.asarray(runs)[missing]]


def subset(z, runs):
    """Cluster arrays and per-run truth rows of `z` restricted to `runs` (sorted)."""
    m = np.isin(z["run"], runs)
    sel = {k: z[k][m] for k in SEL_KEYS + ("run",)}
    rows = np.searchsorted(z["runs"], runs)
    assert np.array_equal(z["runs"][rows], runs), "a run is missing from the selection cache"
    return sel, z["truth"][rows]


# ---------------------------------------------------------------------------------------------------- extraction
def load_08():
    """08_systematics.py as a module (its main() only runs under __main__), with its log silenced."""
    spec = importlib.util.spec_from_file_location("syst08", V3 / "08_systematics.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.log = lambda *a, **k: None
    return mod


def central(sel, truth, pot_mc, data, d_sky):
    """The v3 extraction on one sample: yields (X.yields), f (Eq. 26), sigma (Eq. 28)."""
    f_pot = data["pot"] / (pot_mc / 1e20)
    Y = X.yields(sel, f_pot)
    f = float(X.extract_f(Y, data["n_obs"], data["d_cit"], d_sky))
    T = float(truth[:, 0].sum() * f_pot)
    sg = float(X.sigma_genie(T, data["pot"]))
    return dict(f_pot=float(f_pot), yields={k: float(v) for k, v in Y.items()}, f=f, sigma=f * sg, sigma_genie=sg,
                N_true_FV=T)


def d_sky_refit(m08, sel, f_pot, Y, data):
    """D_sky re-fitted with this sample's sideband prediction (08 stage_b, unchanged). stage_b ends with a joint fit
    of f and alpha_dirt (not used here) whose 2x2 system can be singular on a tiny sample; the caller catches that."""
    A = dict(mcE=sel, fE=f_pot, YE=Y, d_cit=data["d_cit"],
             data=dict(pre_raw=data["pre_raw"], t_spill=data["t_spill"], n_obs=data["n_obs"]))
    B = m08.stage_b(A)
    return float(B["N_sky"]), float(B["N_sky_err"]), B["fit"]


def per_run_matrix(sel, runs, relax26=False):
    """(n_runs, 7) unscaled CV-selected weighted yields per run and category (External x alpha), as X.yields.
    relax26: every bunch of the spill (the +-1 sigma bunch window kept, the first-26-bunch cut dropped)."""
    keep = sel["in_win"] if relax26 else sel["in_win"] & sel["in26"]
    w = np.where(np.isfinite(sel["w"]), sel["w"], 0.0) * keep
    cat, onu = sel["cat"], sel["oofv_nu"]
    masks = dict(sig=(cat == 0), OOFV_nu=onu, NCother=(cat == 1), CC=(cat == 2), nubar=(cat == 3),
                 OOFV_other=(cat == 4) & ~onu, Ext=(cat == 5))
    idx = np.searchsorted(runs, sel["run"])
    M = np.zeros((len(runs), len(CATS)))
    for j, c in enumerate(CATS):
        M[:, j] = np.bincount(idx, weights=w * masks[c], minlength=len(runs)) * (ALPHA_SCALING if c == "Ext" else 1.0)
    return M


def f_of(Y, data, d_sky):
    """Eq. 26 on (..., 7) yield arrays in CATS order."""
    bkg = Y[..., 2] + Y[..., 3] + Y[..., 4] + Y[..., 5] + Y[..., 6]
    return (data["n_obs"] - bkg - data["d_cit"] - d_sky) / (Y[..., 0] + Y[..., 1])


def sigma_prop(k, M, T, pot, data, d_sky):
    """sigma up to the constant 1 / (POT_data Phi_FV N_T), for run multiplicities k (..., n_runs): f x T x f_pot."""
    f_pot = data["pot"] / ((k @ pot) / 1e20)
    return f_of((k @ M) * f_pot[..., None], data, d_sky) * (k @ T) * f_pot


def bootstrap(samples, pot, data, d_sky, nboot, rng, chunk=500):
    """Replicas of sigma_0 / sigma_1 - 1 (two samples, paired: the same resampled runs with their POT) or of
    sigma / sigma_central - 1 (one sample). samples = [(M, T), ...] per-run yield matrices and truth counts."""
    n, out = len(pot), []
    one = np.ones(n)
    for start in range(0, nboot, chunk):
        k = rng.multinomial(n, np.full(n, 1.0 / n), size=min(chunk, nboot - start)).astype(float)
        s = [sigma_prop(k, M, T, pot, data, d_sky) for M, T in samples]
        den = s[1] if len(s) == 2 else sigma_prop(one, *samples[0], pot, data, d_sky)
        out.append(s[0] / den - 1.0)
    return np.concatenate(out)


def boot_summary(boots):
    """Spread of the replicas; replicas that are not finite (no signal left in a tiny sample) are counted, not used."""
    ok = np.isfinite(boots)
    b = boots[ok]
    return dict(n=int(len(boots)), n_nonfinite=int((~ok).sum()), std=float(np.std(b, ddof=1)), mean=float(np.mean(b)),
                p16=float(np.percentile(b, 16)), p84=float(np.percentile(b, 84)))


def shift(zv, zr, runs, pot, data, nboot, m08=None, rng=None):
    """Central signed shift (D_sky a and b) and its paired-bootstrap MC-statistical error on `runs`."""
    sv, tv = subset(zv, runs)
    sr, tr = subset(zr, runs)
    pot_mc = float(pot.sum())
    d_sky_a = data["d_sky_cv"]
    cv, cr = central(sv, tv, pot_mc, data, d_sky_a), central(sr, tr, pot_mc, data, d_sky_a)
    res = dict(n_runs=int(len(runs)), pot_mc=pot_mc, variant=cv, reference=cr,
               delta_a=cv["sigma"] / cr["sigma"] - 1.0,
               truth_max_abs_diff_per_run=float(np.abs(tv - tr).max()))
    if m08 is not None:
        Yv = {k: np.float64(v) for k, v in cv["yields"].items()}
        Yr = {k: np.float64(v) for k, v in cr["yields"].items()}
        try:
            skv, skv_err, fitv = d_sky_refit(m08, sv, cv["f_pot"], Yv, data)
            skr, skr_err, fitr = d_sky_refit(m08, sr, cr["f_pot"], Yr, data)
        except (np.linalg.LinAlgError, RuntimeError) as err:     # singular joint fit / curve_fit failure
            res["refit_b"] = dict(failed=f"{type(err).__name__}: {err}")
        else:
            bv, br = central(sv, tv, pot_mc, data, skv), central(sr, tr, pot_mc, data, skr)
            res["refit_b"] = dict(d_sky_variant=skv, d_sky_variant_err=skv_err, d_sky_reference=skr,
                                  d_sky_reference_err=skr_err, m_pred_variant=fitv["m_pred"],
                                  m_pred_reference=fitr["m_pred"], sigma_variant=bv["sigma"],
                                  sigma_reference=br["sigma"], delta_b=bv["sigma"] / br["sigma"] - 1.0)
    if nboot:
        Mv, Mr = per_run_matrix(sv, runs), per_run_matrix(sr, runs)
        assert np.allclose(Mv.sum(0) * cv["f_pot"], [cv["yields"][c] for c in CATS], rtol=1e-10, atol=1e-9)
        boots = bootstrap([(Mv, tv[:, 0]), (Mr, tr[:, 0])], pot, data, d_sky_a, nboot, rng)
        res["bootstrap_a"] = boot_summary(boots)
    return res


# ---------------------------------------------------------------------------------------------------- --relaxed-26
# PLAN.md section 8 (2026-12-13; option (2), the user's decision): each toolchain processing draws every event's bunch
# time anew, so the first-26-bunch cut keeps a different random third of the MC in each sample (the 44-knob
# reprocessing of v1.0's own WCSim events moves sigma by -10 % through that alone). Here the MC rates are compared over
# the whole spill, and their ratios are applied to the paper's CV yields. This assumes the variation does not change
# the time distribution of any category (checked: the first-26-bunch fractions agree across the samples).
EXT = CATS.index("Ext")
SIGNAL_SIDE = np.isin(np.arange(len(CATS)), (CATS.index("sig"), CATS.index("OOFV_nu")))   # denominator of Eq. 26
RELAXED_PARTS = dict(all=np.ones(len(CATS), bool),                 # every category takes its ratio (the result)
                     ext_fixed=np.arange(len(CATS)) != EXT,        # External held at the CV
                     signal_only=SIGNAL_SIDE,                      # only nuNCQE in and outside the FV
                     background_only=~SIGNAL_SIDE)                 # only the MC backgrounds


def cv_base(data):
    """The paper's CV MC yields per category and f (v1.0, all runs, MC_POT_Empirical, first 26 bunches; V1)."""
    z = load_sel("v10")
    s, t = subset(z, z["runs"])
    c = central(s, t, MC_POT_Empirical, data, data["d_sky_cv"])
    Y = np.array([c["yields"][k] for k in CATS])
    return Y, float(f_of(Y, data, data["d_sky_cv"]))


def relaxed_deltas(k, Mv, Mr, Y_cv, f_cv, data):
    """For run multiplicities k (..., n_runs): rate ratio r_c = all-bunch yield of the variant / of the reference per
    category (the same runs on both sides, so the POT cancels) and delta = f(Y_cv x r) / f_cv - 1 for each entry of
    RELAXED_PARTS (categories outside the part keep r = 1). D_off-beam and D_sky stay at the CV values."""
    yv, yr = k @ Mv, k @ Mr
    r = np.divide(yv, yr, out=np.ones_like(yv), where=yr > 0)
    d = {name: f_of(Y_cv * np.where(m, r, 1.0), data, data["d_sky_cv"]) / f_cv - 1.0 for name, m in RELAXED_PARTS.items()}
    return d, r


def shift_relaxed(zv, zr, runs, data, nboot, rng, chunk=500):
    """--relaxed-26 shift of the variant against the reference on `runs`, with its paired bootstrap over runs."""
    sv, _ = subset(zv, runs)
    sr, _ = subset(zr, runs)
    Mv, Mr = per_run_matrix(sv, runs, relax26=True), per_run_matrix(sr, runs, relax26=True)
    Y_cv, f_cv = cv_base(data)
    one = np.ones(len(runs))
    d, r = relaxed_deltas(one, Mv, Mr, Y_cv, f_cv, data)
    res = dict(method="relaxed26_rate_ratio", n_runs=int(len(runs)), f_cv=f_cv,
               cv_yields={c: float(y) for c, y in zip(CATS, Y_cv)},
               rate_ratio={c: float(x) for c, x in zip(CATS, r)},
               allbunch_yield_variant_unscaled={c: float(x) for c, x in zip(CATS, Mv.sum(0))},
               allbunch_yield_reference_unscaled={c: float(x) for c, x in zip(CATS, Mr.sum(0))},
               delta_a=float(d["all"]), **{f"delta_{k}": float(v) for k, v in d.items() if k != "all"})
    if nboot:
        boots, ratios = {k: [] for k in RELAXED_PARTS}, []
        for start in range(0, nboot, chunk):
            k = rng.multinomial(len(runs), one / len(runs), size=min(chunk, nboot - start)).astype(float)
            db, rb = relaxed_deltas(k, Mv, Mr, Y_cv, f_cv, data)
            for name in boots:
                boots[name].append(db[name])
            ratios.append(rb)
        res["bootstrap_a"] = boot_summary(np.concatenate(boots["all"]))
        for name in RELAXED_PARTS:
            if name != "all":
                res[f"bootstrap_{name}"] = boot_summary(np.concatenate(boots[name]))
        res["rate_ratio_std"] = {c: float(s) for c, s in zip(CATS, np.std(np.concatenate(ratios), axis=0, ddof=1))}
    return res


def print_relaxed(name, res):
    b = res.get("bootstrap_a", {})
    print(f"{name}: {res['n_runs']} runs, first-26-bunch cut relaxed for the MC; rate ratios on the CV yields "
          f"(f_CV {res['f_cv']:.4f}; POT cancels)")
    print("  all-bunch rate ratio: " + ", ".join(
        f"{c} {res['rate_ratio'][c]:.3f}" + (f" ± {res['rate_ratio_std'][c]:.3f}" if "rate_ratio_std" in res else "")
        for c in CATS))
    print(f"  delta = {100 * res['delta_a']:+.2f} % ± {100 * b.get('std', float('nan')):.2f} % (paired bootstrap, "
          f"{b.get('n', 0)} replicas; mean {100 * b.get('mean', float('nan')):+.2f} %)")
    for part in ("ext_fixed", "signal_only", "background_only"):
        bp = res.get(f"bootstrap_{part}", {})
        print(f"    {part:16s} {100 * res[f'delta_{part}']:+.2f} % ± {100 * bp.get('std', float('nan')):.2f} %")
    if b.get("n_nonfinite"):
        print(f"  ({b['n_nonfinite']} of {b['n']} replicas not finite and left out)")
    print(f"  runs dropped for a truth mismatch (partially processed): {len(res.get('runs_dropped_truth_mismatch', []))}")


# ---------------------------------------------------------------------------------------------------- commands
def cmd_select(a):
    files = run_files(a.dir)
    if not files:
        sys.exit(f"no MC_<run>.root files in {a.dir}")
    out = CACHE / f"sel_{a.tag}.npz"
    if out.exists():
        sys.exit(f"{out} exists; choose a new --tag")
    CACHE.mkdir(parents=True, exist_ok=True)
    print(f"selecting {len(files)} files in {a.dir} with {a.workers} workers ...", flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        res = list(ex.map(_select_one, files.items(), chunksize=4))
    runs = np.array([r for r, _, _ in res], dtype=np.int64)
    truth = np.array([t for _, _, t in res])
    parts = [(r, s) for r, s, _ in res if s is not None]
    arrays = {k: np.concatenate([s[k] for _, s in parts]) for k in SEL_KEYS}
    arrays["run"] = np.concatenate([np.full(len(s["ce"]), r, dtype=np.int64) for r, s in parts])
    np.savez(out, runs=runs, truth=truth, source=str(a.dir), **arrays)
    write_sidecar(out, inputs=[a.dir, SEL.__file__], params=dict(tag=a.tag, n_files=len(files)),
                  notes="v3 lib/selection.mc_select_file per run (unchanged); truth = per-run rows of its 6-vector")
    keep = arrays["in_win"] & arrays["in26"]
    print(f"{out}: {len(runs)} runs, {len(arrays['ce'])} selected clusters ({int(keep.sum())} in the CV selection)")


def cmd_data(a):
    out = CACHE / "data_inputs.npz"
    if out.exists():
        sys.exit(f"{out} exists")
    CACHE.mkdir(parents=True, exist_ok=True)
    d = SEL.data_selection(False, print)                  # reads v3's direction cache; writes nothing if it matches
    ref = json.loads(J08.read_text())["inputs"]
    d_sky_cv = ref["D_sky"]
    checks = dict(N_obs=(d["n_obs"], ref["N_obs"]), pre_raw=(d["pre_raw"], ref["pre_raw"]),
                  POT_1e20=(d["pot"], ref["POT_1e20"]), triggers=(d["trig"], ref["triggers"]))
    for k, (got, want) in checks.items():
        print(f"  {k}: {got} (08: {want}) {'ok' if got == want else 'MISMATCH'}")
    if any(got != want for got, want in checks.values()):
        sys.exit("data inputs differ from 08_systematics.json: not cached")
    np.savez(out, n_obs=d["n_obs"], pre_raw=d["pre_raw"], pot=d["pot"], trig=d["trig"], t_spill=d["t_spill"],
             d_sky_cv=d_sky_cv)
    write_sidecar(out, inputs=[SEL.__file__, J08], params=dict(d_sky_cv=d_sky_cv),
                  notes="v3 data_selection (data dir per lib/paths.py); D_sky (a) = 08 CV value")
    print(f"wrote {out}")


def cmd_skim_closure(a):
    full, skim = run_files(a.full), run_files(a.skim)
    runs = sorted(set(full) & set(skim))
    if not runs:
        sys.exit("no common runs")
    report = dict(created=datetime.datetime.now().isoformat(timespec="seconds"), full=str(a.full), skim=str(a.skim),
                  runs=runs, per_run={})
    for r in runs:
        sf, tf = SEL.mc_select_file(str(full[r]))
        ss, ts = SEL.mc_select_file(str(skim[r]))
        same_sel = (sf is None) == (ss is None) and (sf is None or all(
            np.array_equal(sf[k], ss[k], equal_nan=np.issubdtype(sf[k].dtype, np.floating)) for k in SEL_KEYS))
        same_truth = np.array_equal(tf, ts)
        branches = {}
        with uproot.open(full[r]) as F, uproot.open(skim[r]) as S:
            for tree in ("phaseIITriggerTree", "phaseIITankClusterTree"):
                if F[tree].num_entries != S[tree].num_entries:
                    branches[tree] = "entries differ"
                    continue
                for b in S[tree].keys():
                    # same values, nesting and dtype (NaN == NaN); a structure mismatch is a difference, not an error
                    if not ak.array_equal(F[tree][b].array(), S[tree][b].array(), equal_nan=True, dtype_exact=True):
                        branches[f"{tree}:{b}"] = "differs"
        report["per_run"][r] = dict(selection_identical=bool(same_sel), truth_identical=bool(same_truth),
                                    n_selected=0 if sf is None else int(len(sf["ce"])), branch_differences=branches)
        print(f"  run {r}: selection {'identical' if same_sel else 'DIFFERS'}, truth {'identical' if same_truth else 'DIFFERS'}, "
              f"{report['per_run'][r]['n_selected']} clusters, branch differences: {branches or 'none'}")
    report["pass"] = all(v["selection_identical"] and v["truth_identical"] and not v["branch_differences"]
                         for v in report["per_run"].values())
    out = OUT / "skim_closure" / f"{a.out}.json"
    if out.exists():
        sys.exit(f"{out} exists")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    write_sidecar(out, inputs=[a.full, a.skim, SEL.__file__], params=dict(runs=runs))
    print(f"skim closure: {'PASS' if report['pass'] else 'FAIL'} ({len(runs)} runs); {out}")
    return 0 if report["pass"] else 1


def cmd_extract(a):
    out = OUT / f"{a.out}.json"
    if out.exists():
        sys.exit(f"{out} exists; choose a new --out")
    zv, zr, data = load_sel(a.variant), load_sel(a.ref), load_data()
    runs = np.intersect1d(zv["runs"], zr["runs"])
    # The variant re-simulates the same GENIE events, so the per-run truth vector (true FV / OOFV nuNCQE counts and
    # weights, number of events) must be identical. A difference means a partially processed run: drop it.
    tv = zv["truth"][np.searchsorted(zv["runs"], runs)]
    tr = zr["truth"][np.searchsorted(zr["runs"], runs)]
    same = (tv == tr).all(axis=1)
    truth_mismatch = [int(r) for r in runs[~same]]
    runs = runs[same]
    if a.relaxed_26:                                   # option (2) of PLAN.md section 8, 2026-12-13
        res = shift_relaxed(zv, zr, runs, data, a.nboot, np.random.default_rng(SEED))
        res.update(created=datetime.datetime.now().isoformat(timespec="seconds"), variant_tag=a.variant,
                   reference_tag=a.ref, pot_provisional=False, pot_note="not used: the POT cancels in the rate ratios",
                   runs_dropped_truth_mismatch=truth_mismatch,
                   runs_only_in_reference=int(len(np.setdiff1d(zr["runs"], runs))),
                   d_sky_a=data["d_sky_cv"], mc_stat_cv=MC_STAT_CV)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(res, indent=1))
        write_sidecar(out, inputs=[CACHE / f"sel_{a.variant}.npz", CACHE / f"sel_{a.ref}.npz", CACHE / "sel_v10.npz",
                                   CACHE / "data_inputs.npz", SEL.__file__, X.__file__],
                      params=dict(method="relaxed26_rate_ratio", nboot=a.nboot, seed=SEED, alpha_dirt=ALPHA_SCALING,
                                  d_sky="fixed CV value", base="paper CV yields (v1.0, MC_POT_Empirical)"))
        print_relaxed(a.variant, res)
        print(f"report: {out}")
        return
    pot, provisional, pot_filled = pot_per_run(runs, a.pot_dir)
    res = shift(zv, zr, runs, pot, data, a.nboot, load_08(), np.random.default_rng(SEED))
    res.update(created=datetime.datetime.now().isoformat(timespec="seconds"), variant_tag=a.variant, reference_tag=a.ref,
               pot_provisional=provisional, pot_filled_with_mean=pot_filled, runs_dropped_truth_mismatch=truth_mismatch,
               runs_only_in_reference=int(len(np.setdiff1d(zr["runs"], runs))),
               d_sky_a=data["d_sky_cv"], mc_stat_cv=MC_STAT_CV)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    write_sidecar(out, inputs=[CACHE / f"sel_{a.variant}.npz", CACHE / f"sel_{a.ref}.npz", CACHE / "data_inputs.npz",
                               SEL.__file__, X.__file__, V3 / "08_systematics.py"] + ([a.pot_dir] if a.pot_dir else []),
                  params=dict(nboot=a.nboot, seed=SEED, alpha_dirt=ALPHA_SCALING, d_sky_primary="a (fixed CV value)"))
    print_shift(a.variant, res)
    print(f"report: {out}")


def print_shift(name, res):
    b = res.get("bootstrap_a", {})
    n_filled = len(res.get("pot_filled_with_mean", []))
    print(f"{name}: {res['n_runs']} runs, POT {res['pot_mc']:.6e}{' (PROVISIONAL, uniform)' if res.get('pot_provisional') else ''}"
          f"{f' ({n_filled} runs mean-filled)' if n_filled else ''}")
    print(f"  sigma variant {res['variant']['sigma']:.4f}, reference {res['reference']['sigma']:.4f} e-38 cm^2")
    print(f"  (a) D_sky fixed:   delta = {100 * res['delta_a']:+.2f} % ± {100 * b.get('std', float('nan')):.2f} % "
          f"(paired bootstrap, {b.get('n', 0)} replicas; mean {100 * b.get('mean', float('nan')):+.2f} %)")
    if b.get("n_nonfinite"):
        print(f"      ({b['n_nonfinite']} of {b['n']} replicas not finite and left out: sample too small)")
    rb = res.get("refit_b", {})
    if "failed" in rb:
        print(f"  (b) D_sky refit:   FAILED ({rb['failed']})")
    elif rb:
        print(f"  (b) D_sky refit:   delta = {100 * rb['delta_b']:+.2f} %  (D_sky {rb['d_sky_variant']:.2f} vs "
              f"{rb['d_sky_reference']:.2f}; m_pred {rb['m_pred_variant']:.5f} vs {rb['m_pred_reference']:.5f})")
    print(f"  GENIE truth per run, max |variant - reference|: {res['truth_max_abs_diff_per_run']}; runs dropped for a "
          f"truth mismatch (partially processed): {len(res.get('runs_dropped_truth_mismatch', []))}")


def cmd_summary(a):
    """Signed shifts and the candidate budget terms of PLAN.md D7. Lists the candidates; does not choose one."""
    out = OUT / f"summary_{a.out}.json"
    if out.exists():
        sys.exit(f"{out} exists; choose a new --out")
    names = dict(bic=a.bic, inclxx=a.inclxx, rce095=a.rce095, rce105=a.rce105)
    R = {k: json.loads((OUT / f"{v}.json").read_text()) for k, v in names.items()}
    rows = {}
    methods = {r.get("method", "standard") for r in R.values()}
    if len(methods) > 1:
        sys.exit(f"the four inputs mix methods {sorted(methods)}")
    relaxed = methods == {"relaxed26_rate_ratio"}
    print(f"method: {'first-26-bunch cut relaxed for the MC, rate ratios on the CV yields' if relaxed else 'standard'}")
    print(f"{'variant':8s} {'runs':>5s} {'delta (a)':>10s} {'boot. std':>9s} {'|d|/std':>7s} {'delta (b)':>10s}  POT")
    for k, r in R.items():
        b = r["bootstrap_a"]
        db = r.get("refit_b", {}).get("delta_b")
        rows[k] = dict(delta_a=r["delta_a"], std=b["std"], n_nonfinite=b["n_nonfinite"], delta_b=db, n_runs=r["n_runs"],
                       pot_provisional=r["pot_provisional"], method=r.get("method", "standard"))
        col_b = "      n/a" if relaxed else ("   failed" if db is None else f"{100 * db:+9.2f}%")
        col_pot = "cancels" if relaxed else ("PROVISIONAL" if r["pot_provisional"] else "per run")
        print(f"{k:8s} {r['n_runs']:5d} {100 * r['delta_a']:+9.2f}% {100 * b['std']:8.2f}% {abs(r['delta_a']) / b['std']:7.2f} "
              f"{col_b}  {col_pot}")

    def within(k):                                 # consistent with no shift at the 1 sigma MC-statistical level
        return abs(rows[k]["delta_a"]) < rows[k]["std"]

    # D7 says "within the MC-statistical error (~5 %)". The error used here is each shift's own paired-bootstrap
    # spread (variant and reference MC statistics, with their correlation), not the CV's 5.18 %.
    print("\nMC-statistical error = each shift's paired-bootstrap std (not the CV's 5.18 %). A shift within it is noise-"
          "\ndominated: quoting it as a systematic partly double-counts the MC-statistics term already in the budget.")
    for k in rows:
        print(f"  {k:8s} {'consistent with 0 at 1 sigma' if within(k) else 'beyond 1 sigma'} "
              f"(|delta| / std = {abs(rows[k]['delta_a']) / rows[k]['std']:.2f})")

    pb, pi = rows["bic"]["delta_a"], rows["inclxx"]["delta_a"]
    big = max(abs(pb), abs(pi))
    if pb * pi < 0:
        rule = "opposite signs: two-sided, ± the larger"
    elif within("bic") and within("inclxx"):
        rule = "same sign, both within their MC-statistical error: two-sided, ± the larger"
    else:
        rule = "same sign, at least one beyond its MC-statistical error: TO BE DISCUSSED"
    phys = dict(two_sided=big, rule=rule)
    d95, d105 = rows["rce095"]["delta_a"], rows["rce105"]["delta_a"]
    rce = dict(two_sided=max(abs(d95), abs(d105)), half_spread=abs(d95 - d105) / 2,
               asymmetric_up=max(d95, d105, 0.0), asymmetric_down=min(d95, d105, 0.0),
               small=within("rce095") and within("rce105"), opposite_signs=d95 * d105 < 0,
               expected_signs=d95 > 0 > d105)    # less light -> fewer events selected -> larger f
    print(f"\nphysics list (secondary gamma): ±{100 * big:.2f} %  [{rule}]  (replaces the hand-entered 4.6 %)")
    print(f"r_CE (energy scale): two-sided ±{100 * rce['two_sided']:.2f} %, half-spread ±{100 * rce['half_spread']:.2f} %, "
          f"asymmetric +{100 * rce['asymmetric_up']:.2f} / {100 * rce['asymmetric_down']:.2f} %  (replaces 7.0 %)")
    print(f"  r_CE flags: both within MC stat (-> two-sided per D7): {rce['small']}; opposite signs: {rce['opposite_signs']}; "
          f"0.95 up and 1.05 down (the code's original guess; the charge x 0.95 proxy predicts the reverse): "
          f"{rce['expected_signs']}")
    if any(r["pot_provisional"] for r in rows.values()) or any(r["n_nonfinite"] for r in rows.values()):
        print("  NOT FOR THE BUDGET: uniform POT and/or non-finite bootstrap replicas in at least one input")
    out.write_text(json.dumps(dict(created=datetime.datetime.now().isoformat(timespec="seconds"), inputs=names,
                                   shifts=rows, physics_list=phys, r_ce=rce, mc_stat_cv=MC_STAT_CV,
                                   note="candidates only; the term is chosen by the analyser (PLAN.md D7)"), indent=1))
    write_sidecar(out, inputs=[OUT / f"{v}.json" for v in names.values()], params=dict(rules="PLAN.md D7"))
    print(f"summary: {out}")


def cmd_validate(a):
    zr, data = load_sel("v10"), load_data()
    j08, j07 = json.loads(J08.read_text())["inputs"], json.loads(J07.read_text())
    m08, rng, report, ok = load_08(), np.random.default_rng(SEED), {}, True

    def check(name, got, want, rtol):
        nonlocal ok
        good = bool(np.isclose(got, want, rtol=rtol, atol=0))
        ok &= good
        report[name] = dict(got=got, want=want, rtol=rtol, ok=good)
        print(f"  {'ok  ' if good else 'FAIL'} {name}: {got!r} (reference {want!r})")

    runs = zr["runs"]
    pot, provisional, pot_filled = pot_per_run(runs, a.pot_dir)
    print(f"V1: v1.0 ({len(runs)} runs) through this code against results/08_systematics.json and 07_budget.json")
    check("V1 number of runs", len(runs), N_RUNS_V10, 0)
    if pot_filled:      # the mean fill is an estimate: compare, but do not count it as a pass/fail check
        report["V1 MC POT (info, mean-filled runs)"] = dict(sum=float(pot.sum()), MC_POT_Empirical=MC_POT_Empirical,
                                                            ratio=float(pot.sum() / MC_POT_Empirical),
                                                            n_filled=len(pot_filled), filled_runs=pot_filled)
        print(f"  info V1 MC POT: sum of per-run POT {pot.sum():.6e} ({len(pot_filled)} runs mean-filled) = "
              f"{pot.sum() / MC_POT_Empirical:.6f} x MC_POT_Empirical")
    else:
        check("V1 MC POT (sum of per-run POT)", float(pot.sum()), MC_POT_Empirical, 1e-12 if provisional else 1e-5)
    check("V1 D_CIT", data["d_cit"], j08["D_CIT"], 1e-12)
    sel, truth = subset(zr, runs)
    c = central(sel, truth, MC_POT_Empirical, data, data["d_sky_cv"])
    for k in CATS:
        check(f"V1 yield {k}", c["yields"][k], j08["yields"][k], 1e-12)
    check("V1 N_true_FV", c["N_true_FV"], j08["N_true_FV"], 1e-12)
    check("V1 f", c["f"], j08["f"], 1e-12)
    check("V1 sigma", c["sigma"], j07["sigma"], 1e-12)
    sk, _, _ = d_sky_refit(m08, sel, c["f_pot"], {k: np.float64(v) for k, v in c["yields"].items()}, data)
    check("V1 D_sky refit (b) on v1.0", sk, j08["D_sky"], 1e-9)
    v3c = dict(np.load(V3 / "cache" / "mc_sel_Empirical.npz", allow_pickle=False))
    v3_run = np.array([int(re.fullmatch(r"MC_(\d+)\.root", n).group(1)) for n in v3c["files"]])[v3c["fidx"]]
    order_v3, order_me = np.lexsort((v3c["ce"], v3_run)), np.lexsort((zr["ce"], zr["run"]))
    same = len(order_v3) == len(order_me) and all(np.array_equal(
        v3c[k][order_v3], zr[k][order_me], equal_nan=np.issubdtype(zr[k].dtype, np.floating)) for k in SEL_KEYS)
    report["V1 selection = v3 cache mc_sel_Empirical.npz, cluster by cluster"] = same
    ok &= same
    print(f"  {'ok  ' if same else 'FAIL'} V1 selection identical to v3's cache, cluster by cluster ({len(order_me)} clusters)")

    print("V2: v1.0 against itself (paired)")
    r2 = shift(zr, zr, runs, pot, data, 2000, m08, rng)
    b2 = r2["bootstrap_a"]
    good2 = r2["delta_a"] == 0.0 and r2["refit_b"]["delta_b"] == 0.0 and b2["std"] == 0.0 and b2["mean"] == 0.0
    report["V2"] = dict(delta_a=r2["delta_a"], delta_b=r2["refit_b"]["delta_b"], bootstrap=b2, ok=good2)
    ok &= good2
    print(f"  {'ok  ' if good2 else 'FAIL'} delta (a) {r2['delta_a']}, (b) {r2['refit_b']['delta_b']}, bootstrap std {b2['std']}")

    print("V4: one-sample run-level bootstrap of v1.0 against 08's MC statistics (event-level, 5.18 %)")
    mc08 = json.loads(J08.read_text())["reweighting"]["mc_stat"]
    b4 = boot_summary(bootstrap([(per_run_matrix(sel, runs), truth[:, 0])], pot, data, data["d_sky_cv"], 4000, rng))
    ratio4 = b4["std"] / (mc08["delta"] / 100)
    good4 = abs(ratio4 - 1) < 0.10 and b4["n_nonfinite"] == 0
    report["V4"] = dict(bootstrap=b4, mc_stat_08_delta_pct=mc08["delta"], mc_stat_08_bootstrap_pct=mc08["bootstrap_std"],
                        ratio=float(ratio4), ok=bool(good4))
    ok &= good4
    print(f"  {'ok  ' if good4 else 'FAIL'} run-level {100 * b4['std']:.2f} % vs 08 delta method {mc08['delta']:.2f} % "
          f"(event-level bootstrap {mc08['bootstrap_std']:.2f} %): ratio {ratio4:.3f}, pass within 10 %")

    print("V3: v1.0 on a random 95 % of runs against all runs (POT bookkeeping)")
    sub = np.sort(rng.choice(runs, size=int(round(0.95 * len(runs))), replace=False))
    pot_sub = pot[np.searchsorted(runs, sub)]
    s3, t3 = subset(zr, sub)
    c3 = central(s3, t3, float(pot_sub.sum()), data, data["d_sky_cv"])
    d3 = c3["sigma"] / c["sigma"] - 1
    expect = MC_STAT_CV * np.sqrt(1 / 0.95 - 1)             # spread of a 95 % subset around the full sample
    good3 = abs(d3) < 3 * expect
    report["V3"] = dict(n_runs=int(len(sub)), delta=float(d3), expected_spread=float(expect), ok=bool(good3))
    ok &= good3
    print(f"  {'ok  ' if good3 else 'FAIL'} delta {100 * d3:+.2f} % (expected spread ±{100 * expect:.2f} %, pass < 3 x)")

    stem = f"validate_{datetime.date.today()}{'' if a.pot_dir else '_uniformpot'}"
    out, n = OUT / "validation" / f"{stem}.json", 1
    while out.exists():                                     # never overwrite an earlier report
        n += 1
        out = OUT / "validation" / f"{stem}_{n}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(ok=bool(ok), pot_provisional=provisional, checks=report), indent=1, default=float))
    write_sidecar(out, inputs=[CACHE / "sel_v10.npz", CACHE / "data_inputs.npz", J08, J07, V3 / "cache" / "mc_sel_Empirical.npz"]
                  + ([a.pot_dir] if a.pot_dir else []), params=dict(seed=SEED))
    print(f"\nvalidation: {'PASS' if ok else 'FAIL'}; {out}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select")
    s.add_argument("--dir", required=True)
    s.add_argument("--tag", required=True)
    s.add_argument("--workers", type=int, default=14)
    sub.add_parser("data")
    c = sub.add_parser("skim-closure")
    c.add_argument("--full", required=True)
    c.add_argument("--skim", required=True)
    c.add_argument("--out", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--variant", required=True)
    e.add_argument("--ref", default="v10")
    e.add_argument("--pot-dir")
    e.add_argument("--nboot", type=int, default=10000)
    e.add_argument("--out", required=True)
    e.add_argument("--relaxed-26", action="store_true",
                   help="MC over the whole spill (first-26-bunch cut dropped); per-category rate ratios applied to the "
                        "paper's CV yields (PLAN.md section 8, 2026-12-13); --pot-dir is not used")
    v = sub.add_parser("validate")
    v.add_argument("--pot-dir")
    m = sub.add_parser("summary", help="the four extract outputs (their --out names) -> signed shifts, D7 candidates")
    for k in ("bic", "inclxx", "rce095", "rce105"):
        m.add_argument(f"--{k}", required=True)
    m.add_argument("--out", required=True)
    a = ap.parse_args()
    return {"select": cmd_select, "data": cmd_data, "skim-closure": cmd_skim_closure, "extract": cmd_extract,
            "validate": cmd_validate, "summary": cmd_summary}[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main())

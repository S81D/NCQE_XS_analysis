#!/usr/bin/env python3
"""ladder_xs.py: extracted nuNCQE cross section for the ladder rungs (../PLAN.md "Ladder, weights and splicing"):
  R0  GENIE Base (production MC_GENIE-Base)                       paper's base-GENIE de-excitation comparison
  R1  GENIE Empirical (production MC_GENIE-O16)                   paper CV
  R2  R1 with the NC-elastic final state of every S event from NEUT 6.1.4, de-excitation o16_deexcitation (rung B)
  R3  the same with NucDeEx                                                                               (rung B)
S = GENIE NC QE on 16O in tank water (all flavours). Rung B keeps GENIE's neutrinos, vertices and rate, so only the
selection efficiency of the S events changes; <sigma_GENIE> (N_true) is the same for R1, R2 and R3.

Extraction: the v3 analysis's own paper Eq. 26 / 28 (lib.extraction, imported unmodified), with the data inputs of
results/08_systematics.json (N_obs, D_CIT, D_sky, POT, alpha). For R2/R3, per S class c
  c = sig (FV nu), OOFV_nu (tank, outside FV, nu), nubar (FV nubar), OOFV_nubar (tank, outside FV, nubar)
the GENIE CV yield is replaced by  f_POT * N_c * eps_c,V :
  N_c      truth total of class c in the full GENIE Empirical sample (3922 files; TunedCV weights are 1 here, checked)
  eps_c,V  NEUT selection probability of a class-c carrier: per carrier the fraction of its draws selected (CV), mean
           over carriers, SE clustered by carrier (the compare_cutflow_pooled.py estimator), 135 CV runs.
This is exact in expectation only if S contains every truth event of the four classes; checked run by run below.
All other yields (NC other, CC, the rest of OOFV, External x alpha) and D_CIT, D_sky stay R1's (D_sky as for R0 in 08).

Uncertainties (quoted, not plotted by default):
  data stat   paper convention sqrt(N_obs) / (M_sig + M_OOFVnu) x <sigma>
  MC stat     linear propagation (numerical Jacobian) of independent inputs: GENIE selected yields per component and
              the unselected truth remainders (sum w^2), NEUT eps (clustered SE, R3/R2 covariance from the paired
              carriers). For R1 this is 08's delta method (must reproduce 5.18 %). NEUT part cross-checked by a carrier
              bootstrap.
Checks (the script stops on failure of an exact one): R1 and R0 reproduce 08 (yields, f, sigma); GENIE's own eps in
the estimator returns R1; S covers the four classes in every run with a GENIE file; no carrier outside them except S
events the analysis truth masks call External (4 at the tank bottom; recorded with a bound, none selected); R3 and R2
share carriers; selected NEUT draws fall in their carrier's class; per-carrier selection = the splice_pooled_v1 splice;
the nu part reproduces compare_pooled_v1's final-stage fractions; Base cut flow ends in the Base v3 cache selection.

Writes only results/stage6_ladder/<tag>/ (refuses an existing directory): ladder.json, neut_carriers.npz,
genie_truth_per_file.npz, base_cutflow.json, with provenance sidecars. Reads the v3 caches; writes nothing there.

Usage: ladder_xs.py --tag ladder_v1 [--workers 14] [--exclude 28] [--stats-dir gpvm_outputs/stage6_stats]
"""
import argparse
import collections
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import splice_proto as SP  # noqa: E402  (v3 lib read-only; cv_weight = 1 for CV-only NEUT ntuples; cutflow_file)
import compare_cutflow_pooled as CP  # noqa: E402
from splice_proto import S3, X3, write_sidecar  # noqa: E402
from lib.constants import MC_POT_Empirical, MC_POT_Base, ALPHA_SCALING  # noqa: E402

PROJECT = Path(__file__).resolve().parents[1]
BASE_DIR = Path("/workspace/hep/ANNIE/NCQE-GENIE-samples/MC_GENIE-Base")
CACHE_E = SP.V3 / "cache" / "mc_sel_Empirical.npz"
CACHE_B = SP.V3 / "cache" / "mc_sel_Base.npz"
RES08 = SP.V3 / "results" / "08_systematics.json"
COMPARE = PROJECT / "results/stage6_proto/compare_pooled_v1/compare_cutflow.json"
SPLICE = PROJECT / "results/stage6_proto/splice_pooled_v1"
CLASSES = ("sig", "OOFV_nu", "nubar", "OOFV_nubar")     # the S classes (16O NC QE, by true vertex and flavour)
VARIANTS = CP.VARIANTS                                  # R3, R2
RUNGS = ("R0", "R1", "R2", "R3")
# selected-yield components of the GENIE MC (disjoint; sum = lib.extraction.yields categories)
COMPONENTS = ("sig", "OOFV_nu", "nubar", "OOFV_nubar", "NCother", "CC", "OOFV_rest", "Ext")
SEED = 20261207


def class_masks(tm):
    """Per event: the four S classes from the v3 truth masks, plus S-like events outside the tank (must not occur)."""
    tank_out = ~tm["ext"] & ~tm["fv"]
    return dict(sig=tm["fv"] & tm["nu"], OOFV_nu=tank_out & tm["nu"], nubar=tm["fv"] & tm["nubar"],
                OOFV_nubar=tank_out & tm["nubar"], ext=tm["ext"] & (tm["nu"] | tm["nubar"]))


def component_masks(sel):
    """Per selected cluster: the COMPONENTS (lib.selection categories, OOFV split by flavour of the NC QE 16O)."""
    cat, onu, onb = sel["cat"], sel["oofv_nu"], sel["oofv_nubar"]
    return dict(sig=cat == 0, OOFV_nu=onu, nubar=cat == 3, OOFV_nubar=onb, NCother=cat == 1, CC=cat == 2,
                OOFV_rest=(cat == 4) & ~onu & ~onb, Ext=cat == 5)


def run_of(name):
    return int(name.split("_")[1].split(".")[0])


# --------------------------------------------------------------------------------------- GENIE passes (workers)
def genie_truth_work(args):
    """Empirical file: per S class [sum w, count, sum w^2, count of w != 1]."""
    i, path = args
    tm, w = SP.truth_per_event(path)
    m = class_masks(tm)
    out = np.array([[w[m[c]].sum(), m[c].sum(), (w[m[c]] ** 2).sum(), (np.abs(w[m[c]] - 1) > 1e-9).sum()]
                    for c in CLASSES + ("ext",)])
    return i, out


def base_cutflow_work(args):
    """Base file: cut flow (splice_proto.cutflow_file) of the sig and OOFV_nu classes, weighted, per stage + total."""
    i, path = args
    last, final = SP.cutflow_file(path)
    tm, w = SP.truth_per_event(path)
    m = class_masks(tm)
    n_st = len(SP.STAGES)
    out = {c: np.array([w[m[c] & (last >= s)].sum() for s in range(n_st)] + [w[m[c]].sum()]) for c in ("sig", "OOFV_nu")}
    return i, out, sorted(final)


def genie_truth_pass(workers):
    names = sorted(f for f in os.listdir(SP.GENIE_DIR) if f.endswith(".root"))
    per_file = np.zeros((len(names), len(CLASSES) + 1, 4))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, out in ex.map(genie_truth_work, [(i, str(SP.GENIE_DIR / n)) for i, n in enumerate(names)], chunksize=8):
            per_file[i] = out
    return names, per_file


def base_cutflow_pass(workers):
    names = sorted(f for f in os.listdir(BASE_DIR) if f.endswith(".root"))
    cache = dict(np.load(CACHE_B, allow_pickle=False))
    if list(cache["files"]) != names:
        raise SystemExit("Base file list differs from the v3 Base cache")
    tot = {c: 0 for c in ("sig", "OOFV_nu")}
    mismatch = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, out, final in ex.map(base_cutflow_work, [(i, str(BASE_DIR / n)) for i, n in enumerate(names)], chunksize=8):
            for c in tot:
                tot[c] = tot[c] + out[c]
            if final != sorted(cache["ce"][cache["fidx"] == i].astype(int).tolist()):
                mismatch.append(names[i])
    cv = cache["in_win"] & cache["in26"]
    res = dict(files=len(names), files_mismatching_v3_cache=mismatch, stages=SP.STAGES + ["(all events of the class)"])
    for c in tot:
        res[c] = dict(weighted=tot[c].tolist(), fraction=(tot[c][:-1] / tot[c][-1]).tolist())
    res["checks"] = dict(N_true_FV_equals_cache=bool(np.isclose(tot["sig"][-1], cache["truth"][0])),
                         N_true_OOFV_equals_cache=bool(np.isclose(tot["OOFV_nu"][-1], cache["truth"][2])),
                         M_sig_final_equals_cache=bool(np.isclose(tot["sig"][-2], cache["w"][cv & (cache["cat"] == 0)].sum())),
                         M_OOFVnu_final_equals_cache=bool(np.isclose(tot["OOFV_nu"][-2], cache["w"][cv & cache["oofv_nu"]].sum())))
    return res


# --------------------------------------------------------------------------------------- NEUT pass
def neut_carriers(v, runs, stats_dir):
    """Per carrier (run, GENIE entry) of variant v: class, draws, CV-selected draws, selected draws in another class.
    Per-file checks as compare_cutflow_pooled.neut_flow (entries = keys, mcEntryNumber, draws per carrier = ndraw)."""
    rows = []
    for r in runs:
        src = CP.source(v, r, stats_dir)
        sel, _ = S3.mc_select_file(str(src["ntuple"]))
        tm, _ = SP.truth_per_event(src["ntuple"])
        car = src["read_keys"]()
        n_ev = len(tm["fv"])
        mc_entry = uproot.open(src["ntuple"])["phaseIITriggerTree"]["mcEntryNumber"].array(library="np")
        draws = collections.Counter(car.values())
        if n_ev != len(car) or sorted(car) != list(range(n_ev)) or not np.array_equal(mc_entry, np.arange(n_ev)) \
                or set(draws.values()) != {src["ndraw"]}:
            raise SystemExit(f"{v} run {r}: key/ntuple consistency check failed ({src['ntuple']})")
        m = class_masks(tm)
        ev_class = np.full(n_ev, -1, dtype=int)        # -1: in none of the classes; 4: S-like outside the tank
        for k, c in enumerate(CLASSES + ("ext",)):
            ev_class[m[c]] = k
        sel_class = np.full(n_ev, -2, dtype=int)       # class of the CV-selected cluster (-2: event not selected)
        if sel is not None:
            cv = sel["in_win"] & sel["in26"]
            cm = component_masks(sel)
            sc = np.full(len(sel["ce"]), -1, dtype=int)
            for k, c in enumerate(CLASSES):
                sc[cm[c]] = k
            if len(np.unique(sel["ce"][cv])) != cv.sum():
                raise SystemExit(f"{v} run {r}: more than one CV-selected cluster in an event")
            sel_class[sel["ce"][cv]] = sc[cv]
        ev_car = np.array([car[k] for k in range(n_ev)])
        for g in np.unique(ev_car):
            idx = np.flatnonzero(ev_car == g)
            cls = np.unique(ev_class[idx])
            if len(cls) != 1:
                raise SystemExit(f"{v} run {r} carrier {g}: draws in different truth classes {cls}")
            s = sel_class[idx]
            rows.append((r, int(g), int(cls[0]), len(idx), int((s == cls[0]).sum()), int(((s != -2) & (s != cls[0])).sum())))
    a = np.array(rows, dtype=np.int64)
    return dict(run=a[:, 0], carrier=a[:, 1], cls=a[:, 2], ndraw=a[:, 3], nsel=a[:, 4], nsel_other=a[:, 5])


# --------------------------------------------------------------------------------------- extraction model
def sel_components(z, f_pot):
    """POT-scaled CV yields and sums of w^2 per component, from a v3 selection cache."""
    w = np.where(np.isfinite(z["w"]), z["w"], 0.0)
    cv = z["in_win"] & z["in26"]
    cm = component_masks(z)
    return ({c: float(w[cv & cm[c]].sum()) for c in COMPONENTS},
            {c: float((w[cv & cm[c]] ** 2).sum()) for c in COMPONENTS}, f_pot)


class Model:
    """sigma of every rung as a function of one parameter vector of independent inputs (unscaled MC sums, NEUT eps,
    N_obs); MC statistics and correlations by linear propagation."""

    def __init__(self, D, E, B, truth_E, eps, eps_cov):
        self.D = D                                       # data inputs: n_obs, d_cit, d_sky, pot (1e20), alpha
        self.names, vals, var = [], [], []

        def add(name, v, s2):
            self.names.append(name); vals.append(v); var.append(s2)
        yE, vE, self.fE = E
        yB, vB, self.fB = B[:3]                          # B[3]: Base truth FV nuNCQE (sum w, sum w^2)
        for c in COMPONENTS:
            add(f"E_y_{c}", yE[c], vE[c])
        for c in CLASSES:                                # unselected truth remainder of the class: N_c - y_c
            add(f"E_u_{c}", truth_E[c]["w"] - yE[c], truth_E[c]["w2"] - vE[c])
        for c in COMPONENTS:
            add(f"B_y_{c}", yB[c], vB[c])
        add("B_u_sig", B[3]["w"] - yB["sig"], B[3]["w2"] - vB["sig"])
        self.i_eps = {}
        for v in VARIANTS:
            for c in CLASSES:
                self.i_eps[(v, c)] = len(self.names)
                add(f"eps_{v}_{c}", eps[v][c], 0.0)
        add("N_obs", float(D["n_obs"]), float(D["n_obs"]))
        self.theta = np.array(vals, dtype=float)
        self.cov = np.diag(var)
        for c in CLASSES:                                # R3/R2 covariance from the paired carriers
            i3, i2 = self.i_eps[("R3", c)], self.i_eps[("R2", c)]
            self.cov[np.ix_([i3, i2], [i3, i2])] = eps_cov[c]
        self.ix = {n: k for k, n in enumerate(self.names)}
        self.mc = np.array([not n.startswith("N_obs") for n in self.names])

    def yields(self, th, rung):
        """lib.extraction.yields-style dict (POT-scaled, External x alpha) and the POT-scaled true FV nuNCQE count."""
        g = lambda n: th[self.ix[n]]
        a = self.D["alpha"]
        if rung == "R0":
            f, p = self.fB, "B"
        else:
            f, p = self.fE, "E"
        y = {c: g(f"{p}_y_{c}") for c in COMPONENTS}
        if rung in ("R2", "R3"):                         # S classes: N_c x eps_c,V (N_c = selected + unselected)
            for c in CLASSES:
                y[c] = (g(f"E_y_{c}") + g(f"E_u_{c}")) * g(f"eps_{rung}_{c}")
        Y = dict(sig=f * y["sig"], OOFV_nu=f * y["OOFV_nu"], NCother=f * y["NCother"], CC=f * y["CC"],
                 nubar=f * y["nubar"], OOFV_other=f * (y["OOFV_nubar"] + y["OOFV_rest"]), Ext=f * a * y["Ext"])
        T = f * (g(f"{p}_y_sig") + g(f"{p}_u_sig"))
        return Y, T

    def sigma(self, th, rung):
        Y, T = self.yields(th, rung)
        n_obs = th[self.ix["N_obs"]]
        return X3.extract_f(Y, n_obs, self.D["d_cit"], self.D["d_sky"]) * X3.sigma_genie(T, self.D["pot"])

    def all_sigma(self, th):
        return np.array([self.sigma(th, r) for r in RUNGS])

    def jacobian(self):
        J = np.zeros((len(RUNGS), len(self.theta)))
        for k in range(len(self.theta)):
            h = 1e-6 * max(abs(self.theta[k]), 1e-3)
            tp, tm = self.theta.copy(), self.theta.copy()
            tp[k] += h; tm[k] -= h
            J[:, k] = (self.all_sigma(tp) - self.all_sigma(tm)) / (2 * h)
        return J


def eps_from_carriers(C, v):
    """Per class: eps (mean over carriers of selected/ndraw), clustered SE, number of carriers, and the per-carrier p."""
    p = C[v]["nsel"] / C[v]["ndraw"]
    out = {}
    for k, c in enumerate(CLASSES):
        m = C[v]["cls"] == k
        out[c] = dict(eps=float(p[m].mean()) if m.any() else 0.0,
                      se=float(p[m].std(ddof=1) / np.sqrt(m.sum())) if m.sum() > 1 else 0.0,
                      carriers=int(m.sum()), selected_draws=int(C[v]["nsel"][m].sum()),
                      carriers_with_selected_draw=int((C[v]["nsel"][m] > 0).sum()))
    return out, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--workers", type=int, default=14)
    ap.add_argument("--runs", default="0-139")
    ap.add_argument("--exclude", default="28")
    ap.add_argument("--stats-dir", type=Path, default=PROJECT / "gpvm_outputs/stage6_stats")
    ap.add_argument("--out-root", type=Path, default=PROJECT / "results/stage6_ladder")
    ap.add_argument("--n-boot", type=int, default=4000)
    args = ap.parse_args()
    out = args.out_root / args.tag
    if out.exists():
        raise SystemExit(f"{out} exists: choose another --tag (outputs are never overwritten)")
    t0 = time.time()
    checks = {}

    # ---- data inputs of the adopted extraction (08) and the GENIE CV / Base selections (v3 caches, read-only)
    R08 = json.loads(RES08.read_text())["inputs"]
    D = dict(n_obs=R08["N_obs"], d_cit=R08["D_CIT"], d_sky=R08["D_sky"], pot=R08["POT_1e20"], alpha=R08["alpha_dirt"])
    if D["alpha"] != ALPHA_SCALING:
        raise SystemExit("alpha in 08 differs from lib.constants.ALPHA_SCALING")
    zE = dict(np.load(CACHE_E, allow_pickle=False))
    zB = dict(np.load(CACHE_B, allow_pickle=False))
    fE, fB = D["pot"] / (MC_POT_Empirical / 1e20), D["pot"] / (MC_POT_Base / 1e20)
    YE, YB = X3.yields(zE, fE), X3.yields(zB, fB)
    checks["yields_R1_equal_08"] = all(np.isclose(YE[c], R08["yields"][c], rtol=1e-12) for c in YE)
    checks["yields_R0_equal_08"] = all(np.isclose(YB[c], R08["yields_base"][c], rtol=1e-12) for c in YB)

    # ---- GENIE Empirical truth per file (class totals N_c), Base cut flow
    print("GENIE Empirical truth pass ...", flush=True)
    g_names, g_per_file = genie_truth_pass(args.workers)
    if list(zE["files"]) != g_names:
        raise SystemExit("Empirical file list differs from the v3 cache")
    tot = g_per_file.sum(0)
    truth_E = {c: dict(w=float(tot[k, 0]), n=int(tot[k, 1]), w2=float(tot[k, 2]), w_not_1=int(tot[k, 3]))
               for k, c in enumerate(CLASSES)}
    truth_E_ext = dict(w=float(tot[4, 0]), n=int(tot[4, 1]))
    checks["N_sig_equals_cache"] = bool(np.isclose(truth_E["sig"]["w"], zE["truth"][0]))
    checks["N_OOFV_nu_equals_cache"] = bool(np.isclose(truth_E["OOFV_nu"]["w"], zE["truth"][2]))
    checks["truth_weights_not_1_in_S_classes"] = sum(truth_E[c]["w_not_1"] for c in CLASSES)
    print(f"  {time.time() - t0:.0f} s; N_c: " + ", ".join(f"{c} {truth_E[c]['w']:.0f}" for c in CLASSES)
          + f"; NC QE 16O outside the analysis tank cylinder (External, mostly rock) {truth_E_ext['n']}", flush=True)
    print("Base cut-flow pass ...", flush=True)
    base_cf = base_cutflow_pass(args.workers)
    checks["base_cutflow"] = dict(base_cf["checks"], files_mismatching_v3_cache=len(base_cf["files_mismatching_v3_cache"]))
    print(f"  {time.time() - t0:.0f} s; {checks['base_cutflow']}", flush=True)

    # ---- NEUT carriers (135 runs where both variants have their files)
    excluded = CP.parse_runs(args.exclude) if args.exclude.strip() else []
    runs, skipped = [], []
    for r in (r for r in CP.parse_runs(args.runs) if r not in excluded):
        miss = [str(p) for v in VARIANTS for p in (CP.source(v, r, args.stats_dir)["ntuple"],
                                                    CP.source(v, r, args.stats_dir)["keys_path"]) if not p.exists()]
        (skipped if miss else runs).append(r)
    print(f"NEUT pass: {len(runs)} runs (skipped for missing files: {skipped}) ...", flush=True)
    C = {v: neut_carriers(v, runs, args.stats_dir) for v in VARIANTS}
    print(f"  {time.time() - t0:.0f} s", flush=True)
    same = all(np.array_equal(C["R3"][k], C["R2"][k]) for k in ("run", "carrier", "cls"))
    checks["R3_R2_same_carriers_and_classes"] = bool(same)
    for v in VARIANTS:
        checks[f"{v}_carriers_outside_classes"] = int((C[v]["cls"] < 0).sum())
        checks[f"{v}_carriers_S_like_outside_tank"] = int((C[v]["cls"] == 4).sum())
        checks[f"{v}_selected_draws_in_another_class"] = int(C[v]["nsel_other"].sum())   # includes any edge selection
    # S carriers whose true vertex the analysis truth masks call External (tank water reaching just past the analysis
    # cylinder, found 2026-12-07 at the bottom face): their yields stay GENIE's External. Bound on the neglected shift:
    # all such events of the full sample selected at the 95 % upper limit of the NEUT rate (3 / draws), none in GENIE.
    edge = C["R3"]["cls"] == 4
    n_draw_edge = int(C["R3"]["ndraw"][edge].sum())
    n_full_edge = float(edge.sum() * truth_E["sig"]["w"] / (C["R3"]["cls"] == 0).sum())   # scaled by the FV class
    dm_edge = fE * D["alpha"] * n_full_edge * (3.0 / n_draw_edge if n_draw_edge else 0.0)
    checks["S_carriers_external_by_truth_mask"] = dict(
        carriers=int(edge.sum()), draws_per_variant=n_draw_edge,
        selected_draws={v: int(C[v]["nsel_other"][C[v]["cls"] == 4].sum()) for v in VARIANTS},
        full_sample_estimate=n_full_edge, bound_delta_M_bkg_events=dm_edge,
        bound_delta_sigma_pct=100 * dm_edge / (D["n_obs"] - X3.m_bkg(YE) - D["d_cit"] - D["d_sky"]),
        vertices="all at the bottom face: true y within 3 mm below the analysis cylinder's -1.98 m")
    # coverage: per run with a GENIE file, GENIE truth class counts = NEUT carrier counts
    g_run = {run_of(n): g_per_file[i] for i, n in enumerate(g_names)}
    cover = dict(runs_compared=0, mismatches=[])
    for r in runs:
        if r not in g_run:
            continue
        cover["runs_compared"] += 1
        for k, c in enumerate(CLASSES):
            n_neut = int(((C["R3"]["run"] == r) & (C["R3"]["cls"] == k)).sum())
            if n_neut != int(g_run[r][k, 1]):
                cover["mismatches"].append((r, c, int(g_run[r][k, 1]), n_neut))
    cover["runs_without_genie_file"] = [r for r in runs if r not in g_run]
    cover["class_counts_genie_vs_neut"] = {c: (int(sum(g_run[r][k, 1] for r in runs if r in g_run)),
                                               int(((C["R3"]["cls"] == k) & np.isin(C["R3"]["run"], list(g_run))).sum()))
                                           for k, c in enumerate(CLASSES)}
    checks["S_covers_classes"] = cover

    # ---- NEUT efficiencies, R3/R2 covariance (paired carriers)
    eps, p = {}, {}
    for v in VARIANTS:
        eps[v], p[v] = eps_from_carriers(C, v)
    eps_cov = {}
    for k, c in enumerate(CLASSES):
        m = C["R3"]["cls"] == k
        eps_cov[c] = (np.cov(np.vstack([p["R3"][m], p["R2"][m]]), ddof=1) / m.sum()) if m.sum() > 1 else np.zeros((2, 2))
    # same final-stage fractions as compare_pooled_v1 (nu classes; same runs, same estimator)
    CMP = json.loads(COMPARE.read_text())
    checks["compare_pooled_v1_runs_equal"] = CMP["runs"] == runs
    checks["eps_equal_compare_pooled_v1"] = {
        v: {c: [eps[v][c]["eps"], CMP["neut"][v][k_]["fraction"][-1], bool(np.isclose(eps[v][c]["eps"], CMP["neut"][v][k_]["fraction"][-1], rtol=1e-12))]
            for c, k_ in (("sig", "sig"), ("OOFV_nu", "oofv"))} for v in VARIANTS}
    # per-carrier selected draws = splice_pooled_v1 (independent splice code path; its 129 runs)
    spl = {}
    for v in VARIANTS:
        z = dict(np.load(SPLICE / f"splice_{v}.npz"))
        src = z["source"] == 1
        cvs = src & z["in_win"] & z["in26"]
        sp_p = collections.Counter()
        for r, g, w in zip(z["run"][cvs], z["carrier"][cvs], z["w"][cvs]):
            sp_p[(int(r), int(g))] += float(w)
        mine = {(int(r), int(g)): float(x) for r, g, x in zip(C[v]["run"], C[v]["carrier"], p[v]) if int(r) in set(z["runs"].tolist())}
        diff = max(abs(sp_p.get(k, 0.0) - x) for k, x in mine.items())
        extra = [k for k in sp_p if k not in mine]
        g_cv = (~src) & z["in_win"] & z["in26"]
        cm = component_masks({k_: z[k_][g_cv] for k_ in ("cat", "oofv_nu", "oofv_nubar")})
        spl[v] = dict(runs=int(len(z["runs"])), max_abs_diff_p=diff, splice_carriers_not_in_mine=len(extra),
                      genie_kept_selected_in_S_classes=int(sum(cm[c].sum() for c in CLASSES)))
    checks["splice_pooled_v1_per_carrier"] = spl

    # ---- extraction and uncertainties
    E = sel_components(zE, fE)
    B = sel_components(zB, fB) + ({"w": float(zB["truth"][0]), "w2": float(zB["truth"][5])},)
    checks["OOFV_split_equals_OOFV_other"] = bool(np.isclose(fE * (E[0]["OOFV_nubar"] + E[0]["OOFV_rest"]), YE["OOFV_other"]))
    M = Model(D, E, B, truth_E, {v: {c: eps[v][c]["eps"] for c in CLASSES} for v in VARIANTS}, eps_cov)
    sig = M.all_sigma(M.theta)
    # closure: R1, R0 vs 08; GENIE's own eps in the R3 slot returns R1
    th = M.theta.copy()
    for c in CLASSES:
        th[M.i_eps[("R3", c)]] = E[0][c] / truth_E[c]["w"]
    checks["R1_sigma_vs_08"] = [float(sig[1]), float(R08["f"] * R08["sigma_genie"])]
    checks["R0_sigma_vs_08"] = [float(sig[0]), float(R08["f_base"] * R08["sigma_genie_base"])]
    checks["identity_GENIE_eps_returns_R1"] = [float(M.sigma(th, "R3")), float(sig[1])]
    J = M.jacobian()
    Jmc = J * M.mc[None, :]
    cov_mc = Jmc @ M.cov @ Jmc.T
    cov_all = J @ M.cov @ J.T                            # MC + data (N_obs) statistics, correlated across rungs
    is_eps = np.array([n.startswith("eps_") for n in M.names])
    Jn = J * is_eps[None, :]
    cov_neut = Jn @ M.cov @ Jn.T
    rung = {}
    for k, r in enumerate(RUNGS):
        Y, T = M.yields(M.theta, r)
        sg = X3.sigma_genie(T, D["pot"])
        rung[r] = dict(sigma=float(sig[k]), f=float(sig[k] / sg), sigma_model=float(sg),
                       stat_data=float(X3.stat_f(Y, D["n_obs"]) * sg), stat_mc=float(np.sqrt(cov_mc[k, k])),
                       stat_mc_neut_part=float(np.sqrt(cov_neut[k, k])),
                       yields={c: float(x) for c, x in Y.items()}, M_sig_plus_OOFVnu=float(Y["sig"] + Y["OOFV_nu"]),
                       M_bkg=float(X3.m_bkg(Y)), eff_sig=float(Y["sig"] / T))
        rung[r]["stat_mc_pct"] = 100 * rung[r]["stat_mc"] / rung[r]["sigma"]
        rung[r]["stat_data_pct"] = 100 * rung[r]["stat_data"] / rung[r]["sigma"]
    # comparisons between rungs (MC statistics; and MC + data statistics, correlated)
    comp = {}
    for a, b in (("R0", "R1"), ("R2", "R1"), ("R3", "R1"), ("R3", "R2")):
        i, j = RUNGS.index(a), RUNGS.index(b)
        g = np.zeros(len(RUNGS)); g[i], g[j] = 1 / sig[j], -sig[i] / sig[j] ** 2     # gradient of the ratio
        d = np.zeros(len(RUNGS)); d[i], d[j] = 1, -1
        comp[f"{a}/{b}"] = dict(ratio=float(sig[i] / sig[j]), se_mc=float(np.sqrt(g @ cov_mc @ g)),
                                se_mc_and_data=float(np.sqrt(g @ cov_all @ g)))
        comp[f"{a}-{b}"] = dict(diff=float(sig[i] - sig[j]), se_mc=float(np.sqrt(d @ cov_mc @ d)),
                                se_mc_and_data=float(np.sqrt(d @ cov_all @ d)))
    # NEUT-part cross-check: carrier bootstrap (paired R3/R2, within class)
    rng = np.random.default_rng(SEED)
    boot = np.zeros((args.n_boot, 2))
    idx_cls = [np.flatnonzero(C["R3"]["cls"] == k) for k in range(len(CLASSES))]
    for b in range(args.n_boot):
        thb = M.theta.copy()
        for k, c in enumerate(CLASSES):
            pick = rng.choice(idx_cls[k], size=len(idx_cls[k]), replace=True)
            for v in VARIANTS:
                thb[M.i_eps[(v, c)]] = p[v][pick].mean()
        boot[b] = [M.sigma(thb, "R2"), M.sigma(thb, "R3")]
    checks["bootstrap_neut_part"] = dict(R2=[float(boot[:, 0].std()), rung["R2"]["stat_mc_neut_part"]],
                                         R3=[float(boot[:, 1].std()), rung["R3"]["stat_mc_neut_part"]],
                                         R3_minus_R2=[float((boot[:, 1] - boot[:, 0]).std()), comp["R3-R2"]["se_mc"]],
                                         n_boot=args.n_boot, seed=SEED)
    # MC statistics of R1 by 08's delta method (reference value 5.18 %)
    checks["R1_stat_mc_pct_vs_08_delta"] = [rung["R1"]["stat_mc_pct"], 5.176988218668895]

    exact = [checks["yields_R1_equal_08"], checks["yields_R0_equal_08"], checks["N_sig_equals_cache"],
             checks["N_OOFV_nu_equals_cache"], checks["truth_weights_not_1_in_S_classes"] == 0,
             all(checks["base_cutflow"][k] for k in ("N_true_FV_equals_cache", "N_true_OOFV_equals_cache",
                                                     "M_sig_final_equals_cache", "M_OOFVnu_final_equals_cache")),
             checks["base_cutflow"]["files_mismatching_v3_cache"] == 0, same,
             all(checks[f"{v}_carriers_outside_classes"] == 0
                 and checks[f"{v}_selected_draws_in_another_class"] == 0 for v in VARIANTS),
             not cover["mismatches"], checks["compare_pooled_v1_runs_equal"],
             all(x[2] for v in VARIANTS for x in checks["eps_equal_compare_pooled_v1"][v].values()),
             all(s["max_abs_diff_p"] < 1e-9 and s["splice_carriers_not_in_mine"] == 0
                 and s["genie_kept_selected_in_S_classes"] == 0 for s in spl.values()),
             checks["OOFV_split_equals_OOFV_other"],
             np.isclose(*checks["R1_sigma_vs_08"], rtol=1e-10), np.isclose(*checks["R0_sigma_vs_08"], rtol=1e-10),
             np.isclose(*checks["identity_GENIE_eps_returns_R1"], rtol=1e-10),
             np.isclose(*checks["R1_stat_mc_pct_vs_08_delta"], rtol=1e-6)]
    checks["all_exact_checks_pass"] = bool(all(exact))
    checks["exact_check_list"] = [bool(x) for x in exact]

    # ---- write (new directory only)
    out.mkdir(parents=True)
    np.savez(out / "neut_carriers.npz", **{f"{v}_{k}": x for v in VARIANTS for k, x in C[v].items()}, classes=np.array(CLASSES))
    np.savez(out / "genie_truth_per_file.npz", files=np.array(g_names), per_file=g_per_file,
             columns=np.array(["sum_w", "count", "sum_w2", "count_w_not_1"]), classes=np.array(CLASSES + ("ext",)))
    (out / "base_cutflow.json").write_text(json.dumps(base_cf, indent=1) + "\n")
    res = dict(rungs=rung, comparisons=comp, eps=eps, eps_cov_R3_R2={c: eps_cov[c].tolist() for c in CLASSES},
               N_c_genie_empirical=truth_E, data_inputs=D, f_pot=dict(Empirical=fE, Base=fB), runs=runs,
               runs_skipped_missing_files=skipped, runs_excluded=excluded, checks=checks,
               mc_inputs=dict(names=M.names, values=M.theta.tolist(), variances=np.diag(M.cov).tolist()),
               cov_mc=cov_mc.tolist(), cov_mc_and_data=cov_all.tolist(),
               labels=dict(R0="GENIE, base deexcitation", R1="GENIE, empirical deexcitation (CV)",
                           R2="NEUT 6.1.4 NC elastic, built-in 16O deexcitation (o16_deexcitation)",
                           R3="NEUT 6.1.4 NC elastic, NucDeEx v2.2.3"),
               notes=["sigma in 1e-38 cm^2 per oxygen; rung B keeps GENIE's rate, so <sigma_model> is GENIE's for R1-R3",
                      "D_sky and alpha_dirt are R1's (08) for every rung, as 08 does for R0",
                      "stat_data: paper convention sqrt(N_obs)/(M_sig+M_OOFVnu) x <sigma>; stat_mc: linear propagation"])
    (out / "ladder.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    inputs = [CACHE_E, CACHE_B, RES08, COMPARE, SPLICE, SP.GENIE_DIR, BASE_DIR, SP.NTUPLES, SP.GHEP, args.stats_dir]
    params = dict(tag=args.tag, runs=CP.run_label(runs), exclude=args.exclude, n_boot=args.n_boot, seed=SEED,
                  v3_selection="lib.selection.mc_select_file", v3_extraction="lib.extraction.extract_f / sigma_genie")
    for f_ in ("ladder.json", "neut_carriers.npz", "genie_truth_per_file.npz", "base_cutflow.json"):
        write_sidecar(out / f_, inputs=inputs, params=params)

    # ---- report
    print(f"\nchecks: all exact checks pass: {checks['all_exact_checks_pass']} {checks['exact_check_list']}")
    print(f"  S coverage: {cover['runs_compared']} runs compared, mismatches {cover['mismatches']}; "
          f"class counts GENIE/NEUT {cover['class_counts_genie_vs_neut']}")
    print(f"  splice per carrier: {spl}")
    print(f"  S carriers External by truth mask: {checks['S_carriers_external_by_truth_mask']}")
    print(f"  R1 {checks['R1_sigma_vs_08']}, R0 {checks['R0_sigma_vs_08']}, identity {checks['identity_GENIE_eps_returns_R1']}")
    print(f"  R1 MC stat % (mine, 08): {checks['R1_stat_mc_pct_vs_08_delta']}; bootstrap NEUT part {checks['bootstrap_neut_part']}")
    for v in VARIANTS:
        print(f"  eps {v}: " + "; ".join(f"{c} {e['eps']:.5f} ± {e['se']:.5f} ({e['carriers']} carriers, "
                                         f"{e['carriers_with_selected_draw']} with a selected draw)" for c, e in eps[v].items()))
    print("\nrung  sigma [1e-38 cm2/O]  ± data stat  ± MC stat     f      M_sig+M_OOFVnu  M_bkg   eff_sig")
    for r in RUNGS:
        x = rung[r]
        print(f"{r}    {x['sigma']:.4f}            ± {x['stat_data']:.4f}     ± {x['stat_mc']:.4f} ({x['stat_mc_pct']:.2f} %)"
              f"  {x['f']:.4f}  {x['M_sig_plus_OOFVnu']:.2f}        {x['M_bkg']:.2f}  {x['eff_sig']:.5f}")
    for k, x in comp.items():
        key = "ratio" if "/" in k else "diff"
        print(f"  {k}: {x[key]:+.4f} ± {x['se_mc']:.4f} (MC) ± {x['se_mc_and_data']:.4f} (MC + data)")
    print(f"wrote {out} in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()

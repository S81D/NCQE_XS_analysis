#!/usr/bin/env python3
"""si_parity.py: the SI chain-parity control (../PLAN.md "SI×40 chain-parity control"). SI = GENIE's own records of
the S events (16O NC QE in tank water), written ndraw times and run through the same chain as R3/R2 (anniedirt, WCSim,
toolchain); sources in si_sources.py (runs 0-9: Stage 4 SI x1; runs 10-139: SI x40).

SI enters the ladder extraction (ladder_xs.py, imported; its Model, neut_carriers and eps_from_carriers are used
unchanged) exactly as R3 and R2 do: per S class c the GENIE CV yield is replaced by N_c x eps_c,SI. Results:
  1. parity     sigma_SI / sigma_R1. The SI events are the production events, so this is 1 if the NEUT chain selects
                them as production does. MC statistics of both (linear propagation; SI's carriers are about 3 % of
                the production events, whose correlation with the full-sample yields is neglected).
  2. in-chain   sigma_R3 / sigma_SI and sigma_R2 / sigma_SI: NEUT vs GENIE final states through one chain, paired by
                carrier (eps covariance of R3, R2, SI from the per-carrier fractions).
  3. diagnostic surviving fraction per cut stage, SI / GENIE full sample (compare_cutflow_pooled's estimator and
                genie_full_v1), next to R3 / GENIE from compare_pooled_v1, to locate an offset.
Decision rule, fixed before the SI ntuples exist (2026-12-08): parity holds if |sigma_SI/sigma_R1 - 1| < 2 SE (MC
stat). If it fails, the chain-corrected values sigma_R1 x sigma_V/sigma_SI (also written) are candidates for the
NEUT results; nothing is replaced automatically (the paper numbers are the user's decision).

R3 and R2 carriers are read from <ladder-dir>/neut_carriers.npz (ladder_v1, independently reviewed), restricted to
the runs used here: runs with SI files and in ladder_v1's run list. Default runs 10-139 (SI x40 only): the estimator
weights carriers equally, so the 459 Stage 4 SI x1 carriers of runs 0-9 (one draw each, 40 times the variance) would
double SI's MC statistics (mock test 2026-12-08: sigma_SI MC stat 0.24 with runs 0-9, 0.12 without). R3 and R2 are
then compared on the same runs, so their values differ from ladder_v1's 135-run values. Checks (the script stops on a failed exact one):
the model rebuilt from ladder_v1's inputs reproduces ladder_v1's sigma and MC statistics for R0-R3; GENIE's own eps in
the SI slot returns R1; SI has the same carriers and classes as R3 run by run; no SI carrier outside the classes; no
SI draw selected in another class. A carrier bootstrap cross-checks the NEUT part of the linear propagation.

Writes only results/stage6_ladder/<tag>/ (refuses an existing directory): si_parity.json, si_carriers.npz,
si_cutflow.{png,pdf}, with provenance sidecars.

Usage: si_parity.py --tag si_parity_v1 [--runs 10-139] [--exclude 28] [--stats-dir gpvm_outputs/stage6_stats]
           [--ladder-dir results/stage6_ladder/ladder_v1]
"""
import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ladder_xs as LX  # noqa: E402
import compare_cutflow_pooled as CP  # noqa: E402
import compare_cutflow as CC  # noqa: E402
import splice_proto as SP  # noqa: E402
import si_sources  # noqa: E402
from splice_proto import X3, write_sidecar  # noqa: E402
from lib.constants import MC_POT_Empirical, MC_POT_Base, ALPHA_SCALING  # noqa: E402

PROJECT = Path(__file__).resolve().parents[1]
CLASSES = LX.CLASSES
NEUT = ("R3", "R2", "SI")
SEED = 20261208
GENIE_CF = PROJECT / "results/stage6_proto/genie_full_v1/genie_cutflow.json"

# SI is a third "variant" of the ladder model. Model.__init__, all_sigma and jacobian read these module globals of
# ladder_xs at call time, so they are extended here (this process only); ladder_xs.py itself is unchanged.
si_sources.install()
LX.VARIANTS = NEUT
LX.RUNGS = ("R0", "R1", "R2", "R3", "SI")
RUNGS = LX.RUNGS


class ModelSI(LX.Model):
    """ladder_xs.Model with the extraction for SI: R3's formula with SI's eps; eps covariance of R3, R2, SI."""

    def __init__(self, D, E, B, truth_E, eps, eps_cov3):
        super().__init__(D, E, B, truth_E, eps, {c: np.asarray(eps_cov3[c])[:2, :2] for c in CLASSES})
        for c in CLASSES:
            idx = [self.i_eps[(v, c)] for v in NEUT]
            self.cov[np.ix_(idx, idx)] = eps_cov3[c]

    def yields(self, th, rung):
        if rung == "SI":
            th = th.copy()
            for c in CLASSES:
                th[self.i_eps[("R3", c)]] = th[self.i_eps[("SI", c)]]
            rung = "R3"
        return super().yields(th, rung)


def ratio_se(cov, sig, i, j):
    """sigma_i / sigma_j and its SE from a covariance of the sigma vector."""
    g = np.zeros(len(sig)); g[i], g[j] = 1 / sig[j], -sig[i] / sig[j] ** 2
    return float(sig[i] / sig[j]), float(np.sqrt(g @ cov @ g))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--runs", default="10-139", help="default SI x40 runs only (see the docstring)")
    ap.add_argument("--exclude", default="28")
    ap.add_argument("--stats-dir", type=Path, default=PROJECT / "gpvm_outputs/stage6_stats")
    ap.add_argument("--ladder-dir", type=Path, default=PROJECT / "results/stage6_ladder/ladder_v1")
    ap.add_argument("--out-root", type=Path, default=PROJECT / "results/stage6_ladder")
    ap.add_argument("--n-boot", type=int, default=4000)
    args = ap.parse_args()
    out = args.out_root / args.tag
    if out.exists():
        raise SystemExit(f"{out} exists: choose another --tag (outputs are never overwritten)")
    t0 = time.time()
    checks = {}
    L = json.loads((args.ladder_dir / "ladder.json").read_text())
    Z = dict(np.load(args.ladder_dir / "neut_carriers.npz"))

    # ---- runs: SI files present and R3/R2 carriers in ladder_v1
    excluded = CP.parse_runs(args.exclude) if args.exclude.strip() else []
    runs, no_si, not_in_ladder = [], [], []
    for r in (r for r in CP.parse_runs(args.runs) if r not in excluded):
        s = CP.source("SI", r, args.stats_dir)
        if not s["ntuple"].exists() or not s["keys_path"].exists():
            no_si.append(r)
        elif r not in L["runs"]:
            not_in_ladder.append(r)
        else:
            runs.append(r)
    if not runs:
        raise SystemExit("no run has SI files and ladder_v1 carriers")
    print(f"runs: {len(runs)} ({CP.run_label(runs)}); no SI files: {no_si}; SI but not in ladder_v1: {not_in_ladder}",
          flush=True)

    # ---- carriers: SI from its ntuples (ladder_xs.neut_carriers, with its per-file checks), R3/R2 from ladder_v1
    C = {"SI": LX.neut_carriers("SI", runs, args.stats_dir)}
    for v in ("R3", "R2"):
        m = np.isin(Z[f"{v}_run"], runs)
        C[v] = {k: Z[f"{v}_{k}"][m] for k in ("run", "carrier", "cls", "ndraw", "nsel", "nsel_other")}
    print(f"  SI carriers: {len(C['SI']['run'])} in {time.time() - t0:.0f} s", flush=True)
    same = {v: all(np.array_equal(C["SI"][k], C[v][k]) for k in ("run", "carrier", "cls")) for v in ("R3", "R2")}
    checks["SI_same_carriers_and_classes_as"] = same
    checks["SI_carriers_outside_classes"] = int((C["SI"]["cls"] < 0).sum())
    checks["SI_carriers_S_like_outside_tank"] = int((C["SI"]["cls"] == 4).sum())
    checks["SI_selected_draws_in_another_class"] = int(C["SI"]["nsel_other"].sum())
    checks["SI_draws"] = {str(n): int((C["SI"]["ndraw"] == n).sum()) for n in np.unique(C["SI"]["ndraw"])}
    if not all(same.values()):
        raise SystemExit(f"SI carriers differ from R3/R2 on the same runs: {same}")

    # ---- efficiencies (ladder estimator) and their covariance, paired by carrier
    eps, p = {}, {}
    for v in NEUT:
        eps[v], p[v] = LX.eps_from_carriers(C, v)
    eps_cov3 = {}
    for k, c in enumerate(CLASSES):
        m = C["SI"]["cls"] == k
        eps_cov3[c] = np.cov(np.vstack([p[v][m] for v in NEUT]), ddof=1) / m.sum() if m.sum() > 1 else np.zeros((3, 3))

    # ---- the ladder's inputs (as ladder_xs.main; v3 caches and 08 read-only), truth totals from ladder_v1
    R08 = json.loads(LX.RES08.read_text())["inputs"]
    D = dict(n_obs=R08["N_obs"], d_cit=R08["D_CIT"], d_sky=R08["D_sky"], pot=R08["POT_1e20"], alpha=R08["alpha_dirt"])
    if D != L["data_inputs"] or D["alpha"] != ALPHA_SCALING:
        raise SystemExit("data inputs differ from ladder_v1's")
    zE = dict(np.load(LX.CACHE_E, allow_pickle=False))
    zB = dict(np.load(LX.CACHE_B, allow_pickle=False))
    fE, fB = D["pot"] / (MC_POT_Empirical / 1e20), D["pot"] / (MC_POT_Base / 1e20)
    E = LX.sel_components(zE, fE)
    B = LX.sel_components(zB, fB) + ({"w": float(zB["truth"][0]), "w2": float(zB["truth"][5])},)
    truth_E = L["N_c_genie_empirical"]

    # closure: ladder_v1's own eps rebuild ladder_v1 (sigma and MC stat of R0-R3); GENIE eps in the SI slot gives R1
    eps_l = {v: {c: L["eps"][v][c]["eps"] for c in CLASSES} for v in ("R3", "R2")}
    eps_l["SI"] = {c: E[0][c] / truth_E[c]["w"] for c in CLASSES}
    cov_l = {c: np.pad(np.asarray(L["eps_cov_R3_R2"][c]), ((0, 1), (0, 1))) for c in CLASSES}
    M0 = ModelSI(D, E, B, truth_E, eps_l, cov_l)
    s0 = M0.all_sigma(M0.theta)
    J0 = M0.jacobian() * M0.mc[None, :]
    mc0 = np.sqrt(np.diag(J0 @ M0.cov @ J0.T))
    checks["rebuild_ladder_v1"] = {r: [float(s0[k]), L["rungs"][r]["sigma"], float(mc0[k]), L["rungs"][r]["stat_mc"]]
                                   for k, r in enumerate(RUNGS[:4])}
    checks["identity_GENIE_eps_in_SI_slot_returns_R1"] = [float(s0[4]), float(s0[1])]

    # ---- the extraction with this run set's eps
    M = ModelSI(D, E, B, truth_E, {v: {c: eps[v][c]["eps"] for c in CLASSES} for v in NEUT}, eps_cov3)
    sig = M.all_sigma(M.theta)
    J = M.jacobian()
    Jmc = J * M.mc[None, :]
    cov_mc = Jmc @ M.cov @ Jmc.T
    is_eps = np.array([n.startswith("eps_") for n in M.names])
    Jn = J * is_eps[None, :]
    cov_neut = Jn @ M.cov @ Jn.T
    ix = {r: k for k, r in enumerate(RUNGS)}
    rung = {r: dict(sigma=float(sig[k]), stat_mc=float(np.sqrt(cov_mc[k, k])),
                    stat_mc_neut_part=float(np.sqrt(cov_neut[k, k]))) for k, r in enumerate(RUNGS)}
    comp = {}
    for a, b in (("SI", "R1"), ("R3", "SI"), ("R2", "SI"), ("R3", "R1"), ("R2", "R1"), ("R3", "R2")):
        ratio, se = ratio_se(cov_mc, sig, ix[a], ix[b])
        _, se_n = ratio_se(cov_neut, sig, ix[a], ix[b])
        comp[f"{a}/{b}"] = dict(ratio=ratio, se_mc=se, se_mc_neut_part=se_n)
    par = comp["SI/R1"]
    parity = dict(ratio=par["ratio"], se_mc=par["se_mc"], pull=(par["ratio"] - 1) / par["se_mc"],
                  passes=bool(abs(par["ratio"] - 1) < 2 * par["se_mc"]),
                  rule="|sigma_SI/sigma_R1 - 1| < 2 SE (MC stat), fixed 2026-12-08 before the SI ntuples existed")
    # chain-corrected candidates sigma_R1 x sigma_V / sigma_SI (MC stat, linear)
    corrected = {}
    for v in ("R3", "R2"):
        i, j, k = ix["R1"], ix[v], ix["SI"]
        val = sig[i] * sig[j] / sig[k]
        g = np.zeros(len(sig)); g[i], g[j], g[k] = sig[j] / sig[k], sig[i] / sig[k], -sig[i] * sig[j] / sig[k] ** 2
        corrected[v] = dict(sigma=float(val), stat_mc=float(np.sqrt(g @ cov_mc @ g)), sigma_uncorrected=float(sig[j]))
    # per-class eps vs the production GENIE eps (y_c / N_c; y and the unselected remainder independent)
    eps_genie = {}
    for c in CLASSES:
        y, vy = E[0][c], E[1][c]
        u, vu = truth_E[c]["w"] - y, truth_E[c]["w2"] - vy
        e = y / (y + u)
        se_g = np.sqrt(u ** 2 * vy + y ** 2 * vu) / (y + u) ** 2
        eps_genie[c] = dict(eps=float(e), se=float(se_g),
                            SI_over_GENIE=float(eps["SI"][c]["eps"] / e) if e > 0 else None,
                            SI_over_GENIE_se=float(np.hypot(eps["SI"][c]["se"] / e, eps["SI"][c]["eps"] * se_g / e ** 2))
                            if e > 0 else None)

    # ---- carrier bootstrap of the NEUT part (paired R3, R2, SI; within class)
    rng = np.random.default_rng(SEED)
    boot = np.zeros((args.n_boot, len(RUNGS)))
    idx_cls = [np.flatnonzero(C["SI"]["cls"] == k) for k in range(len(CLASSES))]
    for b in range(args.n_boot):
        thb = M.theta.copy()
        for k, c in enumerate(CLASSES):
            if len(idx_cls[k]) == 0:
                continue
            pick = rng.choice(idx_cls[k], size=len(idx_cls[k]), replace=True)
            for v in NEUT:
                thb[M.i_eps[(v, c)]] = p[v][pick].mean()
        boot[b] = M.all_sigma(thb)
    checks["bootstrap_neut_part"] = dict(
        n_boot=args.n_boot, seed=SEED,
        SI=[float(boot[:, ix["SI"]].std()), rung["SI"]["stat_mc_neut_part"]],
        **{f"{a}/{b}": [float((boot[:, ix[a]] / boot[:, ix[b]]).std()), comp[f"{a}/{b}"]["se_mc_neut_part"]]
           for a, b in (("SI", "R1"), ("R3", "SI"), ("R2", "SI"))})

    # ---- stage-by-stage diagnostic: SI / GENIE full sample (and R3 / GENIE from compare_pooled_v1)
    G = json.loads(GENIE_CF.read_text())
    flow_checks = []
    flow = CP.neut_flow("SI", runs, args.stats_dir, flow_checks)
    n_st = len(SP.STAGES)
    stages = {}
    for c in CP.CLASSES:
        f, se, n = CC.clustered(flow[c], n_st)
        g, gse = np.array(G[c]["fraction"]), np.array(G[c]["se"])
        ratio = f / g
        stages[c] = dict(carriers=n, fraction=f.tolist(), se=se.tolist(), ratio_to_genie=ratio.tolist(),
                         ratio_se=(ratio * np.sqrt((se / np.where(f > 0, f, np.nan)) ** 2 + (gse / g) ** 2)).tolist())
    checks["stage_final_equals_eps"] = {c: [stages[c2]["fraction"][-1], eps["SI"][c]["eps"]]
                                        for c, c2 in (("sig", "sig"), ("OOFV_nu", "oofv"))}
    CMP = json.loads(LX.COMPARE.read_text())

    exact = [all(np.isclose(x[0], x[1], rtol=1e-10) and np.isclose(x[2], x[3], rtol=1e-6)
                 for x in checks["rebuild_ladder_v1"].values()),
             bool(np.isclose(*checks["identity_GENIE_eps_in_SI_slot_returns_R1"], rtol=1e-10)),
             all(same.values()), checks["SI_carriers_outside_classes"] == 0,
             checks["SI_selected_draws_in_another_class"] == 0,
             all(np.isclose(a, b, rtol=1e-12) for a, b in checks["stage_final_equals_eps"].values())]
    checks["all_exact_checks_pass"] = bool(all(exact))
    checks["exact_check_list"] = [bool(x) for x in exact]
    if not checks["all_exact_checks_pass"]:
        print(json.dumps(checks, indent=1, default=float))
        raise SystemExit(f"exact checks failed: {checks['exact_check_list']}")

    # ---- write (new directory only)
    out.mkdir(parents=True)
    np.savez(out / "si_carriers.npz", **{f"SI_{k}": x for k, x in C["SI"].items()}, classes=np.array(CLASSES))
    res = dict(parity=parity, rungs=rung, comparisons=comp, chain_corrected=corrected, eps=eps, eps_genie=eps_genie,
               eps_cov_R3_R2_SI={c: eps_cov3[c].tolist() for c in CLASSES}, stages=stages, stage_names=SP.STAGES,
               runs=runs, runs_without_si_files=no_si, runs_with_si_not_in_ladder=not_in_ladder,
               runs_excluded=excluded, ladder_runs_not_used=[r for r in L["runs"] if r not in runs],
               ladder_v1=dict(sigma={r: L["rungs"][r]["sigma"] for r in RUNGS[:4]},
                              comparisons={k: L["comparisons"][k] for k in ("R3/R1", "R2/R1", "R3/R2")}),
               flow_file_checks=flow_checks, checks=checks,
               notes=["sigma in 1e-38 cm^2 per oxygen; SI = GENIE's own S records through the NEUT chain",
                      "R3/R2 eps here use only the runs listed (ladder_v1 used 135 runs); compare like with like",
                      "stat_mc: linear propagation of MC statistics; SI/R1 neglects the overlap of SI's carriers with "
                      "the production sample (about 3 %)"])
    (out / "si_parity.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    inputs = [args.ladder_dir / "ladder.json", args.ladder_dir / "neut_carriers.npz", LX.CACHE_E, LX.CACHE_B, LX.RES08,
              GENIE_CF, LX.COMPARE, SP.NTUPLES, SP.GHEP, args.stats_dir]
    params = dict(tag=args.tag, runs=CP.run_label(runs), exclude=args.exclude, n_boot=args.n_boot, seed=SEED,
                  parity_rule=parity["rule"])
    for f_ in ("si_parity.json", "si_carriers.npz"):
        write_sidecar(out / f_, inputs=inputs, params=params)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    xs = np.arange(n_st)
    titles = ("true FV νNCQE (M_sig class)", "true νNCQE in tank, outside FV (M_OOFVν class)")
    for ax, c, title in zip(axes, CP.CLASSES, titles):
        d = stages[c]
        ax.errorbar(xs - 0.05, d["ratio_to_genie"], yerr=d["ratio_se"], fmt="o-", ms=4, lw=1.4, capsize=2,
                    color=SP.COLORS["SI"], label=f"SI / GENIE production ({d['carriers']} carriers)")
        r3 = CMP["neut"]["R3"][c]
        ax.errorbar(xs + 0.05, r3["ratio_to_genie"], yerr=r3["ratio_se"], fmt="s--", ms=3.5, lw=1, capsize=2,
                    color=SP.COLORS["R3"], alpha=0.8, label=f"R3 / GENIE production (compare_pooled_v1, {r3['events']})")
        ax.axhline(1, color="#8a8a8a", lw=1)
        ax.set_xticks(xs)
        ax.set_xticklabels(SP.STAGES, rotation=25, ha="right", fontsize=8)
        ax.set_title(title, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("surviving fraction, ratio to GENIE production")
    fig.suptitle(f"Chain parity: GENIE records through the NEUT chain (SI), CV runs {CP.run_label(runs)}; "
                 f"σ_SI/σ_CV = {parity['ratio']:.3f} ± {parity['se_mc']:.3f} (MC stat)", fontsize=10)
    fig.tight_layout()
    outs = [out / "si_cutflow.png", out / "si_cutflow.pdf"]
    fig.savefig(outs[0], dpi=150); fig.savefig(outs[1]); plt.close(fig)
    write_sidecar(outs, inputs=inputs, params=params)

    # ---- report
    print(f"\nchecks: all exact checks pass {checks['exact_check_list']}; draws per carrier {checks['SI_draws']}; "
          f"S-like outside tank {checks['SI_carriers_S_like_outside_tank']}")
    print(f"  rebuild ladder_v1 [sigma, ladder, MC stat, ladder]: {checks['rebuild_ladder_v1']}")
    print(f"  bootstrap NEUT part [boot, linear]: {checks['bootstrap_neut_part']}")
    for v in NEUT:
        print(f"  eps {v}: " + "; ".join(f"{c} {e['eps']:.5f} ± {e['se']:.5f} ({e['carriers']})" for c, e in eps[v].items()))
    print("  eps SI / GENIE production: " + "; ".join(
        f"{c} {x['SI_over_GENIE']:.3f} ± {x['SI_over_GENIE_se']:.3f}" for c, x in eps_genie.items() if x["SI_over_GENIE"]))
    print("\n         sigma   ± MC stat (NEUT part)")
    for r in RUNGS:
        print(f"  {r}  {rung[r]['sigma']:.4f}  ± {rung[r]['stat_mc']:.4f} ({rung[r]['stat_mc_neut_part']:.4f})")
    for k, x in comp.items():
        print(f"  {k}: {x['ratio']:.4f} ± {x['se_mc']:.4f} (MC; NEUT part {x['se_mc_neut_part']:.4f})")
    print(f"\nPARITY {'PASSES' if parity['passes'] else 'FAILS'}: sigma_SI/sigma_R1 = {parity['ratio']:.4f} ± "
          f"{parity['se_mc']:.4f} (pull {parity['pull']:+.2f})")
    for v, x in corrected.items():
        print(f"  chain-corrected {v}: {x['sigma']:.4f} ± {x['stat_mc']:.4f} (uncorrected {x['sigma_uncorrected']:.4f})")
    print(f"wrote {out} in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()

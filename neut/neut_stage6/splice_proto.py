#!/usr/bin/env python3
"""splice_proto.py: Stage 6 prototype (../STAGE4_PLAN.md §6, ../PLAN.md): splice the rung-B NEUT events into the
production GENIE MC for the CV sample's runs 0-9 and run the v3 NCQE selection on the result.

Splice (per run, per variant SI / R3 / R2):
  - GENIE: the production v1.0 ntuple MC_r.root (read-only; local copy NCQE-GENIE-samples/MC_GENIE-O16). Its events
    whose GENIE entry is in the rung-B set S (GENIE NC QE on 16O in tank water; the SI file's `neutinfo`) are removed;
    every other event keeps its selection and TunedCV weight.
  - Replacement: the variant's Stage 4 ntuple; each event carries weight w_carrier / ndraw (SI: ndraw 1), where
    w_carrier is the removed GENIE event's TunedCV weight (checked to be 1 for NC events).
  - Selection: the v3 analysis's own `lib.selection.mc_select_file` (imported, unmodified). Files without
    `weight_TunedCentralValue_UBGenie` (the CV-only NEUT ntuples) get weight 1 from it via a wrapper.
Cut flow: the same cuts, in the same order, counted per event for the true FV nuNCQE events of S; checked to end in
exactly the events `mc_select_file` selects, file by file (a reimplementation that drifted would fail here).

Writes only into results/stage6_proto/<tag>/ (refuses an existing directory): splice_<V>.npz (selected clusters with
their source and weight, and the truth denominators), cutflow.json, summary.json, cutflow.{png,pdf}, sidecars.
No input file and nothing in the v3 analysis directory (including its cache/) is written.

Usage: splice_proto.py --tag runs0-9_v1 [--runs 0-9]
"""
import argparse
import collections
import json
import sys
from pathlib import Path

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

PROJECT = Path(__file__).resolve().parents[1]
V3 = Path("/workspace/hep/ANNIE/NCQE_XS_analysis_v3")
sys.path.insert(0, str(V3))
sys.path.insert(0, "/workspace/hep/common")
from hep_provenance import write_sidecar  # noqa: E402
from lib import selection as S3, extraction as X3  # noqa: E402
from lib.constants import time_to_prompt_end, bunch_time_end, bunch_time_start, centers, MC_third_spill_cut  # noqa: E402

GENIE_DIR = Path("/workspace/hep/ANNIE/NCQE-GENIE-samples/MC_GENIE-O16")
NTUPLES = PROJECT / "gpvm_outputs/stage4"
GHEP = PROJECT / "gpvm_outputs/stage3a/out3a"
FLAT = PROJECT / "gpvm_outputs/stage3b_flat/out3b"
VARIANTS = {"SI": 1, "R3": 10, "R2": 10}   # ndraw
STAGES = ["prompt cluster (>= 10 hits)", "no MRD/FMV/veto", "in spill", "single prompt cluster", "q_b, vertex, FV, E_reco",
          "C_V (direction)", "bunch window + first 26 bunches (CV)"]
COLORS = {"GENIE": "#8a8a8a", "SI": "#00b894", "R3": "#257de0", "R2": "#f47230"}

_cv_weight = S3.cv_weight


def cv_weight_or_one(S):
    """v3's cv_weight; weight 1 (raw NaN) for files without the TunedCV branch (CV-only NEUT ntuples)."""
    if "weight_TunedCentralValue_UBGenie" in S.keys():
        return _cv_weight(S)
    n = S.num_entries
    return np.ones(n), np.full(n, np.nan)


S3.cv_weight = cv_weight_or_one   # mc_select_file looks the name up in its module at call time


def cutflow_file(path):
    """Per trigger: the last stage (index into STAGES, -1 = none) that any of its clusters reaches, applying the
    cuts of lib.selection.mc_select_file in its order. Returns (last_stage per event, set of finally selected events)."""
    with uproot.open(path) as root:
        T, S = root["phaseIITankClusterTree"], root["phaseIITriggerTree"]
        n_ev = S.num_entries
        last = np.full(n_ev, -1, dtype=int)
        if T.num_entries == 0:
            return last, set()
        a = T.arrays(["eventNumber", "clusterNumber", "clusterPE", "clusterChargeBalance", "clusterHits", "bunchTimes",
                      "TankMRDCoinc", "NoVeto", "recoLeastSqVtxX", "recoLeastSqVtxY", "recoLeastSqVtxZ"], library="np")
        CEN, cn, bt = a["eventNumber"], a["clusterNumber"], a["bunchTimes"]
        mrd, fmv = S["MRDhitT"].array(), S["FMVhitT"].array()
        mrd_any = ak.to_numpy(ak.any((mrd >= 0) & (mrd <= 300), axis=1))
        fmv_any = ak.to_numpy(ak.any((fmv >= 0) & (fmv <= 300), axis=1))
        steps = []
        m = (cn == 0) & ~(bt > time_to_prompt_end) & ~(a["clusterHits"] < 10)
        steps.append(m.copy())
        m &= ~((a["TankMRDCoinc"] == 1) | (a["NoVeto"] == 0) | mrd_any[CEN] | fmv_any[CEN])
        steps.append(m.copy())
        m &= ~(bt > bunch_time_end) & ~(bt < bunch_time_start)
        steps.append(m.copy())
        seg = np.cumsum(cn == 0)
        other = (cn != 0) & (bt < time_to_prompt_end)
        m &= ~(np.bincount(seg, weights=other.astype(float), minlength=seg.max() + 1) > 0)[seg]
        steps.append(m.copy())
        m &= S3.core_cuts(a["clusterChargeBalance"], a["recoLeastSqVtxX"], a["recoLeastSqVtxY"], a["recoLeastSqVtxZ"],
                          a["clusterPE"])
        steps.append(m.copy())
        idx = np.where(m)[0]
        if len(idx):
            hx, hy, hz, hp, ht = (ak.to_list(T[b].array()[idx]) for b in ("hitX", "hitY", "hitZ", "hitPE", "hitT"))
            idx = idx[np.array([S3.direction_ok(*h) for h in zip(hx, hy, hz, hp, ht)], dtype=bool)]
        mc = np.zeros_like(m)
        mc[idx] = True
        steps.append(mc.copy())
        t = bt.astype(np.float64)
        win = np.zeros_like(m)
        if len(idx):
            win[idx] = S3.in_bunch_window(t[idx], centers) & ~(t[idx] > MC_third_spill_cut)
        steps.append(win)
        for s_i, sm in enumerate(steps):
            last[np.unique(CEN[sm]).astype(int)] = s_i
        return last, set(CEN[idx].astype(int).tolist())


def genie_entries_of_wcsim(run):
    return uproot.open(FLAT / f"wcflat_cv_{run}.root")["wcflat"].arrays(["genie_entry"], library="np")["genie_entry"]


def carrier_of_subset(variant, run):
    info = uproot.open(GHEP / variant / f"gntp.{run}.ghep.root")["neutinfo"].arrays(["subset_entry", "genie_entry"],
                                                                                    library="np")
    w = info["subset_entry"] >= 0
    return dict(zip(info["subset_entry"][w].tolist(), info["genie_entry"][w].tolist()))


def truth_per_event(path):
    with uproot.open(path) as root:
        S = root["phaseIITriggerTree"]
        tm = S3.truth_masks(S)
        w, _ = S3.cv_weight(S)
    return tm, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--runs", default="0-9")
    args = ap.parse_args()
    lo, hi = (int(x) for x in args.runs.split("-"))
    runs = list(range(lo, hi + 1))
    out = PROJECT / "results/stage6_proto" / args.tag
    if out.exists():
        raise SystemExit(f"{out} exists: choose another --tag (outputs are never overwritten)")
    out.mkdir(parents=True)
    inputs, checks = [], dict(cutflow_equals_selection=[], carrier_cv_weights=collections.Counter())
    spliced = {v: collections.defaultdict(list) for v in ("GENIE",) + tuple(VARIANTS)}
    denom = {v: collections.Counter() for v in spliced}     # weighted true FV nu / OOFV-in-tank nu NCQE
    flow = {v: collections.defaultdict(list) for v in spliced}   # per carrier event: stage reached (FV nuNCQE of S)
    for r in runs:
        gpath = GENIE_DIR / f"MC_{r}.root"
        inputs += [gpath, FLAT / f"wcflat_cv_{r}.root"]
        g_sel, _ = S3.mc_select_file(str(gpath))
        g_tm, g_w = truth_per_event(gpath)
        g_last, g_final = cutflow_file(gpath)
        g_selected = set(g_sel["ce"].tolist()) if g_sel is not None else set()
        checks["cutflow_equals_selection"].append(("GENIE", r, g_final == g_selected))
        genie_entry = genie_entries_of_wcsim(r)
        s_set = set(carrier_of_subset("SI", r).values())             # the rung-B set S (GENIE entries)
        in_s = np.array([int(e) in s_set for e in genie_entry])
        for j in np.flatnonzero(in_s):
            checks["carrier_cv_weights"][round(float(g_w[j]), 6)] += 1
        carrier_w = {int(genie_entry[j]): float(g_w[j]) for j in np.flatnonzero(in_s)}
        sig_t = g_tm["fv"] & g_tm["nu"]
        oofv_t = ~g_tm["ext"] & ~g_tm["fv"] & g_tm["nu"]
        # the unchanged GENIE sample (reference) and the GENIE part kept in every splice
        for v in spliced:
            keep_ev = np.ones(len(in_s), bool) if v == "GENIE" else ~in_s
            if g_sel is not None:
                km = keep_ev[g_sel["ce"]]
                for k_, val in g_sel.items():
                    spliced[v][k_].append(val[km])
                spliced[v]["source"].append(np.zeros(km.sum(), np.int8))
                spliced[v]["run"].append(np.full(km.sum(), r, np.int16))
                spliced[v]["carrier"].append(genie_entry[g_sel["ce"][km]].astype(np.int64))
            denom[v]["FV_nu"] += float(g_w[sig_t & keep_ev].sum())
            denom[v]["OOFV_tank_nu"] += float(g_w[oofv_t & keep_ev].sum())
        for j in np.flatnonzero(in_s & sig_t):
            flow["GENIE"][(r, int(genie_entry[j]))].append(g_last[j])
        # replacement events
        for v, ndraw in VARIANTS.items():
            vpath = NTUPLES / f"toolchain_{v.lower()}" / "toolchain" / f"MC_{r}.root"
            inputs.append(vpath)
            v_sel, _ = S3.mc_select_file(str(vpath))
            v_tm, _ = truth_per_event(vpath)
            v_last, v_final = cutflow_file(vpath)
            v_selected = set(v_sel["ce"].tolist()) if v_sel is not None else set()
            checks["cutflow_equals_selection"].append((v, r, v_final == v_selected))
            car = carrier_of_subset(v, r)
            ev_carrier = np.array([car[k] for k in range(len(v_last))])
            ev_w = np.array([carrier_w[int(e)] for e in ev_carrier]) / ndraw
            if v_sel is not None:
                ce = v_sel["ce"]
                for k_, val in v_sel.items():
                    spliced[v][k_].append(val if k_ != "w" else ev_w[ce])
                spliced[v]["source"].append(np.ones(len(ce), np.int8))
                spliced[v]["run"].append(np.full(len(ce), r, np.int16))
                spliced[v]["carrier"].append(ev_carrier[ce].astype(np.int64))
            vs = v_tm["fv"] & v_tm["nu"]
            vo = ~v_tm["ext"] & ~v_tm["fv"] & v_tm["nu"]
            denom[v]["FV_nu"] += float(ev_w[vs].sum())
            denom[v]["OOFV_tank_nu"] += float(ev_w[vo].sum())
            for k in np.flatnonzero(vs):
                flow[v][(r, int(ev_carrier[k]))].append(v_last[k])
    # ---- save the spliced samples (new files only)
    for v, d in spliced.items():
        arrays = {k: np.concatenate(x) for k, x in d.items()}
        np.savez(out / f"splice_{v}.npz", **arrays, denom_FV_nu=denom[v]["FV_nu"],
                 denom_OOFV_tank_nu=denom[v]["OOFV_tank_nu"], runs=np.array(runs))
    # ---- yields (unscaled MC, runs given) and efficiencies
    summary = {}
    for v in spliced:
        z = dict(np.load(out / f"splice_{v}.npz"))
        Y = X3.yields(z, 1.0) if len(z["ce"]) else {}
        summary[v] = dict(yields_unscaled={k: float(x) for k, x in Y.items()},
                          N_true_FV_nu=float(z["denom_FV_nu"]), N_true_OOFV_tank_nu=float(z["denom_OOFV_tank_nu"]),
                          eff_sig=float(Y.get("sig", 0) / z["denom_FV_nu"]) if z["denom_FV_nu"] else None)
    # ---- cut flow for the true FV nuNCQE events of S, per carrier event (draws averaged), paired with GENIE
    keys = sorted(flow["GENIE"])
    cut = {}
    for v in flow:
        frac = np.array([[np.mean(np.array(flow[v][k]) >= s) for s in range(len(STAGES))] for k in keys if k in flow[v]])
        cut[v] = dict(events=len(frac), fraction=frac.mean(0).tolist(),
                      se=(frac.std(0, ddof=1) / np.sqrt(len(frac))).tolist(), count_weighted=frac.sum(0).tolist())
    for v in VARIANTS:
        d = np.array([[np.mean(np.array(flow[v][k]) >= s) - float(flow["GENIE"][k][0] >= s) for s in range(len(STAGES))]
                      for k in keys if k in flow[v]])
        cut[v]["minus_GENIE"] = d.mean(0).tolist()
        cut[v]["minus_GENIE_se"] = (d.std(0, ddof=1) / np.sqrt(len(d))).tolist()
    checks["carrier_cv_weights"] = {str(k): c for k, c in checks["carrier_cv_weights"].items()}
    checks["cutflow_equals_selection_all"] = all(x[2] for x in checks["cutflow_equals_selection"])
    report = dict(runs=runs, ndraw=VARIANTS, stages=STAGES, checks=checks, summary=summary, cutflow=cut,
                  note="unscaled MC yields of the runs given; denominators = weighted true nuNCQE (16O, nu) in FV / "
                       "in tank outside FV")
    (out / "summary.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    write_sidecar(out / "summary.json", inputs=inputs, params=dict(runs=args.runs, ndraw=VARIANTS, tag=args.tag,
                                                                  v3_selection="lib.selection.mc_select_file"))
    fig, ax = plt.subplots(figsize=(9, 4.4))
    xs = np.arange(len(STAGES))
    for i, v in enumerate(("GENIE", "SI", "R3", "R2")):
        lab = {"GENIE": "GENIE (production v1.0)", "SI": "SI (GENIE, re-simulated)", "R3": "R3 NEUT + NucDeEx",
               "R2": "R2 NEUT + o16_deexcitation"}[v]
        f_, e_ = np.array(cut[v]["fraction"]), np.array(cut[v]["se"])
        lower = np.minimum(e_, np.maximum(f_ - 2e-3, 0))     # log axis: clip lower bars at the axis floor
        ax.errorbar(xs + (i - 1.5) * 0.08, f_, yerr=[lower, e_], fmt="o-", ms=4, lw=1.5,
                    color=COLORS[v], label=lab, capsize=2)
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(STAGES, rotation=25, ha="right", fontsize=8)
    ax.set_ylabel("fraction of true FV νNCQE events surviving")
    ax.set_title(f"NCQE selection cut flow, CV runs {args.runs} (S events; NEUT draws averaged per event)", fontsize=10)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    outs = [out / "cutflow.png", out / "cutflow.pdf"]
    fig.savefig(outs[0], dpi=150); fig.savefig(outs[1]); plt.close(fig)
    write_sidecar(outs, inputs=inputs, params=dict(runs=args.runs, tag=args.tag))
    print(f"checks: cut flow == mc_select_file in all files: {checks['cutflow_equals_selection_all']}; "
          f"carrier TunedCV weights: {checks['carrier_cv_weights']}")
    for v, s in summary.items():
        print(f"{v}: N_true FV nu {s['N_true_FV_nu']:.2f}, OOFV-in-tank nu {s['N_true_OOFV_tank_nu']:.2f}; "
              f"yields {json.dumps({k: round(x, 3) for k, x in s['yields_unscaled'].items()})}; eff_sig {s['eff_sig']}")
    for v, c in cut.items():
        print(f"cut flow {v} (N={c['events']}): " + ", ".join(f"{f:.3f}±{e:.3f}" for f, e in zip(c["fraction"], c["se"])))
        if "minus_GENIE" in c:
            print(f"   {v} - GENIE: " + ", ".join(f"{f:+.3f}±{e:.3f}" for f, e in zip(c["minus_GENIE"], c["minus_GENIE_se"])))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()

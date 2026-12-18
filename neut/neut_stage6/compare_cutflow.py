#!/usr/bin/env python3
"""compare_cutflow.py: NEUT (rung B, Stage 4 ntuples, CV runs 0-9) vs the full GENIE sample (genie_cutflow_full.py),
stage by stage of the NCQE selection, for the two classes the extraction scales with f:
  sig   true nuNCQE in the FV (M_sig),   oofv  true nuNCQE in the tank outside the FV (M_OOFVnu).
NEUT fractions: draws averaged per GENIE event, standard errors clustered by GENIE event. GENIE: weighted binomial SE.
Indicative only: R = (M_sig + M_OOFVnu)_NEUT / (M_sig + M_OOFVnu)_GENIE at the final (CV) stage, using GENIE's class
totals; with unchanged backgrounds, the extracted cross section would scale by about 1/R.
Writes only results/stage6_proto/<tag>/ (refuses an existing directory): compare_cutflow.json, compare_cutflow.{png,pdf}.

Usage: compare_cutflow.py --tag compare_v1 --genie results/stage6_proto/genie_full_v1/genie_cutflow.json
"""
import argparse
import collections
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
import splice_proto as SP  # noqa: E402

PROJECT = Path(__file__).resolve().parents[1]


def neut_flow(variant, runs):
    """Per GENIE (carrier) event: list of stages reached by its draws, for each class."""
    flow = {"sig": collections.defaultdict(list), "oofv": collections.defaultdict(list)}
    for r in runs:
        path = SP.NTUPLES / f"toolchain_{variant.lower()}" / "toolchain" / f"MC_{r}.root"
        last, _ = SP.cutflow_file(path)
        tm, _ = SP.truth_per_event(path)
        car = SP.carrier_of_subset(variant, r)
        for name, m in (("sig", tm["fv"] & tm["nu"]), ("oofv", ~tm["ext"] & ~tm["fv"] & tm["nu"])):
            for k in np.flatnonzero(m):
                flow[name][(r, car[k])].append(last[k])
    return flow


def clustered(flow_c, n_st):
    frac = np.array([[np.mean(np.array(v) >= s) for s in range(n_st)] for v in flow_c.values()])
    return frac.mean(0), frac.std(0, ddof=1) / np.sqrt(len(frac)), len(frac)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--genie", type=Path, required=True)
    ap.add_argument("--runs", default="0-9")
    ap.add_argument("--out-root", type=Path, default=PROJECT / "results/stage6_proto")
    args = ap.parse_args()
    out = args.out_root / args.tag
    if out.exists():
        raise SystemExit(f"{out} exists: choose another --tag")
    lo, hi = (int(x) for x in args.runs.split("-"))
    runs = list(range(lo, hi + 1))
    G = json.loads(args.genie.read_text())
    n_st = len(SP.STAGES)
    res = dict(runs=runs, stages=SP.STAGES, genie_files=G["files"], genie=G, neut={})
    for v in ("SI", "R3", "R2"):
        fl = neut_flow(v, runs)
        res["neut"][v] = {}
        for c in ("sig", "oofv"):
            f, se, n = clustered(fl[c], n_st)
            g, gse = np.array(G[c]["fraction"]), np.array(G[c]["se"])
            ratio = f / g
            ratio_se = ratio * np.sqrt((se / np.where(f > 0, f, np.nan)) ** 2 + (gse / g) ** 2)
            res["neut"][v][c] = dict(events=n, fraction=f.tolist(), se=se.tolist(), ratio_to_genie=ratio.tolist(),
                                     ratio_se=ratio_se.tolist())
        # indicative: (M_sig + M_OOFVnu) ratio at the final stage, with GENIE's class totals
        Ns, No = G["sig"]["weighted"][-1], G["oofv"]["weighted"][-1]
        es, eo = res["neut"][v]["sig"]["fraction"][-1], res["neut"][v]["oofv"]["fraction"][-1]
        ss, so = res["neut"][v]["sig"]["se"][-1], res["neut"][v]["oofv"]["se"][-1]
        gs, go = G["sig"]["fraction"][-1], G["oofv"]["fraction"][-1]
        num, den = es * Ns + eo * No, gs * Ns + go * No
        R = num / den
        R_se = np.sqrt((ss * Ns) ** 2 + (so * No) ** 2) / den   # NEUT statistics only (GENIE's is ~5x smaller)
        res["neut"][v]["final_signal_like_ratio"] = dict(R=R, R_se_neut_stat=R_se, implied_sigma_scale=1 / R)
    out.mkdir(parents=True)
    (out / "compare_cutflow.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    sys.path.insert(0, "/workspace/hep/common")
    from hep_provenance import write_sidecar
    inputs = [args.genie, SP.NTUPLES, SP.GHEP]
    write_sidecar(out / "compare_cutflow.json", inputs=inputs, params=dict(runs=args.runs, tag=args.tag))
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    colors = {"SI": "#00b894", "R3": "#257de0", "R2": "#f47230"}
    xs = np.arange(n_st)
    for ax, c, title in zip(axes, ("sig", "oofv"), ("true FV νNCQE (M_sig class)", "true νNCQE in tank, outside FV (M_OOFVν class)")):
        for i, v in enumerate(("SI", "R3", "R2")):
            d = res["neut"][v][c]
            ax.errorbar(xs + (i - 1) * 0.1, d["ratio_to_genie"], yerr=d["ratio_se"], fmt="o-", ms=4, lw=1.4,
                        color=colors[v], capsize=2, label=f"{v} / GENIE full sample")
        ax.axhline(1, color="#8a8a8a", lw=1)
        ax.set_xticks(xs)
        ax.set_xticklabels(SP.STAGES, rotation=25, ha="right", fontsize=8)
        ax.set_title(title, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
    axes[0].set_ylabel("surviving fraction, ratio to GENIE (3922 files)")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(f"NCQE cut flow: rung-B NEUT (CV runs {args.runs}) vs full GENIE sample", fontsize=11)
    fig.tight_layout()
    outs = [out / "compare_cutflow.png", out / "compare_cutflow.pdf"]
    fig.savefig(outs[0], dpi=150); fig.savefig(outs[1]); plt.close(fig)
    write_sidecar(outs, inputs=inputs, params=dict(runs=args.runs, tag=args.tag))
    for v in ("SI", "R3", "R2"):
        for c in ("sig", "oofv"):
            d = res["neut"][v][c]
            print(f"{v} {c} (N={d['events']}): " + ", ".join(f"{r:.2f}±{e:.2f}" for r, e in zip(d["ratio_to_genie"], d["ratio_se"])))
        x = res["neut"][v]["final_signal_like_ratio"]
        print(f"   {v}: (M_sig+M_OOFVnu) ratio R = {x['R']:.3f} ± {x['R_se_neut_stat']:.3f} (NEUT stat); implied σ scale 1/R = {x['implied_sigma_scale']:.3f}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()

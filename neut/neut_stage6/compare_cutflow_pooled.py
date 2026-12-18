#!/usr/bin/env python3
"""compare_cutflow_pooled.py: compare_cutflow.py for the pooled NEUT sample (Stage 6 statistics sample, ../PLAN.md):
  CV runs 0-9     Stage 4 ntuples (gpvm_outputs/stage4/toolchain_<v>/toolchain/), ndraw 10, keys from the Stage 3a GHEP
                  neutinfo (splice_proto.carrier_of_subset)
  CV runs 10-139  Stage 6 ntuples (<stats-dir>/toolchain_<v>/toolchain/), ndraw 40, keys from <stats-dir>/keys6a/<V>_<run>.txt
Variants R3 and R2 (SI exists for runs 0-9 only: results/stage6_proto/compare_runs0-9_v1). Run 28 has no carrier (its
CV GHEP file is truncated), so it is excluded by default.

Estimator: compare_cutflow.py's (its `clustered` is imported): per carrier event, the fraction of its draws reaching each
stage; mean over carrier events; SE clustered by carrier event. A carrier counts once whatever its ndraw, which is the
per-run 1/ndraw weighting. Checked per file, the script stops otherwise: ntuple entries = keys, subset entries = 0..n-1,
mcEntryNumber = entry index, every carrier has exactly ndraw draws.
Added to compare_cutflow.py's output:
  - R's GENIE statistical error (from the full-sample fraction SEs, class totals held fixed), next to the NEUT one
  - R3 - R2 per stage, paired by carrier event, SE clustered by carrier event (the de-excitation effect)
  - a run without ntuple or keys for every variant is skipped and listed, so R3 and R2 always use the same runs

Writes only results/stage6_proto/<tag>/ (refuses an existing directory): compare_cutflow.json, compare_cutflow.{png,pdf}
with provenance sidecars.

Usage: compare_cutflow_pooled.py --tag compare_pooled_v1 --genie results/stage6_proto/genie_full_v1/genie_cutflow.json
           [--runs 0-139] [--exclude 28] [--stats-dir gpvm_outputs/stage6_stats]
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
import compare_cutflow as CC  # noqa: E402

PROJECT = Path(__file__).resolve().parents[1]
STAGE4_RUNS = set(range(0, 10))        # runs whose NEUT events are the Stage 4 test productions (ndraw 10)
STAGE4_NDRAW = {"R3": 10, "R2": 10}
STATS_NDRAW = 40                       # run_stage6a.sh NDRAW
VARIANTS = ("R3", "R2")
CLASSES = ("sig", "oofv")
KEYS_HEADER = "subset_entry genie_entry"


def parse_runs(spec):
    """'0-9,12,20-22' -> sorted run list."""
    runs = set()
    for item in spec.split(","):
        lo, _, hi = item.strip().partition("-")
        runs.update(range(int(lo), int(hi or lo) + 1))
    return sorted(runs)


def run_label(runs):
    """[0, 1, 2, 5] -> '0-2,5' (for titles and logs)."""
    parts, start = [], None
    for i, r in enumerate(runs):
        if start is None:
            start = r
        if i + 1 == len(runs) or runs[i + 1] != r + 1:
            parts.append(f"{start}" if start == r else f"{start}-{r}")
            start = None
    return ",".join(parts)


def read_keys_txt(path):
    """keys6a/<V>_<run>.txt (dump_keys.C) -> {subset_entry: genie_entry}."""
    with open(path) as handle:
        header = handle.readline().strip()
        if header != KEYS_HEADER:
            raise SystemExit(f"{path}: header '{header}', expected '{KEYS_HEADER}'")
        pairs = [tuple(int(x) for x in line.split()) for line in handle if line.strip()]
    return dict(pairs)


def source(v, r, stats_dir):
    """Where variant v's NEUT events of run r are: sample name, ndraw, ntuple path, keys path and a keys reader."""
    if r in STAGE4_RUNS:
        keys_path = SP.GHEP / v / f"gntp.{r}.ghep.root"
        return dict(sample="stage4", ndraw=STAGE4_NDRAW[v], keys_path=keys_path,
                    ntuple=SP.NTUPLES / f"toolchain_{v.lower()}" / "toolchain" / f"MC_{r}.root",
                    read_keys=lambda: SP.carrier_of_subset(v, r))
    keys_path = stats_dir / "keys6a" / f"{v}_{r}.txt"
    return dict(sample="stats", ndraw=STATS_NDRAW, keys_path=keys_path,
                ntuple=stats_dir / f"toolchain_{v.lower()}" / "toolchain" / f"MC_{r}.root",
                read_keys=lambda: read_keys_txt(keys_path))


def neut_flow(v, runs, stats_dir, checks):
    """Per carrier event (run, GENIE entry): the stages reached by its draws, for each class. Stops on a failed check."""
    flow = {c: collections.defaultdict(list) for c in CLASSES}
    for r in runs:
        src = source(v, r, stats_dir)
        last, _ = SP.cutflow_file(src["ntuple"])
        tm, _ = SP.truth_per_event(src["ntuple"])
        car = src["read_keys"]()
        mc_entry = uproot.open(src["ntuple"])["phaseIITriggerTree"]["mcEntryNumber"].array(library="np")
        draws = collections.Counter(car.values())
        problems = []
        if len(last) != len(car) or sorted(car) != list(range(len(last))):
            problems.append(f"{len(last)} ntuple entries vs {len(car)} keys (subset entries must be 0..n-1)")
        if not np.array_equal(mc_entry, np.arange(len(mc_entry))):
            problems.append("mcEntryNumber is not the entry index")
        if set(draws.values()) != {src["ndraw"]}:
            problems.append(f"draws per carrier {sorted(set(draws.values()))}, expected {src['ndraw']}")
        if problems:
            raise SystemExit(f"{v} run {r} ({src['ntuple']}): " + "; ".join(problems))
        checks.append(dict(variant=v, run=r, sample=src["sample"], entries=len(last), carriers=len(draws),
                           ndraw=src["ndraw"]))
        for c, m in (("sig", tm["fv"] & tm["nu"]), ("oofv", ~tm["ext"] & ~tm["fv"] & tm["nu"])):
            for k in np.flatnonzero(m):
                flow[c][(r, car[k])].append(last[k])
    return flow


def paired_difference(flow_a, flow_b, n_st):
    """Mean over carrier events present in both of (fraction of a's draws - fraction of b's draws) per stage, with the
    SE clustered by carrier event."""
    keys = sorted(set(flow_a) & set(flow_b))
    d = np.array([[np.mean(np.array(flow_a[k]) >= s) - np.mean(np.array(flow_b[k]) >= s) for s in range(n_st)]
                  for k in keys])
    return d.mean(0), d.std(0, ddof=1) / np.sqrt(len(d)), len(keys)


def pooled(runs, stats_dir, G):
    """The comparison for the runs given (all must have every variant's files). Returns the result dict."""
    n_st = len(SP.STAGES)
    checks, flows = [], {}
    res = dict(runs=runs, stages=SP.STAGES, genie_files=G["files"], genie=G, neut={}, checks=checks)
    for v in VARIANTS:
        flows[v] = neut_flow(v, runs, stats_dir, checks)
        res["neut"][v] = {}
        for c in CLASSES:
            f, se, n = CC.clustered(flows[v][c], n_st)
            g, gse = np.array(G[c]["fraction"]), np.array(G[c]["se"])
            ratio = f / g
            ratio_se = ratio * np.sqrt((se / np.where(f > 0, f, np.nan)) ** 2 + (gse / g) ** 2)
            res["neut"][v][c] = dict(events=n, fraction=f.tolist(), se=se.tolist(), ratio_to_genie=ratio.tolist(),
                                     ratio_se=ratio_se.tolist())
        # (M_sig + M_OOFVnu) ratio at the final stage, with GENIE's class totals (as compare_cutflow.py)
        Ns, No = G["sig"]["weighted"][-1], G["oofv"]["weighted"][-1]
        es, eo = res["neut"][v]["sig"]["fraction"][-1], res["neut"][v]["oofv"]["fraction"][-1]
        ss, so = res["neut"][v]["sig"]["se"][-1], res["neut"][v]["oofv"]["se"][-1]
        gs, go = G["sig"]["fraction"][-1], G["oofv"]["fraction"][-1]
        gss, gso = G["sig"]["se"][-1], G["oofv"]["se"][-1]
        num, den = es * Ns + eo * No, gs * Ns + go * No
        R = num / den
        R_se = np.sqrt((ss * Ns) ** 2 + (so * No) ** 2) / den
        R_se_genie = R * np.sqrt((gss * Ns) ** 2 + (gso * No) ** 2) / den     # the two classes are disjoint events
        res["neut"][v]["final_signal_like_ratio"] = dict(R=R, R_se_neut_stat=R_se, R_se_genie_stat=R_se_genie,
                                                         R_se_total_stat=float(np.hypot(R_se, R_se_genie)),
                                                         implied_sigma_scale=1 / R)
    res["R3_minus_R2"] = {}
    for c in CLASSES:
        same = set(flows["R3"][c]) == set(flows["R2"][c])
        d, dse, n = paired_difference(flows["R3"][c], flows["R2"][c], n_st)
        res["R3_minus_R2"][c] = dict(events=n, same_carrier_events_in_both=same, diff=d.tolist(), se=dse.tolist())
    samples = collections.Counter((x["variant"], x["sample"]) for x in checks)
    carriers = collections.Counter()
    for x in checks:
        carriers[(x["variant"], x["sample"])] += x["carriers"]
    res["sample_summary"] = {f"{v} {s}": dict(runs=samples[(v, s)], carriers=carriers[(v, s)]) for v, s in sorted(samples)}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--genie", type=Path, required=True)
    ap.add_argument("--runs", default="0-139")
    ap.add_argument("--exclude", default="28", help="runs to leave out, comma-separated ('' for none)")
    ap.add_argument("--stats-dir", type=Path, default=PROJECT / "gpvm_outputs/stage6_stats")
    ap.add_argument("--out-root", type=Path, default=PROJECT / "results/stage6_proto")
    args = ap.parse_args()
    out = args.out_root / args.tag
    if out.exists():
        raise SystemExit(f"{out} exists: choose another --tag")
    excluded = parse_runs(args.exclude) if args.exclude.strip() else []
    requested = [r for r in parse_runs(args.runs) if r not in excluded]
    runs, skipped = [], []
    for r in requested:          # every variant needs both files, so that R3 and R2 use the same runs
        srcs = [source(v, r, args.stats_dir) for v in VARIANTS]
        missing = [str(p) for s in srcs for p in (s["ntuple"], s["keys_path"]) if not p.exists()]
        (skipped if missing else runs).append(r)
        if missing:
            print(f"run {r}: skipped, missing {missing}")
    if not runs:
        raise SystemExit("no run has all its files")
    G = json.loads(args.genie.read_text())
    res = pooled(runs, args.stats_dir, G)
    res.update(runs_requested=args.runs, runs_excluded=excluded, runs_skipped_missing_files=skipped,
               ndraw=dict(stage4=STAGE4_NDRAW, stats=STATS_NDRAW))
    out.mkdir(parents=True)
    (out / "compare_cutflow.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    sys.path.insert(0, "/workspace/hep/common")
    from hep_provenance import write_sidecar
    inputs = [args.genie, SP.NTUPLES, SP.GHEP, args.stats_dir]
    params = dict(runs=run_label(runs), runs_requested=args.runs, exclude=args.exclude, skipped=skipped, tag=args.tag)
    write_sidecar(out / "compare_cutflow.json", inputs=inputs, params=params)
    n_st = len(SP.STAGES)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    colors = {"R3": "#257de0", "R2": "#f47230"}
    xs = np.arange(n_st)
    for ax, c, title in zip(axes, CLASSES, ("true FV νNCQE (M_sig class)", "true νNCQE in tank, outside FV (M_OOFVν class)")):
        for i, v in enumerate(VARIANTS):
            d = res["neut"][v][c]
            ax.errorbar(xs + (i - 0.5) * 0.1, d["ratio_to_genie"], yerr=d["ratio_se"], fmt="o-", ms=4, lw=1.4,
                        color=colors[v], capsize=2, label=f"{v} / GENIE full sample ({d['events']} carrier events)")
        ax.axhline(1, color="#8a8a8a", lw=1)
        ax.set_xticks(xs)
        ax.set_xticklabels(SP.STAGES, rotation=25, ha="right", fontsize=8)
        ax.set_title(title, fontsize=10)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel(f"surviving fraction, ratio to GENIE ({G['files']} files)")
    fig.suptitle(f"NCQE cut flow: rung-B NEUT (CV runs {run_label(runs)}, {len(runs)} runs) vs full GENIE sample",
                 fontsize=11)
    fig.tight_layout()
    outs = [out / "compare_cutflow.png", out / "compare_cutflow.pdf"]
    fig.savefig(outs[0], dpi=150); fig.savefig(outs[1]); plt.close(fig)
    write_sidecar(outs, inputs=inputs, params=params)
    print(f"runs used: {run_label(runs)} ({len(runs)}); skipped (missing files): {skipped}; excluded: {excluded}")
    print("samples: " + "; ".join(f"{k}: {x['runs']} runs, {x['carriers']} carriers" for k, x in res["sample_summary"].items()))
    for v in VARIANTS:
        for c in CLASSES:
            d = res["neut"][v][c]
            print(f"{v} {c} (N={d['events']}): " + ", ".join(f"{r:.2f}±{e:.2f}" for r, e in zip(d["ratio_to_genie"], d["ratio_se"])))
        x = res["neut"][v]["final_signal_like_ratio"]
        print(f"   {v}: (M_sig+M_OOFVnu) ratio R = {x['R']:.3f} ± {x['R_se_neut_stat']:.3f} (NEUT stat) "
              f"± {x['R_se_genie_stat']:.3f} (GENIE stat); implied σ scale 1/R = {x['implied_sigma_scale']:.3f}")
    for c in CLASSES:
        d = res["R3_minus_R2"][c]
        print(f"R3 - R2 {c} (N={d['events']}, same carriers: {d['same_carrier_events_in_both']}): "
              + ", ".join(f"{x:+.4f}±{e:.4f}" for x, e in zip(d["diff"], d["se"])))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()

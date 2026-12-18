#!/usr/bin/env python3
"""genie_cutflow_full.py: the NCQE selection cut flow of the full production GENIE sample (v1.0, 3922 files, local copy
NCQE-GENIE-samples/MC_GENIE-O16), as the precise GENIE reference for the NEUT comparison (Stage 6 prototype, step 1).

Per file: splice_proto.cutflow_file (the v3 cuts in order; it ends in exactly lib.selection.mc_select_file's selection,
checked on 40 files) and the v3 truth masks / TunedCV weights. Counted per event, weighted:
  sig   true nuNCQE (16O, nu_mu + nu_e) with the true vertex in the FV        (the M_sig / N_true class)
  oofv  true nuNCQE in the tank, outside the FV                               (the M_OOFVnu class)
Check: every file's final selection equals the frozen v3 cache (cache/mc_sel_Empirical.npz, read-only), event by
event; the totals equal the cache's truth array and its CV-selected M_sig and M_OOFVnu.
Writes only results/stage6_proto/<tag>/genie_cutflow.json (+ sidecar); refuses an existing directory.

Usage: genie_cutflow_full.py --tag genie_full_v1 [--workers 12] [--max-files N]
"""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import splice_proto as SP  # noqa: E402  (also imports the v3 lib, read-only)

PROJECT = Path(__file__).resolve().parents[1]
CACHE = SP.V3 / "cache" / "mc_sel_Empirical.npz"


def work(args):
    i, path = args
    last, final = SP.cutflow_file(path)
    tm, w = SP.truth_per_event(path)
    sig = tm["fv"] & tm["nu"]
    oofv = ~tm["ext"] & ~tm["fv"] & tm["nu"]
    n_st = len(SP.STAGES)
    out = {}
    for name, m in (("sig", sig), ("oofv", oofv)):
        out[name] = np.array([w[m & (last >= s)].sum() for s in range(n_st)] + [w[m].sum()])
        out[name + "_w2"] = np.array([(w[m & (last >= s)] ** 2).sum() for s in range(n_st)] + [(w[m] ** 2).sum()])
    return i, out, sorted(final)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--max-files", type=int, default=None)
    ap.add_argument("--out-root", type=Path, default=PROJECT / "results/stage6_proto")
    args = ap.parse_args()
    out_dir = args.out_root / args.tag
    if out_dir.exists():
        raise SystemExit(f"{out_dir} exists: choose another --tag")
    names = sorted(f for f in os.listdir(SP.GENIE_DIR) if f.endswith(".root"))
    cache = dict(np.load(CACHE, allow_pickle=False))
    assert list(cache["files"]) == names, "file list differs from the v3 cache"
    if args.max_files:
        names = names[:args.max_files]
    jobs = [(i, str(SP.GENIE_DIR / n)) for i, n in enumerate(names)]
    tot = {k: 0 for k in ("sig", "sig_w2", "oofv", "oofv_w2")}
    mismatch = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for n_done, (i, out, final) in enumerate(ex.map(work, jobs, chunksize=8), 1):
            for k in tot:
                tot[k] = tot[k] + out[k]
            ref = sorted(cache["ce"][cache["fidx"] == i].astype(int).tolist())
            if final != ref:
                mismatch.append(names[i])
            if n_done % 500 == 0:
                print(f"  {n_done}/{len(jobs)} files", flush=True)
    stages = SP.STAGES + ["(all events of the class)"]
    full = args.max_files is None
    cv = cache["in_win"] & cache["in26"]
    cache_msig = float(cache["w"][cv & (cache["cat"] == 0)].sum())
    cache_moofv = float(cache["w"][cv & cache["oofv_nu"]].sum())
    res = dict(files=len(names), files_mismatching_v3_cache=mismatch, stages=stages,
               sig=dict(weighted=tot["sig"].tolist(), fraction=(tot["sig"][:-1] / tot["sig"][-1]).tolist()),
               oofv=dict(weighted=tot["oofv"].tolist(), fraction=(tot["oofv"][:-1] / tot["oofv"][-1]).tolist()))
    for c in ("sig", "oofv"):   # binomial SE with weights (weights are 1 for these NC classes)
        p = np.array(res[c]["fraction"])
        n_eff = tot[c][-1] ** 2 / tot[c + "_w2"][-1]
        res[c]["se"] = np.sqrt(p * (1 - p) / n_eff).tolist()
    if full:
        res["checks"] = dict(N_true_FV_equals_cache=bool(np.isclose(tot["sig"][-1], cache["truth"][0])),
                             N_true_OOFV_equals_cache=bool(np.isclose(tot["oofv"][-1], cache["truth"][2])),
                             M_sig_final_stage=float(tot["sig"][-2]), M_sig_cache=cache_msig,
                             M_OOFVnu_final_stage=float(tot["oofv"][-2]), M_OOFVnu_cache=cache_moofv)
    out_dir.mkdir(parents=True)
    out_json = out_dir / "genie_cutflow.json"
    out_json.write_text(json.dumps(res, indent=1) + "\n")
    sys.path.insert(0, "/workspace/hep/common")
    from hep_provenance import write_sidecar
    write_sidecar(out_json, inputs=[SP.GENIE_DIR, CACHE], params=dict(files=len(names), tag=args.tag,
                                                                    selection="v3 lib.selection cuts via splice_proto"))
    print(f"files {len(names)}; mismatching the v3 cache: {len(mismatch)} {mismatch[:5]}")
    for c in ("sig", "oofv"):
        print(f"{c}: N = {tot[c][-1]:.0f}; " + ", ".join(f"{f:.4f}±{e:.4f}" for f, e in zip(res[c]['fraction'], res[c]['se'])))
    if full:
        print(f"checks: {res['checks']}")
    print(f"wrote {out_json}")


if __name__ == "__main__":
    main()

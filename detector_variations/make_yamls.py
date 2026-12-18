#!/usr/bin/env python3
"""Write the mcprod production YAMLs of the Empirical-model detector variations (PLAN.md) into productions/.

One production per WCSim configuration, all on the CV sample's own GENIE + anniedirt files and the 3922 runs of
MC_toolchain/v1.0 (runs_v1.0.txt), plus a toolchain-only closure production (T1). The YAMLs are generated so that the
run list and the shared settings cannot drift between variants. Each YAML is then loaded with mcprod's own loader
(--mcprod), which rejects unknown keys and resolves every path.

    python3 make_yamls.py [--mcprod /workspace/hep/ANNIE/grid_scripts/ANNIE_MC_Production] [--full]

--full writes the full-campaign versions of the four variants into productions/full/ (PLAN.md section 5): the same
production names, plus job resources sized from the T2/T3 tests and the toolchain reading WCSim from scratch. The
as-tested YAMLs in productions/ are left as they are.

Refuses to change an existing YAML (they are the record of what was submitted); delete it first on purpose.
"""
import argparse
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS_FILE = os.path.join(HERE, "runs_v1.0.txt")

USER = "doran"
EMP = "/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model"            # the CV sample (genie, anniedirt, wcsim, v1.0)
WCSIM_ROOT = "/pnfs/annie/persistent/users/doran/WCSim_genie_physics_list_variations/EMPIRICAL-MODEL"
NTUPLE_ROOT = "/pnfs/annie/persistent/users/doran/GENIE_CV_physics_list_variation/EMPIRICAL-MODEL"
PROD_WCSIM = "/pnfs/annie/persistent/users/doran/grid_scripts/WCSIM_PRODUCTION/WCSim.tar.gz"   # md5 021735a4, the CV's
TA_TARBALL = "/pnfs/annie/persistent/users/doran/tarballs/NC_CC_Nov_6_2025_ToolAnalysis.tar.gz"  # md5 bbddeb44
SCRATCH = "/pnfs/annie/scratch/users/doran/ANNIE_MC_Production"

# production name, persistent folder name, WCSim tarball, what differs from the CV sample's detector simulation
VARIANTS = [
    ("detvar_emp_nominal", "nominal_mcprod", PROD_WCSIM,
     "nothing: the production tarball rerun through mcprod (seed run + 1). Control for the tests; full production "
     "only if decided after the tests (PLAN.md section 4)"),
    ("detvar_emp_bic", "QGSP_BIC_HP", WCSIM_ROOT + "/tarballs/WCSim_QGSP_BIC_HP.tar.gz",
     "physics list QGSP_BIC_HP instead of FTFP_BERT_HP (jobOptions.mac)"),
    ("detvar_emp_inclxx", "QGSP_INCLXX_HP", WCSIM_ROOT + "/tarballs/WCSim_QGSP_INCLXX_HP.tar.gz",
     "physics list QGSP_INCLXX_HP instead of FTFP_BERT_HP (jobOptions.mac)"),
    ("detvar_emp_rce095", "rCE_0.95", WCSIM_ROOT + "/tarballs/WCSim_rCE_0.95.tar.gz",
     "global collection efficiency x0.95: QEratio and QEratioWB 1.50 -> 1.425 (tuning_parameters.mac)"),
    ("detvar_emp_rce105", "rCE_1.05", WCSIM_ROOT + "/tarballs/WCSim_rCE_1.05.tar.gz",
     "global collection efficiency x1.05: QEratio and QEratioWB 1.50 -> 1.575 (tuning_parameters.mac)"),
]

# Full campaign only. mcprod defaults are 4000MB / 5GB / 4h for both stages; the 48 T2/T3 test jobs (2026-12-09) reached
# WCSim 3.97 h, RSS 1.0 GB (cgroup 1.9 GB), disk 0.76 GB; toolchain 3.52 h, RSS 1.7 GB (cgroup 4.0 GB), disk 4.13 GB.
# Walltime holds are not auto-released, so lifetime = 2 x the longest job (mcprod's estimate rule); memory unchanged.
FULL_RESOURCES = {"wcsim": "{memory: 4000MB, disk: 5GB, lifetime: 8h}",
                  "toolchain": "{memory: 4000MB, disk: 7GB, lifetime: 8h}"}

TOOLCHAIN = """toolchain:
  source_dir: /exp/annie/app/users/doran
  ta_folder: NC_CC_Nov_6_2025
  toolchain: NCQE_XS_reco
  # the tarball's own configfiles/NCQE_XS_reco/config_GENIE.py (md5 de2552ec): production settings, Reweight_fill 1,
  # LoadReweightGenieEvent + ReweightFlux, i.e. every weight branch of the CV ntuples (PLAN.md decision D3)
  config_hook: tarball
  tarball: {ta_tarball}
  version: detvar_v1
  genie_input: {emp}/genie/ghep
  pot_input: {emp}/genie/POT
"""


def read_runs():
    with open(RUNS_FILE) as f:
        runs = [int(line) for line in f if line.strip() and not line.startswith("#")]
    assert len(runs) == len(set(runs)) == 3922 and runs == sorted(runs), "unexpected run list"
    return runs


def flow_list(values, indent="    ", width=116):
    """YAML flow list wrapped at `width` columns."""
    lines, cur = [], indent + "["
    for i, v in enumerate(values):
        item = str(v) + ("]" if i == len(values) - 1 else ", ")
        if len(cur) + len(item.rstrip()) > width:
            lines.append(cur.rstrip())
            cur = indent + " "
        cur += item
    lines.append(cur)
    return "\n".join(lines)


def variant_yaml(name, folder, tarball, change, runs, runs_md5, full=False):
    head = (f"# Empirical-model detector variation (NCQE_Paper_Box/Working_Directory_Agent/detvar_empirical/PLAN.md).\n"
            f"# WCSim differs from the CV sample's in: {change}.\n"
            f"# Inputs: the CV sample's own GENIE and anniedirt files; runs = MC_toolchain/v1.0 (runs_v1.0.txt md5 "
            f"{runs_md5[:8]}).\n"
            f"# Generated by make_yamls.py. Submit wcsim with --ignore-gate (no mcprod GENIE/anniedirt stage).\n")
    if full:
        head += ("# FULL CAMPAIGN version (make_yamls.py --full): job resources sized from the T2/T3 tests, and the\n"
                 f"# toolchain reads this production's WCSim output on scratch. As tested: productions/{name}.yaml.\n")
        wcsim_extra = f"  resources: {FULL_RESOURCES['wcsim']}\n"
        toolchain_tail = (f"  resources: {FULL_RESOURCES['toolchain']}\n"
                          f"  # this production's WCSim output on scratch (PLAN.md section 5: analyse on scratch before the\n"
                          f"  # copy to persistent)\n"
                          f"  wcsim_input: {SCRATCH}/{name}/wcsim\n")
    else:
        wcsim_extra = ""
        toolchain_tail = (f"  # Full toolchain campaign only (PLAN.md section 5: analyse on scratch before the copy to persistent). Uncomment\n"
                          f"  # before `submit ... toolchain` without --test; leave commented for the test (it reads test/wcsim).\n"
                          f"  # wcsim_input: {SCRATCH}/{name}/wcsim\n")
    wcsim_dir, ntuple_dir = f"{WCSIM_ROOT}/{folder}", f"{NTUPLE_ROOT}/{folder}"
    return (head + f"""production:
  name: {name}
  user: {USER}

runs:
  list:
{flow_list(runs)}

wcsim:
  genie_input: {EMP}/genie/ghep
  dirt_input: {EMP}/anniedirt/annie
  tarball: {tarball}
  outputs: pmt
{wcsim_extra}
""" + TOOLCHAIN.format(ta_tarball=TA_TARBALL, emp=EMP) + toolchain_tail + f"""
layout:
  wcsim:
    pmt: {wcsim_dir}
    logs: {wcsim_dir}/logs
  toolchain:
    root: {ntuple_dir}
    logs: {ntuple_dir}/logs
    pot_summary: {ntuple_dir}/POT_summary.txt
""")


def t1_yaml():
    return ("# T1 toolchain closure (NCQE_Paper_Box/Working_Directory_Agent/detvar_empirical/PLAN.md): the production\n"
            "# toolchain tarball through mcprod over the CV sample's OWN WCSim files, runs 0-9, to compare with\n"
            "# MC_toolchain/v1.0 and the 44-knob production event by event. Test only:\n"
            "# submit toolchain --test --ignore-gate. Generated by make_yamls.py.\n"
            """production:
  name: detvar_emp_t1
  user: doran

runs:
  range: [0, 9]

""" + TOOLCHAIN.format(ta_tarball=TA_TARBALL, emp=EMP) + f"""  wcsim_input: {EMP}/wcsim/pmts
""")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mcprod", default="/workspace/hep/ANNIE/grid_scripts/ANNIE_MC_Production")
    ap.add_argument("--full", action="store_true", help="full-campaign versions of the four variants, in productions/full/")
    args = ap.parse_args()
    runs = read_runs()
    runs_md5 = hashlib.md5(open(RUNS_FILE, "rb").read()).hexdigest()
    if args.full:                          # no nominal control in the full campaign (PLAN.md decision D6)
        texts = {name: variant_yaml(name, folder, tarball, change, runs, runs_md5, full=True)
                 for name, folder, tarball, change in VARIANTS if name != "detvar_emp_nominal"}
    else:
        texts = {"detvar_emp_t1": t1_yaml()}
        for name, folder, tarball, change in VARIANTS:
            texts[name] = variant_yaml(name, folder, tarball, change, runs, runs_md5)

    sys.path.insert(0, args.mcprod)
    from common.mcprod_lib import config as mcconfig      # mcprod's own loader: unknown keys are errors

    outdir = os.path.join(HERE, "productions", "full") if args.full else os.path.join(HERE, "productions")
    os.makedirs(outdir, exist_ok=True)
    for name, text in texts.items():
        path = os.path.join(outdir, name + ".yaml")
        if os.path.exists(path):
            if open(path).read() != text:
                sys.exit(f"{path} exists and differs; not overwriting (delete it on purpose to regenerate)")
            status = "unchanged"
        else:
            with open(path, "w") as f:
                f.write(text)
            status = "written"
        cfg = mcconfig.load(path)
        n = len(cfg["runs"]["list"]) if cfg["runs"]["list"] is not None else cfg["runs"]["range"]
        print(f"{status:9s} {path}  md5 {hashlib.md5(text.encode()).hexdigest()[:8]}  runs {n}")
        print(f"          wcsim tarball {cfg['wcsim']['tarball']}\n          wcsim -> {cfg['layout']['wcsim']['pmt']}\n"
              f"          toolchain -> {cfg['layout']['toolchain']['root']}  hook {cfg['toolchain']['config_hook']}")
        if args.full:
            print(f"          resources wcsim {cfg['wcsim']['resources']}, toolchain {cfg['toolchain']['resources']}\n"
                  f"          toolchain wcsim_input {cfg['toolchain']['wcsim_input']}")


if __name__ == "__main__":
    main()

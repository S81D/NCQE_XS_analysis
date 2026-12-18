# NEUT de-excitation comparison

Scripts of the comparison with NEUT 6.1.4 in the paper's de-excitation model section. The νNCQE events on ¹⁶O in the
tank water (all flavours, in and outside the FV) are re-simulated with NEUT: **R2** uses NEUT's own
`o16_deexcitation`, **R3** uses NucDeEx 2.2.3. The event rate and the neutrino energies stay GENIE's. The NEUT events go
through the unchanged anniedirt → WCSim → toolchain chain and are spliced into the v1.0 central-value ntuples in place
of the GENIE events they replace. A control sample, **SI**, sends GENIE's own events through the same chain. Each
replaced event is simulated several times: weight the copies by 1/10 (runs 0–9) or 1/40 (runs 10–139).

The files are copied byte for byte from the working area. The folder names are those on the gpvm
(`/exp/annie/data/users/doran/neut_stage{3,4,6}/`), so the relative paths in the scripts still hold.

## Not included: the converter

NEUT is not public. The program that runs NEUT and writes its events in GENIE's format (`ghep`) therefore stays on the
gpvm, in `/exp/annie/data/users/doran/neut_stage2/`, with its build and run scripts and the NEUT cards. The md5s
below are those the production scripts checked and recorded:

| File (gpvm `neut_stage2/`) | md5 |
|---|---|
| `neut_ghep.cxx` (converter) | `ac97c43d8d42cebb5930ba53ea8d6d9d` |
| `Makefile.neut_ghep2c` | `cdb8d1d3e22ce260d0e7a6a485e25b9c` |
| `run_stage2c.sh` (build and closure tests) | `9fdde72c374782eec2263b6ae06802e8` |
| `card_2c_R3_nucdeex.toml` (R3) | `9eb7c1022f83d4c50c765edb81069895` |
| `card_2c_R2_o16deex.toml` (R2) | `459dfb8c1d955bd7d7e69d22f8382bb5` |
| `annie_v07.gdml` | `de58dad979cb517df8efa15bb4b8a636` |
| `../neut_stage6/neut_ghep_si.cxx` (converter of the SI control) | `371b11fa6c24c8762fc27db346eff1d1` |

Building it needs access to NEUT: the build scripts in `S81D/BuildEventGenerators` fetch NEUT from its private
repository.

## Files

| Folder | Files | Runs on | What they do |
|---|---|---|---|
| `neut_stage3/` | `run_stage3a.sh` | gpvm host | Converts runs 0–9 of the CV sample into SI, R3 and R2 (10 copies per event) and copies them to dCache. |
| | `neut_stage3_{si,r3,r2}_empirical.yaml` | `mcprod` | anniedirt and WCSim, runs 0–9. |
| | `run_stage3b_flatten.sh`, `flatten_wcsim.C`, `load_and_flatten.C` | gpvm host | Flatten WCSim output into plain trees (the GENIE entry of each WCSim event). Stage 6b reuses them. |
| `neut_stage4/` | `config_GENIE_NC_CV.py` | toolchain config hook | Turns the production νNCQE toolchain into its CV-only form: GENIE cannot reweight NEUT events. |
| | `neut_stage4_{si,r3,r2}_empirical.yaml` | `mcprod` | Toolchain, runs 0–9. |
| `neut_stage6/` | `run_stage6_chain.sh` → `run_stage6a.sh`, `convert_one.sh`, `dump_keys.C` | gpvm host | Runs 10–139 (40 copies per event): conversion, and the splice keys (which GENIE events each NEUT file replaces). |
| | `neut_stats_{r3,r2,si}_empirical.yaml` | `mcprod` | anniedirt, WCSim and toolchain, runs 10–139. |
| | `run_stage6si_chain.sh` → `run_stage6si.sh`, `convert_si_one.sh`, `check_si_info.C` | gpvm host | SI control, runs 10–139. |
| | `run_stage6b_cvflat.sh` | gpvm host | GENIE entry of every CV WCSim event, for the splice. |
| | `copy_neut_to_persistent.sh` | gpvm host | Copies the grid outputs from scratch to persistent. |
| | `ladder_xs.py` with `splice_proto.py`, `compare_cutflow.py`, `compare_cutflow_pooled.py` | locally | Splice and cross section: drops the replaced GENIE events, adds the NEUT events with weight 1/(number of copies), copies the flux weights from the GENIE event they replace. Uses `lib/` of this repository unchanged. |
| | `genie_cutflow_full.py` | locally | GENIE cut flow, an input of the figures and of the SI check. |
| | `si_parity.py`, `si_sources.py` | locally | SI control: GENIE's own events through the NEUT chain must give the CV result within statistics. |
| | `ladder_figures.py`, `ladder_money_plot.py` | locally | Cut-flow figures and the comparison plot. |

## Samples

With `P` = `/pnfs/annie/persistent/users/doran`: runs 0–9 in `P/NEUT_stage3/{R2,R3,SI}/`, runs 10–139 in
`P/NEUT_stats/{R2,R3,SI}/` (`ghep`, `anniedirt`, `wcsim`, `toolchain`). The splice keys (`keys6a/`, `keys6si/`) are
only in `/exp/annie/data/users/doran/neut_stage6/`. No NEUT sample exists for runs 24, 28, 35, 37, 53, 82, 84, 98,
127, 128 and 139, so the comparison uses the remaining runs.

## Before running

- `/workspace/hep/ANNIE/NCQE_XS_analysis_v3` in `splice_proto.py` (`V3`) is this repository.
- `GENIE_DIR` (`splice_proto.py`) and `BASE_DIR` (`ladder_xs.py`) are the folders of the v1.0 Empirical and Base
  GENIE ntuples.
- `/workspace/hep/common/hep_provenance.py` is a provenance helper that is not in this repository: it writes the
  `.json` sidecars.
- `run_stage6a.sh` and `run_stage6si.sh` check the md5 of the converter source they build or use, and stop if it
  differs.

## Which versions were run

- **gpvm scripts:** these have the same md5 as in the manifests the production scripts wrote on the gpvm:
  `run_stage3a.sh`, `run_stage3b_flatten.sh`, `flatten_wcsim.C`, `load_and_flatten.C`, `run_stage6a.sh` (the later
  of its two recorded versions), `convert_one.sh`, `dump_keys.C`, `run_stage6b_cvflat.sh`, `run_stage6si.sh`,
  `convert_si_one.sh`, `check_si_info.C`.
- **Not in any manifest, so not checked:** the YAMLs, `config_GENIE_NC_CV.py`, `run_stage6_chain.sh`,
  `run_stage6si_chain.sh` and `copy_neut_to_persistent.sh`.
- **Python:** each file's sha256 matches the one recorded in the provenance sidecars of its latest outputs. These
  include the ladder results and the SI control.

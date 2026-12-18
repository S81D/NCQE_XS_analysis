# Detector-response variations

Scripts that produced the **secondary-γ** and **energy-scale** systematic terms from WCSim variations of the
Empirical-model central-value MC (v1.0). The method is described in the reproducibility technote, section
"Detector-response variations". The files are copied byte for byte from the working area where they were run
(2026-12-08 to 2026-12-13). They are a record of what was run, not wired into the notebooks, and the paths in them
are those of that machine (see "Before running").

## Files and order

| Step | File | Runs on | What it does |
|---|---|---|---|
| 1 | `gpvm/make_detvar_tarballs.sh` | gpvm | One WCSim tarball per variation: physics list `QGSP_BIC_HP` or `QGSP_INCLXX_HP`; collection efficiency × 0.95 or × 1.05. `gpvm/tarballs_manifest.txt` lists the changed lines. |
| 2 | `make_yamls.py`, `runs_v1.0.txt` | locally, with `mcprod` | Writes the `mcprod` YAMLs `detvar_emp_*.yaml` into `productions/`: same runs (those of v1.0, `runs_v1.0.txt`) and same settings for every variation. |
| 3 | `gpvm/skim_detvar.sh`, `gpvm/skim_detvar.C` | gpvm host (starts the toolanalysis container) | Skims of each variation's toolchain ntuples: every entry, but only the branches the v3 selection reads (`detvar_xs.py skim-closure` checks that skims and full files give the same selection). |
| 4 | `detvar_xs.py data`, `detvar_xs.py select --dir <skims> --tag <v>` | locally | Data-side inputs, and the v3 selection (`lib/selection.py`, unchanged) per file, saved as a selection cache. Tags: `v10` (reference), `k44` (v1.0's own WCSim events reprocessed: null test), `bic`, `inclxx`, `rce095`, `rce105`. `detvar_xs.py validate` holds the checks V1–V4 (V1: v1.0 reproduces the adopted extraction). |
| 5 | `diagnostics/nowindow_2026-12-13.py` | locally | **The shifts used in the paper.** Each toolchain processing draws new bunch times, so both bunch-timing cuts (first 26 bunches and the ±1σ window) are relaxed for the MC. Per-category rate ratios variation / reference on the common runs are applied to the paper's CV yields; errors from a paired bootstrap over runs. Reads the caches of step 4, writes nothing (its output is the printed log). |

`detvar_xs.py extract` and `summary` give the shifts with the standard cuts and with only the 26-bunch cut relaxed.
Both were studied and are **not** used in the paper.

## Samples

With `P` = `/pnfs/annie/persistent/users/doran`:

- WCSim output: `P/WCSim_genie_physics_list_variations/EMPIRICAL-MODEL/<v>`
- toolchain ntuples: `P/GENIE_CV_physics_list_variation/EMPIRICAL-MODEL/<v>`
- tarballs and the manifest of changed lines: `P/WCSim_genie_physics_list_variations/EMPIRICAL-MODEL/tarballs/`

`<v>` = `QGSP_BIC_HP`, `QGSP_INCLXX_HP`, `rCE_0.95`, `rCE_1.05`. The skims of step 3 can be made again from the
ntuples.

## Before running

- `/workspace/hep/ANNIE/NCQE_XS_analysis_v3` in `detvar_xs.py` (`V3`) is this repository.
- `V10` is the folder of the v1.0 central-value ntuples (the same files as `MC_EMPIRICAL_DIR` in `lib/paths.py`).
- `/workspace/hep/common/hep_provenance.py` is a provenance helper that is not in this repository: it writes the
  `.json` sidecars. Remove its import and the `write_sidecar` calls if you don't have it.
- Outputs go to `results/xs_shift/` next to `detvar_xs.py`. Don't commit them.

## Which versions were run

- `detvar_xs.py`: the variation caches were written by the version of 2026-12-09 (sha256 `3da7ed38…`). This copy
  differs from it only by the added `--relaxed-26` mode and summary printout (checked with `diff`). The `v10` cache and
  the data inputs come from an earlier version (sha256 `89be782b…`) that was not kept.
- `diagnostics/nowindow_2026-12-13.py`: same sha256 as recorded in the provenance sidecar of the log that holds the
  adopted values.
- `gpvm/skim_detvar.sh`, `gpvm/skim_detvar.C`: md5 `0187f617…` and `4557a723…`, the values recorded for the gpvm
  copies when the skims were made.

#!/usr/bin/env python3
"""si_sources.py: where the SI events (GENIE's own S records through the NEUT chain) are, in the format of
compare_cutflow_pooled.source(), so the existing readers and per-file checks can be used for SI unchanged.

  CV runs 0-9     Stage 4 SI x1:  gpvm_outputs/stage4/toolchain_si/toolchain/MC_<run>.root, ndraw 1, keys from the
                  Stage 3a GHEP neutinfo (splice_proto.carrier_of_subset("SI", run))
  CV runs 10-139  SI x40 (run_stage6si.sh + neut_stats_si_empirical.yaml): <stats-dir>/toolchain_si/toolchain/MC_<run>.root,
                  ndraw 40, keys <stats-dir>/keys6si/SI_<run>.txt (dump_keys.C, written by convert_si_one.sh)

install() makes compare_cutflow_pooled.source() answer for the variant "SI" as well; every other variant is passed to
the original function unchanged. This module writes nothing.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_cutflow_pooled as CP  # noqa: E402
import splice_proto as SP  # noqa: E402

SI_STAGE4_NDRAW = 1      # Stage 4 SI production (runs 0-9)
SI_STATS_NDRAW = 40      # run_stage6si.sh NDRAW
_original_source = CP.source


def source_si(r, stats_dir):
    """SI events of CV run r: sample name, ndraw, ntuple path, keys path and a keys reader (CP.source's format)."""
    if r in CP.STAGE4_RUNS:
        return dict(sample="stage4", ndraw=SI_STAGE4_NDRAW, keys_path=SP.GHEP / "SI" / f"gntp.{r}.ghep.root",
                    ntuple=SP.NTUPLES / "toolchain_si" / "toolchain" / f"MC_{r}.root",
                    read_keys=lambda: SP.carrier_of_subset("SI", r))
    keys_path = Path(stats_dir) / "keys6si" / f"SI_{r}.txt"
    return dict(sample="stats", ndraw=SI_STATS_NDRAW, keys_path=keys_path,
                ntuple=Path(stats_dir) / "toolchain_si" / "toolchain" / f"MC_{r}.root",
                read_keys=lambda: CP.read_keys_txt(keys_path))


def _source_with_si(v, r, stats_dir):
    return source_si(r, stats_dir) if v == "SI" else _original_source(v, r, stats_dir)


def install():
    """Route CP.source("SI", ...) to source_si. Callers (ladder_xs.neut_carriers, CP.neut_flow) look CP.source up at
    call time, so this must run before them, in the same process."""
    CP.source = _source_with_si

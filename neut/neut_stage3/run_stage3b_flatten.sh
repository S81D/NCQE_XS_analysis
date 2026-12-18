#!/bin/bash
# run_stage3b_flatten.sh: Stage 3 part B input (../STAGE3_PLAN.md). Flattens the WCSim test outputs of the three
# variants (SI, R3, R2; runs 0-9) and the CV sample's own wcsim_{0..9}.root into plain trees (flatten_wcsim.C), inside
# the wcsim image with the libWCSimRoot.so of the nominal WCSim build (its WCSim binary = the production tarball's).
# Run on the gpvm host, after the WCSim test jobs are done:
#   bash /exp/annie/data/users/doran/neut_stage3/run_stage3b_flatten.sh
# Reads /pnfs and the nominal build; writes out3b/ (flat files, small), logs3b/ and manifest_stage3b.txt here.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${HERE}"
NOM=/exp/annie/app/users/doran/WCSim_SD81_branch/WCSim
IMG=/cvmfs/singularity.opensciencegrid.org/anniesoft/wcsim:latest/
BINDS="-B/pnfs:/pnfs,/cvmfs:/cvmfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"
export HERE NOM RUNS="0 1 2 3 4 5 6 7 8 9"
export SCR=/pnfs/annie/scratch/users/doran/ANNIE_MC_Production
export CVW=/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model/wcsim/pmts

if [[ -n "${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-}" ]]; then
  echo "error: run this on the gpvm host, not inside a container" >&2; exit 1
fi
for f in flatten_wcsim.C load_and_flatten.C; do
  [[ -f "${f}" ]] || { echo "error: ${f} missing (copy it next to this script)" >&2; exit 1; }
done
LIB=$(find "${NOM}/build" -maxdepth 2 -name 'libWCSimRoot.so' | head -1)
[[ -n "${LIB}" ]] || { echo "error: no libWCSimRoot.so under ${NOM}/build" >&2; exit 1; }
export LIB
mkdir -p out3b logs3b
MANIFEST="${HERE}/manifest_stage3b.txt"
{ echo "date: $(date -Is)"; echo "host: $(uname -n)"; echo "lib: ${LIB}"; echo "md5:"
  md5sum "${HERE}/run_stage3b_flatten.sh" flatten_wcsim.C load_and_flatten.C "${LIB}" "${NOM}/build/WCSim"; } > "${MANIFEST}"

singularity exec ${BINDS} ${IMG} bash -s > logs3b/flatten.log 2>&1 <<'EOF'
cd "${NOM}/build" && source sourceme > /dev/null 2>&1
cd "${HERE}"
echo "root: $(root-config --version)"
flat() {   # tag run input
  local out="out3b/wcflat_$1_$2.root"
  rm -f "${out}"
  if [[ ! -f "$3" ]]; then echo "flat $1 $2: INPUT MISSING $3"; return; fi
  root -l -b -q "load_and_flatten.C(\"${LIB}\", \"${HERE}\", \"$3\", \"${out}\", $2)" > "logs3b/flat_$1_$2.log" 2>&1
  echo "flat $1 $2: exit $? | $(grep -a '^flatten ' "logs3b/flat_$1_$2.log" | sed 's/ -> .*//')"
}
for r in ${RUNS}; do
  for v in si r3 r2; do flat "${v}" "${r}" "${SCR}/neut_stage3_${v}_empirical/test/wcsim/wcsim_${r}.root"; done
  flat cv "${r}" "${CVW}/wcsim_${r}.root"
done
EOF
grep -a -E "^(root|flat)" logs3b/flatten.log | tee -a "${MANIFEST}"
nok=$(grep -a -c -E "^flat .*exit 0 \| flatten " logs3b/flatten.log)
echo "flattened: ${nok} of 40" | tee -a "${MANIFEST}"
{ echo "files:"; ls -l out3b; } >> "${MANIFEST}"
echo "Stage 3b flat output: $(du -sh out3b | cut -f1)"
echo "STAGE3B FLATTEN DONE"

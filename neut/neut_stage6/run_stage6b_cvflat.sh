#!/bin/bash
# run_stage6b_cvflat.sh: the GENIE entry of every CV WCSim event, for the Stage 6 splice of the statistics sample
# (../PLAN.md, splice_pooled.py). Flattens the CV sample's own wcsim_<run>.root for runs FIRST..LAST without EXCLUDE
# (default 0-139 without 28; runs 0-9 repeat Stage 3b as a reproducibility check) with Stage 3b's macros, library and
# image (../neut_stage3/run_stage3b_flatten.sh): ../neut_stage3/flatten_wcsim.C via load_and_flatten.C, md5-checked.
# Run on the gpvm host, any time (it reads only the CV sample; nothing is submitted):
#   bash /exp/annie/data/users/doran/neut_stage6/run_stage6b_cvflat.sh
# Reads /pnfs (CV WCSim, ~30 MB per run); writes out6b/ (~0.8 MB per run, ~110 MB), logs6b/, manifest_stage6b.txt here.
# Resumable: a run whose flat file and success line exist is skipped. A run without a CV WCSim file is reported.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${HERE}"
S3DIR=/exp/annie/data/users/doran/neut_stage3
NOM=/exp/annie/app/users/doran/WCSim_SD81_branch/WCSim
IMG=/cvmfs/singularity.opensciencegrid.org/anniesoft/wcsim:latest/
BINDS="-B/pnfs:/pnfs,/cvmfs:/cvmfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"
CVW=/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model/wcsim/pmts
FIRST=${FIRST:-0}
LAST=${LAST:-139}
EXCLUDE=${EXCLUDE-28}                # "-" not ":-": EXCLUDE="" really means none
FLATTEN_MD5=58fa719c66d3950566825d682eb384a3   # flatten_wcsim.C of Stage 3b (manifest_stage3b.txt)
LOADER_MD5=1ecdf6f0281129b7dba49d1fd7c0d982    # load_and_flatten.C of Stage 3b

if [[ -n "${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-}" ]]; then
  echo "error: run this on the gpvm host, not inside a container" >&2; exit 1
fi
[[ "$(md5sum < "${S3DIR}/flatten_wcsim.C" | cut -d' ' -f1)" == "${FLATTEN_MD5}" ]] \
  || { echo "error: ${S3DIR}/flatten_wcsim.C is not the Stage 3b version" >&2; exit 1; }
[[ "$(md5sum < "${S3DIR}/load_and_flatten.C" | cut -d' ' -f1)" == "${LOADER_MD5}" ]] \
  || { echo "error: ${S3DIR}/load_and_flatten.C is not the Stage 3b version" >&2; exit 1; }
LIB=$(find "${NOM}/build" -maxdepth 2 -name 'libWCSimRoot.so' | head -1)
[[ -n "${LIB}" ]] || { echo "error: no libWCSimRoot.so under ${NOM}/build" >&2; exit 1; }
for x in ${EXCLUDE}; do
  [[ "${x}" =~ ^[0-9]+$ ]] || { echo "error: EXCLUDE must be run numbers separated by spaces, got '${EXCLUDE}'" >&2; exit 1; }
done
RUNS=""
for r in $(seq "${FIRST}" "${LAST}"); do
  [[ " ${EXCLUDE} " == *" ${r} "* ]] || RUNS="${RUNS} ${r}"   # padded with spaces so that "28" does not match "128"
done
export HERE S3DIR NOM LIB CVW RUNS
mkdir -p out6b logs6b
MANIFEST="${HERE}/manifest_stage6b.txt"
{ echo "date: $(date -Is)"; echo "host: $(uname -n)"; echo "lib: ${LIB}"
  echo "runs ${FIRST}-${LAST}${EXCLUDE:+ excluding ${EXCLUDE}} ($(echo ${RUNS} | wc -w) runs)"; echo "md5:"
  md5sum "${HERE}/run_stage6b_cvflat.sh" "${S3DIR}/flatten_wcsim.C" "${S3DIR}/load_and_flatten.C" "${LIB}" \
    "${NOM}/build/WCSim"; } >> "${MANIFEST}"

# One container for all runs (as Stage 3b); the heredoc is quoted, so its variables are expanded inside the container.
singularity exec ${BINDS} ${IMG} bash -s >> logs6b/flatten.log 2>&1 <<'EOF'
cd "${NOM}/build" && source sourceme > /dev/null 2>&1
cd "${HERE}"
echo "root: $(root-config --version)"
for r in ${RUNS}; do
  out="out6b/wcflat_cv_${r}.root"
  log="logs6b/flat_cv_${r}.log"
  if [[ -f "${out}" && -f "${log}" ]] && grep -a -q '^flatten ' "${log}"; then echo "flat cv ${r}: done earlier"; continue; fi
  rm -f "${out}"
  in="${CVW}/wcsim_${r}.root"
  if [[ ! -f "${in}" ]]; then echo "flat cv ${r}: INPUT MISSING ${in}"; continue; fi
  root -l -b -q "${S3DIR}/load_and_flatten.C(\"${LIB}\", \"${S3DIR}\", \"${in}\", \"${out}\", ${r})" > "${log}" 2>&1
  echo "flat cv ${r}: exit $? | $(grep -a '^flatten ' "${log}" | sed 's/ -> .*//')"
done
EOF
nruns=$(echo ${RUNS} | wc -w)
nok=0
for r in ${RUNS}; do
  [[ -f "out6b/wcflat_cv_${r}.root" && -f "logs6b/flat_cv_${r}.log" ]] && grep -a -q '^flatten ' "logs6b/flat_cv_${r}.log" \
    && nok=$((nok + 1))
done
grep -a -E "INPUT MISSING|exit [1-9]" logs6b/flatten.log | tee -a "${MANIFEST}"
echo "$(date -Is) flattened: ${nok} of ${nruns} runs" | tee -a "${MANIFEST}"
{ echo "files:"; ls -l out6b; } >> "${MANIFEST}"
echo "Stage 6b output: $(du -sh out6b | cut -f1)"
echo "STAGE6B CVFLAT DONE"

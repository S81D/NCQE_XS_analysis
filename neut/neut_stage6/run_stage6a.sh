#!/bin/bash
# run_stage6a.sh: conversions for the Stage 6 statistics sample (../PLAN.md): the CV sample's runs FIRST..LAST
# (default 10-139) into R3 (NucDeEx) and R2 (o16_deexcitation), rung B, ndraw NDRAW (default 40), seed = run, NPAR
# conversions in parallel (default 4), each in the genie3 image (convert_one.sh). Then copies the GHEP files to
# ${DEST}/<variant>/ghep/ (never overwrites: an existing destination file must have the same md5, else it stops).
# Resumable: a conversion whose log, output and keys are complete is skipped.
# EXCLUDE (default none): runs to leave out, separated by spaces, e.g. EXCLUDE="28". They are not converted, not
# required for completion and not copied, so mcprod skips them too (a run without an input file is skipped).
# Run on the gpvm host (run_stage6_chain.sh calls it):   bash /exp/annie/data/users/doran/neut_stage6/run_stage6a.sh
# Writes out6a/ (~1.4 GB, stays on /exp/annie/data), keys6a/ (small), logs6a/, manifest_stage6a.txt here.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${HERE}"
export HERE S2=/exp/annie/data/users/doran/neut_stage2
export CV=/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model
export BEG=/exp/annie/app/users/doran/BuildEventGenerators
export NDRAW=${NDRAW:-40}
DEST=/pnfs/annie/persistent/users/doran/NEUT_stats
IMG=/cvmfs/singularity.opensciencegrid.org/anniesoft/genie3:latest/
BINDS="-B/pnfs:/pnfs,/cvmfs:/cvmfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"
FIRST=${FIRST:-10}
LAST=${LAST:-139}
NPAR=${NPAR:-4}
EXCLUDE=${EXCLUDE:-}
for x in ${EXCLUDE}; do
  [[ "${x}" =~ ^[0-9]+$ ]] || { echo "error: EXCLUDE must be run numbers separated by spaces, got '${EXCLUDE}'" >&2; exit 1; }
done
RUNS=()                              # FIRST..LAST without the EXCLUDE runs; every loop below uses this list
for r in $(seq "${FIRST}" "${LAST}"); do
  [[ " ${EXCLUDE} " == *" ${r} "* ]] || RUNS+=("${r}")   # padded with spaces so that "28" does not match "128"
done
CONVERTER_MD5=ac97c43d8d42cebb5930ba53ea8d6d9d   # neut_ghep.cxx of Stage 2c run 4 (passed; used in Stages 3-4)

if [[ -n "${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-}" ]]; then
  echo "error: run this on the gpvm host, not inside a container" >&2; exit 1
fi
for f in convert_one.sh dump_keys.C; do
  [[ -f "${f}" ]] || { echo "error: ${f} missing (copy it next to this script)" >&2; exit 1; }
done
[[ -x "${S2}/bin/neut_ghep2c" ]] || { echo "error: ${S2}/bin/neut_ghep2c missing" >&2; exit 1; }
[[ "$(md5sum < "${S2}/neut_ghep.cxx" | cut -d' ' -f1)" == "${CONVERTER_MD5}" ]] \
  || { echo "error: ${S2}/neut_ghep.cxx is not the Stage 2c version" >&2; exit 1; }
mkdir -p out6a/R3 out6a/R2 keys6a logs6a
MANIFEST="${HERE}/manifest_stage6a.txt"
{ echo "date: $(date -Is)"; echo "host: $(uname -n)"; echo "runs ${FIRST}-${LAST}${EXCLUDE:+ excluding ${EXCLUDE}} (${#RUNS[@]} runs), ndraw ${NDRAW}, parallel ${NPAR}"
  echo "md5:"; md5sum "${HERE}/run_stage6a.sh" convert_one.sh dump_keys.C "${S2}/neut_ghep.cxx" "${S2}/bin/neut_ghep2c" \
    "${S2}/annie_v07.gdml" "${S2}/card_2c_R3_nucdeex.toml" "${S2}/card_2c_R2_o16deex.toml"; } >> "${MANIFEST}"

done_ok() {   # variant run: complete from an earlier pass?
  local log="logs6a/convert_$1_$2.log"
  [[ -f "out6a/$1/gntp.$2.ghep.root" && -f "keys6a/$1_$2.txt" && -f "${log}" ]] && grep -a -q '^dump_keys: ' "${log}"
}
todo=()
for r in "${RUNS[@]}"; do
  for v in R3 R2; do
    if done_ok "${v}" "${r}"; then echo "skip ${v} ${r} (done earlier)"; else todo+=("${v} ${r}"); fi
  done
done
echo "$(date -Is) conversions to run: ${#todo[@]} (parallel ${NPAR})" | tee -a "${MANIFEST}"
printf '%s\n' "${todo[@]}" | xargs -r -P "${NPAR}" -L 1 \
  singularity exec ${BINDS} ${IMG} bash "${HERE}/convert_one.sh" | tee -a logs6a/convert_summary.txt
nbad=0
for r in "${RUNS[@]}"; do
  for v in R3 R2; do done_ok "${v}" "${r}" || { echo "missing or failed: ${v} ${r}"; nbad=$((nbad + 1)); }
  done
done
echo "$(date -Is) conversions complete: $(( 2 * ${#RUNS[@]} - nbad )) of $(( 2 * ${#RUNS[@]} ))" | tee -a "${MANIFEST}"
[[ ${nbad} == 0 ]] || { echo "STAGE6A INCOMPLETE: nothing copied to dCache"; exit 1; }

# copy to dCache, never overwriting
for v in R3 R2; do
  mkdir -p "${DEST}/${v}/ghep"
  for r in "${RUNS[@]}"; do
    src="out6a/${v}/gntp.${r}.ghep.root"
    dst="${DEST}/${v}/ghep/gntp.${r}.ghep.root"
    m_src=$(md5sum < "${src}" | cut -d' ' -f1)
    if [[ -e "${dst}" ]]; then
      [[ "$(md5sum < "${dst}" | cut -d' ' -f1)" == "${m_src}" ]] || { echo "error: ${dst} exists and differs" >&2; exit 1; }
    else
      cp "${src}" "${dst}" || { echo "error: copy to ${dst} failed" >&2; exit 1; }
      [[ "$(md5sum < "${dst}" | cut -d' ' -f1)" == "${m_src}" ]] || { echo "error: ${dst} md5 differs after copy" >&2; exit 1; }
    fi
    echo "${m_src}  ${dst}" >> "${MANIFEST}"
  done
done
echo "$(date -Is) copied: $(ls ${DEST}/R3/ghep | wc -l) R3 and $(ls ${DEST}/R2/ghep | wc -l) R2 files in ${DEST}" | tee -a "${MANIFEST}"
echo "Stage 6a output: $(du -sh out6a keys6a | tr '\n' ' ')"
echo "STAGE6A DONE"

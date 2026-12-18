#!/bin/bash
# run_stage3a.sh: Stage 3a of ../STAGE3_PLAN.md. Converts the CV (Empirical) GENIE sample's runs 0-9 into the three
# Stage 3 variants with the Stage 2c converter, and copies them to dCache for the grid tests (3b):
#   SI  subset-identity: GENIE's own records of the rung-B set (control)
#   R3  NEUT NC elastic + NucDeEx           (card_2c_R3_nucdeex.toml), ndraw 10, seed = run
#   R2  NEUT NC elastic + o16_deexcitation  (card_2c_R2_o16deex.toml), ndraw 10, seed = run
# Also copies the CV sample's annie_tank_flux.{0..9}.root here, for the exact SI comparison.
# Run on the gpvm host (it calls singularity):
#   bash /exp/annie/data/users/doran/neut_stage3/run_stage3a.sh
# Reads /pnfs, /cvmfs and ../neut_stage2 (binary, cards). Writes out3a/, logs3a/ and manifest_stage3a.txt here
# (a few MB), and about 6 MB to ${DEST}. Stops if any ${DEST} file already exists.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${HERE}"
S2=/exp/annie/data/users/doran/neut_stage2
CV=/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model
DEST=/pnfs/annie/persistent/users/doran/NEUT_stage3
IMG=/cvmfs/singularity.opensciencegrid.org/anniesoft/genie3:latest/
BINDS="-B/pnfs:/pnfs,/cvmfs:/cvmfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"
CONVERTER_MD5=ac97c43d8d42cebb5930ba53ea8d6d9d   # neut_ghep.cxx of Stage 2c run 4 (passed)
export S2 CV HERE RUNS="0 1 2 3 4 5 6 7 8 9" NDRAW=10
export BEG=/exp/annie/app/users/doran/BuildEventGenerators

if [[ -n "${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-}" ]]; then
  echo "error: run this on the gpvm host, not inside a container" >&2; exit 1
fi
[[ -x "${S2}/bin/neut_ghep2c" ]] || { echo "error: ${S2}/bin/neut_ghep2c missing" >&2; exit 1; }
[[ "$(md5sum < "${S2}/neut_ghep.cxx" | cut -d' ' -f1)" == "${CONVERTER_MD5}" ]] \
  || { echo "error: ${S2}/neut_ghep.cxx is not the Stage 2c version (md5 ${CONVERTER_MD5})" >&2; exit 1; }
for v in SI R3 R2; do
  for r in ${RUNS}; do
    [[ -e "${DEST}/${v}/ghep/gntp.${r}.ghep.root" ]] && { echo "error: ${DEST}/${v}/ghep/gntp.${r}.ghep.root exists" >&2; exit 1; }
  done
done
mkdir -p out3a/{SI,R3,R2} out3a/cv_tankflux logs3a
MANIFEST="${HERE}/manifest_stage3a.txt"
{ echo "date: $(date -Is)"; echo "host: $(uname -n)"; echo "md5:"
  md5sum "${HERE}/run_stage3a.sh" "${S2}/neut_ghep.cxx" "${S2}/bin/neut_ghep2c" "${S2}/annie_v07.gdml" \
         "${S2}/card_2c_R3_nucdeex.toml" "${S2}/card_2c_R2_o16deex.toml"; } > "${MANIFEST}"

singularity exec ${BINDS} ${IMG} bash -s > logs3a/run.log 2>&1 <<'EOF'
source /Genie/GENIE-v3-master/annie/Setup_GENIE.sh
source "${BEG}/neut/build/Linux/bin/setup.NEUT.sh"
export LD_LIBRARY_PATH="${BEG}/neut/build/Linux/lib:$(root-config --libdir):${LD_LIBRARY_PATH}"
cd "${HERE}"
convert() {   # variant run extra-arguments...
  local v=$1 r=$2; shift 2
  local OUT=out3a/${v}/gntp.${r}.ghep.root LOG=logs3a/convert_${v}_${r}.log
  rm -f "${OUT}" "${OUT}".*
  "${S2}/bin/neut_ghep2c" --rung B --in "${CV}/genie/ghep/gntp.${r}.ghep.root" --out "${OUT}" \
    --gdml "${S2}/annie_v07.gdml" "$@" > "${LOG}" 2>&1
  local rc=$?
  echo "convert ${v} ${r}: exit ${rc} | $(grep -a '^neut_ghep: \(neut\|subset\)' "${LOG}" | sed 's/ -> .*//')"
  if [[ ${rc} != 0 ]]; then grep -a -v '^\s*$' "${LOG}" | tail -5 | sed 's/^/convert-error: /'; return; fi
  gntpc -i "${OUT}" -f gst -o "out3a/${v}/gntp.${r}.gst.root" > "logs3a/gntpc_${v}_${r}.log" 2>&1
  echo "gntpc ${v} ${r}: exit $?"
}
for r in ${RUNS}; do
  convert SI "${r}" --mode subset-identity
  convert R3 "${r}" --mode neut --card "${S2}/card_2c_R3_nucdeex.toml" --seed "${r}" --ndraw "${NDRAW}"
  convert R2 "${r}" --mode neut --card "${S2}/card_2c_R2_o16deex.toml" --seed "${r}" --ndraw "${NDRAW}"
done
EOF
grep -a -E "^(convert|gntpc)" logs3a/run.log | tee -a "${MANIFEST}"
nfail=$(grep -a -c -E "^(convert|gntpc) .*exit [^0]" logs3a/run.log)
nok=$(grep -a -c -E "^convert .*exit 0 \| neut_ghep" logs3a/run.log)
echo "conversions ok: ${nok} of 30, failures: ${nfail}" | tee -a "${MANIFEST}"
for r in ${RUNS}; do cp "${CV}/anniedirt/annie/annie_tank_flux.${r}.root" out3a/cv_tankflux/; done
if [[ "${nok}" == 30 && "${nfail}" == 0 ]]; then
  for v in SI R3 R2; do
    mkdir -p "${DEST}/${v}/ghep"
    cp out3a/${v}/gntp.*.ghep.root "${DEST}/${v}/ghep/"
  done
  { echo "copied to ${DEST}:"; md5sum ${DEST}/*/ghep/gntp.*.ghep.root; } >> "${MANIFEST}"
  echo "copied: $(ls ${DEST}/*/ghep/gntp.*.ghep.root | wc -l) files to ${DEST}"
else
  echo "NOT copied to dCache (conversions incomplete)"
fi
{ echo "files:"; ls -lR out3a; } >> "${MANIFEST}"
echo "Stage 3a output: $(du -sh out3a logs3a | tr '\n' ' ')"
echo "STAGE3A DONE"

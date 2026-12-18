#!/bin/bash
# run_stage6si.sh: conversions for the chain-parity control SI x 40 (../PLAN.md, 2026-12-08). GENIE's own records of the
# rung-B set S (GENIE NC QE on 16O in tank water) of the CV sample's runs FIRST..LAST (default 10-139, minus EXCLUDE,
# default "28"), each written NDRAW times (default 40, as R3/R2), so the NEUT chain (anniedirt, WCSim, toolchain) sees
# exactly the events it saw for R3/R2 but with GENIE's final states. SI vs production = the chain; R3 vs SI = NEUT.
#   1. build    neut_ghep_si.cxx (= the Stage 2c converter + ndraw copies in subset-identity mode) with Stage 2c's
#               Makefile in the genie3 image -> bin6si/neut_ghep_si (skipped when the binary was built from the same
#               source md5). The Stage 2c source and binary in ${S2} are not touched.
#   2. selftest on run SELFTEST_RUN (default FIRST): the Stage 2c binary and the new one with --ndraw 1 write the same
#               subset (same keys), the --ndraw NDRAW output is byte-identical to the carrier entry by entry (compare),
#               the shifted mapping must fail (negative test), and check_si_info.C passes. Any failure stops here.
#   3. convert  every run, NPAR in parallel (convert_si_one.sh in the genie3 image: convert, compare, keys, check);
#               resumable: a run whose log has all four OK lines is skipped
#   4. copy     to ${DEST}, never overwriting (an existing file must have the same md5, else it stops)
# Run on the gpvm host (run_stage6si_chain.sh calls it):   bash /exp/annie/data/users/doran/neut_stage6/run_stage6si.sh
# Writes out6si/ (~0.1 GB), keys6si/, logs6si/, selftest6si/, build6si/, bin6si/ and manifest_stage6si.txt here.
# Paths can be overridden from the environment (used by the local mock test only).
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${HERE}"
export HERE
export S2=${S2:-/exp/annie/data/users/doran/neut_stage2}
export CV=${CV:-/pnfs/annie/persistent/users/doran/GENIE-016-empirical-model}
export BEG=${BEG:-/exp/annie/app/users/doran/BuildEventGenerators}
export SETUP_GENIE=${SETUP_GENIE:-/Genie/GENIE-v3-master/annie/Setup_GENIE.sh}
export GENIE_HDR=${GENIE_HDR-/Genie/GENIE-v3-master/install/include/GENIE}
export NDRAW=${NDRAW:-40}
DEST=${DEST:-/pnfs/annie/persistent/users/doran/NEUT_stats/SI/ghep}
IMG=${IMG:-/cvmfs/singularity.opensciencegrid.org/anniesoft/genie3:latest/}
BINDS="-B/pnfs:/pnfs,/cvmfs:/cvmfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"
FIRST=${FIRST:-10}
LAST=${LAST:-139}
EXCLUDE=${EXCLUDE-28}
NPAR=${NPAR:-4}
SI_SOURCE_MD5=371b11fa6c24c8762fc27db346eff1d1     # neut_ghep_si.cxx, tested locally 2026-12-08 (../PLAN.md)
STAGE2C_SOURCE_MD5=ac97c43d8d42cebb5930ba53ea8d6d9d  # ${S2}/neut_ghep.cxx = the R3/R2 converter (selftest reference)
MAKEFILE_MD5=cdb8d1d3e22ce260d0e7a6a485e25b9c        # ${S2}/Makefile.neut_ghep2c (Stage 2c run 3 onwards)
GDML_MD5=de58dad979cb517df8efa15bb4b8a636

for x in ${EXCLUDE}; do
  [[ "${x}" =~ ^[0-9]+$ ]] || { echo "error: EXCLUDE must be run numbers separated by spaces, got '${EXCLUDE}'" >&2; exit 1; }
done
RUNS=()                              # FIRST..LAST without the EXCLUDE runs; every loop below uses this list
for r in $(seq "${FIRST}" "${LAST}"); do
  [[ " ${EXCLUDE} " == *" ${r} "* ]] || RUNS+=("${r}")   # padded with spaces so that "28" does not match "128"
done
export SELFTEST_RUN=${SELFTEST_RUN:-${RUNS[0]}}

if [[ -n "${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-}" ]]; then
  echo "error: run this on the gpvm host, not inside a container" >&2; exit 1
fi
for f in neut_ghep_si.cxx convert_si_one.sh dump_keys.C check_si_info.C; do
  [[ -f "${f}" ]] || { echo "error: ${f} missing (copy it next to this script)" >&2; exit 1; }
done
md5of() { md5sum < "$1" | cut -d' ' -f1; }
[[ "$(md5of neut_ghep_si.cxx)" == "${SI_SOURCE_MD5}" ]] || { echo "error: neut_ghep_si.cxx md5 is not ${SI_SOURCE_MD5}" >&2; exit 1; }
[[ "$(md5of "${S2}/neut_ghep.cxx")" == "${STAGE2C_SOURCE_MD5}" ]] || { echo "error: ${S2}/neut_ghep.cxx is not the Stage 2c version" >&2; exit 1; }
[[ "$(md5of "${S2}/Makefile.neut_ghep2c")" == "${MAKEFILE_MD5}" ]] || { echo "error: ${S2}/Makefile.neut_ghep2c md5 is not ${MAKEFILE_MD5}" >&2; exit 1; }
[[ "$(md5of "${S2}/annie_v07.gdml")" == "${GDML_MD5}" ]] || { echo "error: ${S2}/annie_v07.gdml md5 is not ${GDML_MD5}" >&2; exit 1; }
[[ -x "${S2}/bin/neut_ghep2c" ]] || { echo "error: ${S2}/bin/neut_ghep2c missing (selftest reference)" >&2; exit 1; }
mkdir -p out6si keys6si logs6si selftest6si build6si bin6si
MANIFEST="${HERE}/manifest_stage6si.txt"
{ echo "date: $(date -Is)"; echo "host: $(uname -n)"
  echo "runs ${FIRST}-${LAST}${EXCLUDE:+ excluding ${EXCLUDE}} (${#RUNS[@]} runs), ndraw ${NDRAW}, parallel ${NPAR}, selftest run ${SELFTEST_RUN}"
  echo "md5:"; md5sum "${HERE}/run_stage6si.sh" neut_ghep_si.cxx convert_si_one.sh dump_keys.C check_si_info.C \
    "${S2}/neut_ghep.cxx" "${S2}/Makefile.neut_ghep2c" "${S2}/annie_v07.gdml" "${S2}/bin/neut_ghep2c"; } >> "${MANIFEST}"
say() { echo "$(date -Is) $*" | tee -a "${MANIFEST}"; }

# ---- 1. build (skipped if bin6si/neut_ghep_si was built from this source)
if [[ -x bin6si/neut_ghep_si && "$(cat bin6si/neut_ghep_si.source_md5 2>/dev/null)" == "${SI_SOURCE_MD5}" ]]; then
  say "build: bin6si/neut_ghep_si already built from ${SI_SOURCE_MD5}, skipped"
else
  rm -f bin6si/neut_ghep_si bin6si/neut_ghep_si.source_md5 build6si/neut_ghep build6si/neut_ghep.o
  cp neut_ghep_si.cxx build6si/neut_ghep.cxx            # the Makefile builds neut_ghep.cxx
  cp "${S2}/Makefile.neut_ghep2c" build6si/
  singularity exec ${BINDS} ${IMG} bash -s > logs6si/build.log 2>&1 <<'EOF'
source "${SETUP_GENIE}"
source "${BEG}/neut/build/Linux/bin/setup.NEUT.sh"
export LD_LIBRARY_PATH="${BEG}/neut/build/Linux/lib:$(root-config --libdir):${LD_LIBRARY_PATH}"
cd "${HERE}/build6si"
make -f Makefile.neut_ghep2c GENIE_HEADER_DIR="${GENIE_HDR}" print
make -f Makefile.neut_ghep2c GENIE_HEADER_DIR="${GENIE_HDR}" && echo "BUILD OK"
EOF
  if grep -a -q '^BUILD OK' logs6si/build.log && [[ -x build6si/neut_ghep ]]; then
    cp build6si/neut_ghep bin6si/neut_ghep_si && echo "${SI_SOURCE_MD5}" > bin6si/neut_ghep_si.source_md5
    say "build: ok, $(grep -a -c -i 'warning' logs6si/build.log) warning lines, $(grep -a '^GENIE_SC_COHERENT_PION=' logs6si/build.log)"
  else
    say "build: FAILED (logs6si/build.log)"; grep -a -i 'error' logs6si/build.log | head -20; exit 1
  fi
fi

# ---- 2. selftest on one run
singularity exec ${BINDS} ${IMG} bash -s > logs6si/selftest.log 2>&1 <<'EOF'
source "${SETUP_GENIE}"
source "${BEG}/neut/build/Linux/bin/setup.NEUT.sh"
export LD_LIBRARY_PATH="${BEG}/neut/build/Linux/lib:$(root-config --libdir):${LD_LIBRARY_PATH}"
cd "${HERE}"
in="${CV}/genie/ghep/gntp.${SELFTEST_RUN}.ghep.root"
st=selftest6si
rm -f ${st}/*.root ${st}/*.root.* ${st}/*.txt
common=(--mode subset-identity --rung B --in "${in}" --gdml "${S2}/annie_v07.gdml" --run "${SELFTEST_RUN}")
"${S2}/bin/neut_ghep2c" "${common[@]}" --out ${st}/ref.root > ${st}/ref.log 2>&1;              echo "selftest-step ref convert: $?"
bin6si/neut_ghep_si "${common[@]}" --out ${st}/n1.root > ${st}/n1.log 2>&1;                    echo "selftest-step n1 convert: $?"
bin6si/neut_ghep_si "${common[@]}" --ndraw "${NDRAW}" --out ${st}/nN.root > ${st}/nN.log 2>&1; echo "selftest-step nN convert: $?"
for f in ref n1 nN; do
  bin6si/neut_ghep_si --mode compare --in "${in}" --out ${st}/${f}.root > ${st}/compare_${f}.log 2>&1
  echo "selftest-step ${f} compare: $? | $(grep -a '^compare: [0-9]' ${st}/compare_${f}.log)"
done
bin6si/neut_ghep_si --mode compare --in "${in}" --out ${st}/nN.root --map-offset 1 > ${st}/compare_negative.log 2>&1
echo "selftest-negative shifted compare: $? (must be 2)"
for f in ref n1 nN; do root -l -b -q "dump_keys.C(\"${st}/${f}.root\", \"${st}/keys_${f}.txt\")" > /dev/null 2>&1; done
cmp -s ${st}/keys_ref.txt ${st}/keys_n1.txt; echo "selftest-step keys ref vs n1: $?"
root -l -b -q "check_si_info.C(\"${st}/n1.root\", 1)" 2>&1 | grep -a '^check_si_info'; echo "selftest-step n1 check_si_info: ${PIPESTATUS[0]}"
root -l -b -q "check_si_info.C(\"${st}/nN.root\", ${NDRAW})" 2>&1 | grep -a '^check_si_info'; echo "selftest-step nN check_si_info: ${PIPESTATUS[0]}"
echo "selftest summary: $(grep -a '^neut_ghep: subset' ${st}/nN.log | sed 's/ -> .*//')"
EOF
grep -a -E '^(selftest|check_si_info)' logs6si/selftest.log | tee -a "${MANIFEST}"
nstep=$(grep -a -c '^selftest-step ' logs6si/selftest.log)
nbadstep=$(grep -a '^selftest-step ' logs6si/selftest.log | grep -a -v -c -E '^selftest-step [^:]*: 0( |$)')
grep -a -q '^selftest-negative shifted compare: 2 ' logs6si/selftest.log && negok=1 || negok=0
if [[ ${nstep} != 9 || ${nbadstep} != 0 || ${negok} != 1 ]]; then
  say "SELFTEST FAILED (${nstep} steps, ${nbadstep} failed, negative test ok ${negok}): nothing converted (logs6si/selftest.log)"
  exit 1
fi
say "selftest: PASSED on run ${SELFTEST_RUN} (9 steps + negative test)"

# ---- 3. conversions
done_ok() {   # run: complete from an earlier pass?
  local log="logs6si/convert_SI_$1.log"
  [[ -f "out6si/gntp.$1.ghep.root" && -f "keys6si/SI_$1.txt" && -f "${log}" ]] \
    && grep -a -q '^dump_keys: ' "${log}" && grep -a -q -- '-> IDENTICAL' "${log}" && grep -a -q '^check_si_info: OK' "${log}"
}
todo=()
for r in "${RUNS[@]}"; do
  if done_ok "${r}"; then echo "skip SI ${r} (done earlier)"; else todo+=("${r}"); fi
done
say "conversions to run: ${#todo[@]} (parallel ${NPAR})"
printf '%s\n' "${todo[@]}" | xargs -r -P "${NPAR}" -L 1 \
  singularity exec ${BINDS} ${IMG} bash "${HERE}/convert_si_one.sh" | tee -a logs6si/convert_summary.txt
nbad=0
for r in "${RUNS[@]}"; do done_ok "${r}" || { echo "missing or failed: SI ${r}"; nbad=$((nbad + 1)); }; done
say "conversions complete: $(( ${#RUNS[@]} - nbad )) of ${#RUNS[@]}"
[[ ${nbad} == 0 ]] || { say "STAGE6SI INCOMPLETE: nothing copied to dCache"; exit 1; }

# ---- 4. copy to dCache, never overwriting
mkdir -p "${DEST}"
for r in "${RUNS[@]}"; do
  src="out6si/gntp.${r}.ghep.root"
  dst="${DEST}/gntp.${r}.ghep.root"
  m_src=$(md5of "${src}")
  if [[ -e "${dst}" ]]; then
    [[ "$(md5of "${dst}")" == "${m_src}" ]] || { say "error: ${dst} exists and differs"; exit 1; }
  else
    cp "${src}" "${dst}" || { say "error: copy to ${dst} failed"; exit 1; }
    [[ "$(md5of "${dst}")" == "${m_src}" ]] || { say "error: ${dst} md5 differs after copy"; exit 1; }
  fi
  echo "${m_src}  ${dst}" >> "${MANIFEST}"
done
say "copied: $(ls "${DEST}" | grep -c '^gntp\.[0-9]*\.ghep\.root$') SI files in ${DEST}"
echo "Stage 6si output: $(du -sh out6si keys6si | tr '\n' ' ')"
echo "STAGE6SI DONE"

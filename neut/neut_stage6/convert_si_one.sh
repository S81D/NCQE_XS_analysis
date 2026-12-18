#!/bin/bash
# convert_si_one.sh RUN: one SI x NDRAW conversion, run INSIDE the genie3 image by run_stage6si.sh.
# GENIE's own records of the CV sample's run RUN, rung-B set S, each written NDRAW times (neut_ghep_si, subset-identity),
# then three checks, all required:
#   compare        every output entry byte-identical to its carrier entry (neut_ghep --mode compare -> IDENTICAL)
#   dump_keys      splice keys "subset_entry genie_entry" -> keys6si/SI_<run>.txt
#   check_si_info  neutinfo bookkeeping: blocks of NDRAW copies, draw 0..NDRAW-1, weight 1/NDRAW (check_si_info.C)
# Environment from run_stage6si.sh: HERE S2 CV NDRAW BEG SETUP_GENIE.
r=$1
source "${SETUP_GENIE}" > /dev/null 2>&1
source "${BEG}/neut/build/Linux/bin/setup.NEUT.sh" > /dev/null 2>&1
export LD_LIBRARY_PATH="${BEG}/neut/build/Linux/lib:$(root-config --libdir):${LD_LIBRARY_PATH}"
cd "${HERE}" || exit 2
in="${CV}/genie/ghep/gntp.${r}.ghep.root"
out="out6si/gntp.${r}.ghep.root"
keys="keys6si/SI_${r}.txt"
log="logs6si/convert_SI_${r}.log"
rm -f "${out}" "${out}".* "${keys}"
"${HERE}/bin6si/neut_ghep_si" --mode subset-identity --rung B --in "${in}" --out "${out}" --gdml "${S2}/annie_v07.gdml" \
  --run "${r}" --ndraw "${NDRAW}" > "${log}" 2>&1
rc=$?
if [[ ${rc} == 0 ]]; then
  "${HERE}/bin6si/neut_ghep_si" --mode compare --in "${in}" --out "${out}" >> "${log}" 2>&1 || rc=6
fi
if [[ ${rc} == 0 ]]; then
  root -l -b -q "dump_keys.C(\"${out}\", \"${keys}\")" >> "${log}" 2>&1 || rc=5
fi
if [[ ${rc} == 0 ]]; then
  root -l -b -q "check_si_info.C(\"${out}\", ${NDRAW})" >> "${log}" 2>&1 || rc=7
fi
echo "convert SI ${r}: exit ${rc} | $(grep -a '^neut_ghep: subset' "${log}" | sed 's/ -> .*//') | $(grep -a '^compare: [0-9]' "${log}" | sed 's/.*-> //') | keys $( [[ -f ${keys} ]] && echo $(( $(wc -l < "${keys}") - 1 )) || echo none) | $(grep -a -o '^check_si_info: [A-Z]*' "${log}" | tail -1)"
exit ${rc}

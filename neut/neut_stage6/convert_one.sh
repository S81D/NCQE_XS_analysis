#!/bin/bash
# convert_one.sh VARIANT RUN: one Stage 6 conversion, run INSIDE the genie3 image by run_stage6a.sh.
# Converts the CV sample's run RUN (rung B, NEUT NC elastic, ndraw $NDRAW, seed = RUN) with the Stage 2c binary and
# card of VARIANT (R3 NucDeEx, R2 o16_deexcitation), then writes the splice keys (subset entry -> GENIE entry).
# Environment from run_stage6a.sh: HERE S2 CV NDRAW BEG.
v=$1
r=$2
case "${v}" in
  R3) card="${S2}/card_2c_R3_nucdeex.toml" ;;
  R2) card="${S2}/card_2c_R2_o16deex.toml" ;;
  *) echo "convert ${v} ${r}: unknown variant"; exit 2 ;;
esac
source /Genie/GENIE-v3-master/annie/Setup_GENIE.sh > /dev/null 2>&1
source "${BEG}/neut/build/Linux/bin/setup.NEUT.sh" > /dev/null 2>&1
export LD_LIBRARY_PATH="${BEG}/neut/build/Linux/lib:$(root-config --libdir):${LD_LIBRARY_PATH}"
cd "${HERE}" || exit 2
out="out6a/${v}/gntp.${r}.ghep.root"
keys="keys6a/${v}_${r}.txt"
log="logs6a/convert_${v}_${r}.log"
rm -f "${out}" "${out}".* "${keys}"
"${S2}/bin/neut_ghep2c" --mode neut --rung B --in "${CV}/genie/ghep/gntp.${r}.ghep.root" --out "${out}" \
  --gdml "${S2}/annie_v07.gdml" --card "${card}" --seed "${r}" --ndraw "${NDRAW}" > "${log}" 2>&1
rc=$?
if [[ ${rc} == 0 ]]; then
  root -l -b -q "dump_keys.C(\"${out}\", \"${keys}\")" >> "${log}" 2>&1 || rc=5
fi
echo "convert ${v} ${r}: exit ${rc} | $(grep -a '^neut_ghep: neut' "${log}" | sed 's/ -> .*//') | keys $( [[ -f ${keys} ]] && echo $(( $(wc -l < "${keys}") - 1 )) || echo none)"
exit ${rc}

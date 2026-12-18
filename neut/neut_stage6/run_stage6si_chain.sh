#!/bin/bash
# run_stage6si_chain.sh: driver for the chain-parity control SI x 40 (../PLAN.md, 2026-12-08); a copy of
# run_stage6_chain.sh (R3/R2) for the one variant si:
#   1. conversions (run_stage6si.sh: build, selftest, 129 conversions with checks, copy to dCache; resumable)
#   2. for each grid stage in order (anniedirt, wcsim, toolchain):
#        ./mcprod submit productions/neut_stats_si_empirical.yaml <stage> --ignore-gate --yes   (129 jobs; run 28 has
#        no input file and is skipped by mcprod)
#        wait until no si job is in the queue (mcprod status, every POLL s; stops after MAXWAIT s)
#        fewer than MIN_DONE of 129 runs done -> ONE recovery campaign (--missing); still short -> stop
#   STOP_AFTER = conversion | anniedirt (default) | wcsim | toolchain: last step to do.
# Run on the gpvm host in screen, after kinit and htgettoken -a htvaultprod.fnal.gov -i annie:
#   STOP_AFTER=toolchain bash /exp/annie/data/users/doran/neut_stage6/run_stage6si_chain.sh
# Everything it does is logged with timestamps in logs6si/chain.log.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MCPROD=/exp/annie/app/users/doran/ANNIE_MC_Production
STOP_AFTER=${STOP_AFTER:-anniedirt}
POLL=${POLL:-600}
MAXWAIT=${MAXWAIT:-36000}
MIN_DONE=${MIN_DONE:-123}          # 95 % of 129 (mcprod's complete_fraction)
VARIANTS="si"
mkdir -p "${HERE}/logs6si"
LOG="${HERE}/logs6si/chain.log"
say() { echo "$(date -Is) $*" | tee -a "${LOG}"; }

case "${STOP_AFTER}" in conversion|anniedirt|wcsim|toolchain) ;; *) echo "STOP_AFTER: conversion|anniedirt|wcsim|toolchain" >&2; exit 1 ;; esac
for v in ${VARIANTS}; do
  [[ -f "${MCPROD}/productions/neut_stats_${v}_empirical.yaml" ]] || { say "error: productions/neut_stats_${v}_empirical.yaml missing"; exit 1; }
done
say "chain start: STOP_AFTER=${STOP_AFTER}, poll ${POLL} s, max wait ${MAXWAIT} s per stage, min done ${MIN_DONE}/129"

say "conversions: run_stage6si.sh (progress in ${HERE}/logs6si/convert_summary.txt)"
bash "${HERE}/run_stage6si.sh" >> "${LOG}" 2>&1
rc=$?
grep -a -E "build: |selftest: |SELFTEST|conversions (to run|complete)| copied: |INCOMPLETE|error" "${LOG}" | tail -6
(( rc == 0 )) || { say "conversions incomplete (exit ${rc}): chain stopped (rerun: finished conversions are skipped)"; exit 1; }
[[ "${STOP_AFTER}" == conversion ]] && { say "stopped after conversions (STOP_AFTER)"; exit 0; }

cd "${MCPROD}" || exit 1
status_of() {   # variant stage -> "done queued" (queued -1 if jobsub_q could not be read)
  ./mcprod status "productions/neut_stats_$1_empirical.yaml" "$2" 2>&1 | tee -a "${LOG}" \
    | awk '/^ *done:/ {d=$2} /^ *in queue:/ {q=$3} END {print (d==""?0:d), (q==""?-1:q)}'
}
submit() {      # variant stage [extra flags]
  say "submit $1 $2 ${3:-}"    # ${3:-}: the third argument is optional, and set -u stops the script on a bare $3
  ./mcprod submit "productions/neut_stats_$1_empirical.yaml" "$2" --ignore-gate --yes ${3:-} >> "${LOG}" 2>&1
}
wait_stage() {  # stage: until no variant has queued jobs
  local start=$(date +%s)
  while true; do
    sleep "${POLL}"
    local busy=0 line=""
    for v in ${VARIANTS}; do
      read -r d q < <(status_of "${v}" "$1")
      line="${line} ${v}: done ${d}, queued ${q};"
      [[ "${q}" != 0 ]] && busy=1
    done
    say "wait $1:${line}"
    [[ ${busy} == 0 ]] && return 0
    (( $(date +%s) - start > MAXWAIT )) && { say "wait $1: more than ${MAXWAIT} s, stopping"; return 1; }
  done
}

for stage in anniedirt wcsim toolchain; do
  for v in ${VARIANTS}; do
    submit "${v}" "${stage}" || { say "submit ${v} ${stage} failed: chain stopped"; exit 1; }
  done
  wait_stage "${stage}" || exit 1
  recovered=0
  for v in ${VARIANTS}; do
    read -r d q < <(status_of "${v}" "${stage}")
    if (( d < MIN_DONE )); then
      say "${v} ${stage}: ${d}/129 done, one recovery campaign"
      submit "${v}" "${stage}" --missing || { say "recovery submit failed: chain stopped"; exit 1; }
      recovered=1
    fi
  done
  (( recovered )) && { wait_stage "${stage}" || exit 1; }
  for v in ${VARIANTS}; do
    read -r d q < <(status_of "${v}" "${stage}")
    (( d >= MIN_DONE )) || { say "${v} ${stage}: only ${d}/129 after recovery: chain stopped"; exit 1; }
    say "${v} ${stage}: ${d}/129 done"
  done
  [[ "${stage}" == "${STOP_AFTER}" ]] && { say "stopped after ${stage} (STOP_AFTER)"; exit 0; }
done
say "CHAIN DONE: anniedirt, wcsim and toolchain complete for si"

#!/bin/bash
# copy_neut_to_persistent.sh: copy every grid stage of the NEUT samples (anniedirt, WCSim, toolchain; root files, logs and
# manifests) from dCache scratch to persistent, next to the GHEP files that are already there:
#   neut_stats_<v>_empirical/<stage>        (runs 10-139, ndraw 40) -> NEUT_stats/<V>/<stage>
#   neut_stage3_<v>_empirical/test/<stage>  (runs 0-9, ndraw 10)    -> NEUT_stage3/<V>/<stage>
#   neut_stage4_<v>_empirical/test/toolchain (runs 0-9)             -> NEUT_stage3/<V>/toolchain
# <v> = r2 (base NEUT), r3 (NEUT + NucDeEx), si (GENIE parity control).
#
#   bash copy_neut_to_persistent.sh         dry run: file counts and sizes only, copies nothing
#   bash copy_neut_to_persistent.sh --go    copy
#
# Never overwrites and never deletes. A rerun skips files already copied (same size). Each new copy is md5-checked. Files
# that dCache lists but cannot serve (locality not ONLINE) are skipped and reported, because reading them would hang.
set -uo pipefail

S=${S:-/pnfs/annie/scratch/users/doran/ANNIE_MC_Production}
P=${P:-/pnfs/annie/persistent/users/doran}
LOG=${LOG:-/exp/annie/data/users/doran/neut_stage6/copy_to_persistent.log}
PARALLEL=${PARALLEL:-4}
LIMIT=${LIMIT:-600}                       # seconds allowed for one read or copy

size_of() { stat -c %s "$1" 2>/dev/null; }
md5_of() { timeout -k 5 "${LIMIT}" md5sum "$1" 2>/dev/null | cut -d' ' -f1; }

copy_one() {                              # prints one line: STATUS source
  local src=$1 dst=$2/${1##*/} loc m_src
  if [[ -e "${dst}" ]]; then
    if [[ "$(size_of "${src}")" == "$(size_of "${dst}")" ]]; then echo "HAVE ${src}"; else echo "DIFFERS ${src} (left alone: ${dst})"; fi
    return
  fi
  loc=$(timeout -k 5 60 cat "${src%/*}/.(get)(${src##*/})(locality)" 2>/dev/null | tr -d '[:space:]')
  [[ "${loc}" == ONLINE* ]] || { echo "UNREADABLE ${src} (locality ${loc:-unknown})"; return; }
  m_src=$(md5_of "${src}")
  [[ -n "${m_src}" ]] || { echo "FAILED ${src} (could not read)"; return; }
  timeout -k 5 "${LIMIT}" cp "${src}" "${dst}" || { echo "FAILED ${src} (cp; a partial ${dst} may exist)"; return; }
  if [[ "$(md5_of "${dst}")" == "${m_src}" ]]; then echo "COPIED ${src}"; else echo "FAILED ${src} (md5 of ${dst} differs)"; fi
}
if [[ "${1:-}" == --one ]]; then copy_one "$2" "$3"; exit 0; fi

case "${1:-}" in ""|--go) ;; *) echo "usage: bash $0 [--go]" >&2; exit 1 ;; esac
[[ -d "${S}" && -d "${P}" ]] || { echo "error: ${S} or ${P} not found (run this on a gpvm)" >&2; exit 1; }

PAIRS=()
for v in r2 r3 si; do
  V=${v^^}
  for stage in anniedirt wcsim toolchain; do PAIRS+=("${S}/neut_stats_${v}_empirical/${stage}|${P}/NEUT_stats/${V}/${stage}"); done
  for stage in anniedirt wcsim; do PAIRS+=("${S}/neut_stage3_${v}_empirical/test/${stage}|${P}/NEUT_stage3/${V}/${stage}"); done
  PAIRS+=("${S}/neut_stage4_${v}_empirical/test/toolchain|${P}/NEUT_stage3/${V}/toolchain")
done
files_in() { find "$1" -maxdepth 1 -type f ! -name '*_dummy_output' ! -name '.*' "${@:2}"; }

echo "source folder: files, root files, MB"
for pair in "${PAIRS[@]}"; do
  src=${pair%%|*}
  if [[ -d "${src}" ]]; then
    files_in "${src}" -printf '%s %f\n' | awk -v d="${src#"${S}"/}" '{n++; b += $1} /\.root$/ {r++} END {printf "  %-46s %5d %5d %9.1f\n", d, n, r, b/1e6; }'
  else
    echo "  ${src#"${S}"/}: MISSING"
  fi
done
[[ "${1:-}" == --go ]] || { echo "dry run: nothing copied. Add --go to copy."; exit 0; }

touch "${LOG}" || exit 1
START=$(wc -l < "${LOG}")
echo "START $(date -Is) on $(uname -n)" >> "${LOG}" || exit 1
for pair in "${PAIRS[@]}"; do
  src=${pair%%|*}; dst=${pair##*|}
  [[ -d "${src}" ]] || continue
  mkdir -p "${dst}" || exit 1
  echo "copying ${src#"${S}"/}"
  files_in "${src}" -print0 | xargs -0 -r -P "${PARALLEL}" -I{} bash "$0" --one {} "${dst}" >> "${LOG}"
done

echo "persistent folder: root files there / in scratch"
for pair in "${PAIRS[@]}"; do
  src=${pair%%|*}; dst=${pair##*|}
  [[ -d "${src}" ]] || continue
  printf '  %-40s %4d / %d\n' "${dst#"${P}"/}" "$(files_in "${dst}" -name '*.root' | wc -l)" "$(files_in "${src}" -name '*.root' | wc -l)"
done
echo "this run, by status:"
tail -n +"$((START + 2))" "${LOG}" | cut -d' ' -f1 | sort | uniq -c
bad=$(tail -n +"$((START + 2))" "${LOG}" | grep -E '^(UNREADABLE|FAILED|DIFFERS)' || true)
if [[ -n "${bad}" ]]; then echo "NOT copied:"; echo "${bad}"; else echo "ALL FILES COPIED"; fi

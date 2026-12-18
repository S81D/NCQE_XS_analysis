#!/bin/bash
# skim_detvar.sh: branch skims of one production's toolchain ntuples with skim_detvar.C
# (NCQE_Paper_Box/Working_Directory_Agent/detvar_empirical/XS_EXTRACTION_PLAN.md section 4, PLAN.md decision D7).
#
# Run on the gpvm HOST (it starts the toolanalysis container itself), from anywhere:
#   bash skim_detvar.sh <ntuple_dir> <skim_dir> [n_parallel, default 4]
# e.g.
#   bash /exp/annie/app/users/doran/detvar_skim/skim_detvar.sh \
#     /pnfs/annie/scratch/users/doran/ANNIE_MC_Production/detvar_emp_bic/test/toolchain \
#     /exp/annie/data/users/doran/detvar_skims/detvar_emp_bic_test
#
# Reads every MC_<run>.root in <ntuple_dir>. Writes into <skim_dir>:
#   MC_<run>.root   the skims (same names as the ntuples)
#   manifest.txt    one "OK <ntuple> <skim> <trigger entries> <cluster entries>" line per skim, over all runs of this script
#   md5.txt         md5sum of every skim, to check the copy on the Mac (md5sum -c md5.txt)
#   inputs.txt, logs/<time>_part_<k>.log
# <skim_dir> must not be on /pnfs: ROOT goes back to rewrite a file's header when closing it, which dCache's NFS
# mount does not support.
# Restartable: skims that already exist are skipped (skim_detvar.C writes <name>.tmp and renames it when complete).
# Exit status: 0 if every ntuple has a skim, 1 otherwise.
set -uo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
IN=${1:?usage: skim_detvar.sh <ntuple_dir> <skim_dir> [n_parallel]}
OUT=${2:?usage: skim_detvar.sh <ntuple_dir> <skim_dir> [n_parallel]}
NPAR=${3:-4}
IMG=/cvmfs/singularity.opensciencegrid.org/anniesoft/toolanalysis:latest/
BINDS="-B/pnfs:/pnfs,/exp/annie/data:/exp/annie/data,/exp/annie/app:/exp/annie/app"

case "$OUT" in
  /pnfs/*) echo "ERROR: <skim_dir> must not be on /pnfs (see the header)" >&2; exit 2 ;;
esac
[ -f "$HERE/skim_detvar.C" ] || { echo "ERROR: skim_detvar.C not next to this script ($HERE)" >&2; exit 2; }
mkdir -p "$OUT/logs" || exit 2

# Input list in run order. `sort -t_ -k2,2n` sorts MC_<run>.root numerically on the part after the underscore.
ls "$IN" | grep -E '^MC_[0-9]+\.root$' | sort -t_ -k2,2n | sed "s|^|${IN%/}/|" > "$OUT/inputs.txt"
N=$(wc -l < "$OUT/inputs.txt")
[ "$N" -gt 0 ] || { echo "ERROR: no MC_<run>.root in $IN" >&2; exit 2; }
echo "$(date '+%F %T') $N ntuples in $IN -> $OUT, $NPAR in parallel"

# ROOT version inside the container, for the record (the local closure test used ROOT 6.40).
singularity exec $BINDS $IMG bash -c 'source /usr/local/bin/thisroot.sh && root-config --version' \
  > "$OUT/root_version.txt" 2>&1
echo "ROOT in the container: $(tail -1 "$OUT/root_version.txt")"

# Split the list into NPAR parts (round robin, `-n r/N`) and skim the parts in parallel, one container each.
STAMP=$(date +%Y%m%d_%H%M%S)
rm -f "$OUT"/logs/inputs_part_*
split -n r/"$NPAR" -d "$OUT/inputs.txt" "$OUT/logs/inputs_part_"
pids=()
for part in "$OUT"/logs/inputs_part_*; do
  k=${part##*_}
  singularity exec $BINDS $IMG bash -c \
    "source /usr/local/bin/thisroot.sh && root -l -b -q '$HERE/skim_detvar.C(\"$part\", \"$OUT\")'" \
    > "$OUT/logs/${STAMP}_part_$k.log" 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done        # each part's exit status is in its log's DONE line

# Manifest over every run of this script (a restart prints SKIP for skims made earlier), one line per skim.
grep -h '^OK ' "$OUT"/logs/*_part_*.log | sort -u -k3,3 > "$OUT/manifest.txt"
grep -h '^FAIL ' "$OUT"/logs/"${STAMP}"_part_*.log > "$OUT/failed_${STAMP}.txt"
grep -h '^DONE ' "$OUT"/logs/"${STAMP}"_part_*.log

# Every ntuple must have a skim. A leftover <name>.tmp is an interrupted copy; the next run recreates it from scratch.
missing=0
while read -r f; do
  [ -f "$OUT/$(basename "$f")" ] || { echo "MISSING skim of $f"; missing=$((missing + 1)); }
done < "$OUT/inputs.txt"
(cd "$OUT" && ls MC_*.root | sort -t_ -k2,2n | xargs md5sum > md5.txt)
NSKIM=$(wc -l < "$OUT/md5.txt")
NFAIL=$(wc -l < "$OUT/failed_${STAMP}.txt")
echo "$(date '+%F %T') summary: $N ntuples, $NSKIM skims ($(du -sh "$OUT" | cut -f1) in $OUT), $NFAIL failed this run, $missing missing"
if [ "$NFAIL" -eq 0 ]; then rm -f "$OUT/failed_${STAMP}.txt"; else echo "failures: $OUT/failed_${STAMP}.txt"; fi
[ "$missing" -eq 0 ] && [ "$NSKIM" -eq "$N" ] && echo "SKIM OK" && exit 0
echo "SKIM INCOMPLETE: rerun the same command (finished skims are skipped); if the same file fails again, read the"
echo "  FAIL line or the crash in $OUT/logs/${STAMP}_part_*.log (a ROOT crash stops the rest of its part)"
exit 1

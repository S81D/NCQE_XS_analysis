#!/bin/bash
# make_detvar_tarballs.sh: WCSim tarballs for the Empirical-model detector-variation samples (../PLAN.md).
#
# Each variant tarball is the production tarball WCSIM_PRODUCTION/WCSim.tar.gz (the CV sample's detector simulation,
# md5 021735a4..., validated 2026-12-02 in NEUT-Toolanalysis STAGE3_PLAN.md) with exactly one macro change:
#   QGSP_BIC_HP, QGSP_INCLXX_HP  WCSim/build/macros/jobOptions.mac: physics list FTFP_BERT_HP -> the variant name
#   rCE_0.95, rCE_1.05           WCSim/build/macros/tuning_parameters.mac: /WCSim/tuning/QEratio and QEratioWB
#                                1.50 -> 1.425 / 1.575 (global collection efficiency x0.95 / x1.05); PMTwiseQE unchanged
# The nominal samples (FTFP_BERT_HP, r_CE 1.0) use the production tarball itself.
#
# Run on an ANNIE gpvm (no grid, no container):
#   bash make_detvar_tarballs.sh inspect   unpack the production tarball into $WORK/orig and print every macro line that
#                                          the build reads or changes. Writes nothing on /pnfs.
#   bash make_detvar_tarballs.sh build     make the four tarballs in $WORK; unpack each one again and require that diff -r
#                                          against the production tarball shows only the intended lines; write
#                                          $WORK/tarballs_manifest.txt. Writes nothing on /pnfs.
#   bash make_detvar_tarballs.sh install   copy the four tarballs and the manifest to $DEST (never overwrites), then
#                                          compare the md5 of every copy with the original.
# SRC, SRC_MD5_PREFIX, WORK and DEST can be overridden from the environment (used for the local mock test).
set -euo pipefail

SRC=${SRC:-/pnfs/annie/persistent/users/doran/grid_scripts/WCSIM_PRODUCTION/WCSim.tar.gz}
SRC_MD5_PREFIX=${SRC_MD5_PREFIX:-021735a4}
WORK=${WORK:-/exp/annie/data/users/doran/detvar_empirical/tarballs}
DEST=${DEST:-/pnfs/annie/persistent/users/doran/WCSim_genie_physics_list_variations/EMPIRICAL-MODEL/tarballs}
VARIANTS="QGSP_BIC_HP QGSP_INCLXX_HP rCE_0.95 rCE_1.05"
MACROS=WCSim/build/macros
# Non-comment macro lines that can set a physics list, and lines that set the global QE ratio
PHYS_ERE='(FTFP|QGSP|QBBC|Shielding|INCL|physics/list|PhysicsList)'
QE_ERE='QEratio'

die() { echo "ERROR: $*" >&2; exit 1; }

# Non-comment lines of every .mac file under <root>/WCSim/build matching an ERE, as "file:line:text"
mac_lines() {
    ( cd "$1" && grep -rnE --include='*.mac' "$2" WCSim/build | grep -vE '^[^:]+:[0-9]+:[[:space:]]*#' ) || true
}

count_lines() { if [ -z "$1" ]; then echo 0; else printf '%s\n' "$1" | wc -l | tr -d ' '; fi; }

check_online() {
    case "$1" in
        /pnfs/*)
            local loc
            loc=$(tr -d '[:space:]' < "$(dirname "$1")/.(get)($(basename "$1"))(locality)")
            case "$loc" in *ONLINE*) ;; *) die "$1 is not readable from dCache (locality '$loc')";; esac ;;
    esac
}

unpack_orig() {
    [ -f "$SRC" ] || die "missing $SRC"
    mkdir -p "$WORK"
    if [ ! -d "$WORK/orig/WCSim/build" ]; then
        check_online "$SRC"
        local md5
        md5=$(md5sum < "$SRC" | cut -c1-32)
        [ "${md5:0:8}" = "$SRC_MD5_PREFIX" ] || die "$SRC has md5 $md5, not the validated ${SRC_MD5_PREFIX}..."
        rm -rf "$WORK/orig"
        mkdir -p "$WORK/orig"
        tar -xzf "$SRC" -C "$WORK/orig"
        [ -d "$WORK/orig/WCSim/build" ] || die "unexpected tarball layout: no WCSim/build"
        echo "$md5" > "$WORK/orig.md5"
    fi
    SRC_MD5=$(cat "$WORK/orig.md5")
}

# The production macros must hold exactly one physics-list line (in jobOptions.mac, FTFP_BERT_HP) and exactly the two
# QEratio lines (in tuning_parameters.mac, value 1.5), or the one-line edits below would not do what they claim.
check_orig() {
    local phys qe
    phys=$(mac_lines "$WORK/orig" "$PHYS_ERE")
    [ "$(count_lines "$phys")" = 1 ] || die "expected 1 physics-list line in the macros, found:
$phys"
    printf '%s\n' "$phys" | grep -qE "^$MACROS/jobOptions.mac:[0-9]+:.*FTFP_BERT_HP" \
        || die "the physics-list line is not FTFP_BERT_HP in jobOptions.mac: $phys"
    qe=$(mac_lines "$WORK/orig" "$QE_ERE")
    [ "$(count_lines "$qe")" = 2 ] || die "expected 2 QEratio lines (QEratio, QEratioWB) in the macros, found:
$qe"
    # the production lines carry a trailing comment, e.g. "/WCSim/tuning/QEratio 1.50<tabs>#default: 1.40"
    for key in QEratio QEratioWB; do
        printf '%s\n' "$qe" | grep -qE "^$MACROS/tuning_parameters.mac:[0-9]+:[[:space:]]*/WCSim/tuning/${key}[[:space:]]+1\.50?([[:space:]]+#.*)?[[:space:]]*$" \
            || die "no line '/WCSim/tuning/${key} 1.50' (optionally with a trailing # comment) in tuning_parameters.mac: $qe"
    done
}

do_inspect() {
    unpack_orig
    echo "production tarball: $SRC"
    echo "md5: $SRC_MD5   unpacked size: $(du -sh "$WORK/orig" | cut -f1)"
    echo
    echo "== physics-list lines (non-comment, all .mac under WCSim/build):"
    mac_lines "$WORK/orig" "$PHYS_ERE"
    echo "== QE lines (QEratio, PMTwiseQE):"
    mac_lines "$WORK/orig" '(QEratio|PMTwiseQE)'
    echo "== /control/execute lines (which macros WCSim.mac runs):"
    mac_lines "$WORK/orig" 'control/execute'
    echo "== copies of the two macro files:"
    ( cd "$WORK/orig" && find WCSim -name jobOptions.mac -o -name tuning_parameters.mac )
    echo
    check_orig
    echo "inspect: OK (exactly one physics-list line and the two QEratio lines, as the build expects)"
}

edit_physics_list() {   # <tree> <new list>
    local f="$1/$MACROS/jobOptions.mac"
    sed -i -E '/^[[:space:]]*#/! s/FTFP_BERT_HP/'"$2"'/' "$f"
}

edit_qe() {             # <tree> <new value>
    local f="$1/$MACROS/tuning_parameters.mac"
    # only the value changes; the whitespace and trailing comment are kept (sed delimiter |, since # occurs in comments)
    for key in QEratio QEratioWB; do
        sed -i -E "s|^([[:space:]]*/WCSim/tuning/${key}[[:space:]]+)1\.50?(([[:space:]]+#.*)?[[:space:]]*)\$|\1${2}\2|" "$f"
    done
}

build_one() {           # <variant>
    local v=$1 tree="$WORK/build_$1" tb="$WORK/WCSim_$1.tar.gz" check="$WORK/verify_$1" file n_expected newval
    [ -e "$tb" ] && die "$tb exists; delete it yourself if you mean to rebuild it"
    case $v in
        QGSP_BIC_HP|QGSP_INCLXX_HP) file=jobOptions.mac; n_expected=1; newval=$v ;;
        rCE_0.95) file=tuning_parameters.mac; n_expected=2; newval=1.425 ;;
        rCE_1.05) file=tuning_parameters.mac; n_expected=2; newval=1.575 ;;
        *) die "unknown variant $v" ;;
    esac
    rm -rf "$tree"; mkdir -p "$tree"
    cp -a "$WORK/orig/WCSim" "$tree/"
    case $file in
        jobOptions.mac) edit_physics_list "$tree" "$newval" ;;
        tuning_parameters.mac) edit_qe "$tree" "$newval" ;;
    esac
    tar -czf "$tb" -C "$tree" WCSim
    rm -rf "$tree"

    # Check the tarball as written: unpack it and compare with the production tree
    rm -rf "$check"; mkdir -p "$check"
    tar -xzf "$tb" -C "$check"
    local files d removed added
    files=$(diff -rq --no-dereference "$WORK/orig/WCSim" "$check/WCSim" || true)
    [ "$files" = "Files $WORK/orig/$MACROS/$file and $check/$MACROS/$file differ" ] \
        || die "$v: expected only $MACROS/$file to differ, diff -rq says:
$files"
    d=$(diff "$WORK/orig/$MACROS/$file" "$check/$MACROS/$file" || true)
    removed=$(printf '%s\n' "$d" | grep -c '^<' || true)
    added=$(printf '%s\n' "$d" | grep -c '^>' || true)
    [ "$removed" = "$n_expected" ] && [ "$added" = "$n_expected" ] \
        || die "$v: expected $n_expected changed line(s) in $file, diff says:
$d"
    printf '%s\n' "$d" | grep '^>' | grep -qF "$newval" || die "$v: new value $newval not in the changed lines: $d"
    # The changed macro must again hold exactly one physics-list line / two QEratio lines
    # and each edited command must now carry exactly the new value
    local after
    if [ "$file" = jobOptions.mac ]; then
        after=$(mac_lines "$check" "$PHYS_ERE")
        [ "$(count_lines "$after")" = 1 ] || die "$v: physics-list line count changed"
        grep -qE ":[[:space:]]*/WCSim/physics/list[[:space:]]+${newval}([[:space:]]|$)" <<< "$after" \
            || die "$v: no '/WCSim/physics/list $newval' line after the edit: $after"
    else
        after=$(mac_lines "$check" "$QE_ERE")
        [ "$(count_lines "$after")" = 2 ] || die "$v: QEratio line count changed"
        for key in QEratio QEratioWB; do
            grep -qE ":[[:space:]]*/WCSim/tuning/${key}[[:space:]]+${newval//./\\.}([[:space:]]|$)" <<< "$after" \
                || die "$v: no '/WCSim/tuning/$key $newval' line after the edit: $after"
        done
    fi
    rm -rf "$check"

    local md5 bytes
    md5=$(md5sum < "$tb" | cut -c1-32)
    bytes=$(stat -c %s "$tb")
    {
        echo "$v  WCSim_$v.tar.gz  md5 $md5  bytes $bytes  changed $MACROS/$file:"
        printf '%s\n' "$d" | grep -E '^[<>]' | sed 's/^/    /'
    } >> "$WORK/tarballs_manifest.txt.tmp"
    echo "built $tb (md5 $md5): only $file differs from the production tarball, $n_expected line(s) as intended"
}

do_build() {
    unpack_orig
    check_orig
    rm -f "$WORK/tarballs_manifest.txt.tmp"
    {
        echo "# WCSim tarballs of the Empirical-model detector variations (NCQE_Paper_Box/Working_Directory_Agent/detvar_empirical)"
        echo "# made $(date -Iseconds) on $(hostname) by ${USER:-?} with make_detvar_tarballs.sh md5 $(md5sum < "$0" | cut -c1-32)"
        echo "# source: $SRC md5 $SRC_MD5 (each tarball = the source with only the lines below changed; checked with diff -r)"
    } > "$WORK/tarballs_manifest.txt.tmp"
    for v in $VARIANTS; do build_one "$v"; done
    mv "$WORK/tarballs_manifest.txt.tmp" "$WORK/tarballs_manifest.txt"
    echo
    cat "$WORK/tarballs_manifest.txt"
}

do_install() {
    [ -f "$WORK/tarballs_manifest.txt" ] || die "no $WORK/tarballs_manifest.txt: run build first"
    for v in $VARIANTS; do
        [ -f "$WORK/WCSim_$v.tar.gz" ] || die "missing $WORK/WCSim_$v.tar.gz"
        [ -e "$DEST/WCSim_$v.tar.gz" ] && die "$DEST/WCSim_$v.tar.gz exists; not overwriting"
    done
    [ -e "$DEST/tarballs_manifest.txt" ] && die "$DEST/tarballs_manifest.txt exists; not overwriting"
    mkdir -p "$DEST"
    for v in $VARIANTS; do
        cp "$WORK/WCSim_$v.tar.gz" "$DEST/"
        local a b
        a=$(md5sum < "$WORK/WCSim_$v.tar.gz" | cut -c1-32)
        b=$(md5sum < "$DEST/WCSim_$v.tar.gz" | cut -c1-32)
        [ "$a" = "$b" ] || die "md5 of the copy $DEST/WCSim_$v.tar.gz ($b) differs from $a"
        echo "installed $DEST/WCSim_$v.tar.gz  md5 $b"
    done
    cp "$WORK/tarballs_manifest.txt" "$DEST/"
    echo "installed $DEST/tarballs_manifest.txt"
}

case "${1:-}" in
    inspect) do_inspect ;;
    build) do_build ;;
    install) do_install ;;
    *) echo "usage: bash $0 inspect|build|install" >&2; exit 2 ;;
esac

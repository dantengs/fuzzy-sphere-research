# One immutable version, one target, one approved action.
set -euo pipefail
umask 077
read -r src b mode sector previous < settings
S="$R/snapshots"
C="$S/build-$src/candidate"
W="$C/native/standalone/validation/gate.py"
case "$sector" in boundary|vector) ;; *) exit 82;; esac
case "$mode" in precheck|replay|timing) ;; *) exit 82;; esac
verify_inputs() {
    (cd "$R" && sha256sum --quiet --check snapshots/{lf,numpy-link,includes,ssl-headers}.sha256)
    (cd "$S/build-1/candidate" && sha256sum --quiet -c "$R/attempts/build01/full.sha256")
    (cd "$S/suite1" && sha256sum --quiet -c "$R/staging/suite1.sha256")
    (cd "$C" && sha256sum --quiet -c "$R/attempts/$b/full.sha256")
    sha256sum --quiet -c "$R/attempts/$b/shared.sha256"
}
verify_inputs
"$P" -I -B -W error -c 'import os,sys,numpy,scipy; assert len(os.sched_getaffinity(0))==1 and sys.version_info[:3]==(3,9,25) and numpy.__version__=="2.0.2" and scipy.__version__=="1.13.1"'
args=("$mode" "$sector" pilot "$S")
if [ "$mode" = precheck ]; then
    test "$previous" = none
else
    test "$(cat "$R/attempts/$previous/phase")" = validated
    args+=("$R/attempts/$previous/private")
fi
printf '%s\n' staging_ok > phase
rv=0
"$P" -I -B -W error "$W" "${args[@]}" "$A/private" >launch.out 2>launch.err || rv=$?
printf '%d\n' "$rv" > launch.exit
rr=0
"$P" -I -B -W error "$W" read "$mode" "$sector" pilot "$S" "$A/private" >receipt.json 2>reader.err || rr=$?
printf '%d\n' "$rr" > reader.exit
test "$rv" = 0 && test "$rr" = 0 || exit 1
test ! -s launch.out && test ! -s launch.err && test ! -s reader.err
verify_inputs
printf '%s\n' validated > phase

# Exactly one approved gate. Never print worker outputs or individual observables.
set -euo pipefail
umask 077
read -r src suite part mode sector previous < settings
case "$sector" in boundary|vector) ;; *) exit 82;; esac
case "$mode" in precheck|replay|timing) ;; *) exit 82;; esac
C="$R/snapshots/build-$src/candidate"
V="$R/snapshots/$suite/native/validation"
cd "$R"
sha256sum -c --quiet snapshots/lf.sha256
(cd "$C" && sha256sum -c --quiet "$R/attempts/$part/full.sha256")
(cd "$R/snapshots/$suite" && sha256sum -c --quiet "$R/staging/$suite.sha256")
cd "$A"
"$P" -I -B -W error -c 'import os, scipy; assert len(os.sched_getaffinity(0))==1 and scipy.__version__=="1.13.1"'
args=("$mode" "$sector" pilot "$R/snapshots/ref-lf" "$C" "$R/snapshots/tests")
if [ "$mode" = precheck ]; then
    test "$previous" = none
else
    test "$(cat "$R/attempts/$previous/phase")" = validated
    args+=("$R/attempts/$previous/private")
fi
printf '%s\n' staging_ok > phase
rv=0
"$P" -I -B -W error "$V/pair.py" "${args[@]}" "$A/private" >launch.out 2>launch.err || rv=$?
printf '%d\n' "$rv" > launch.exit
rr=0
"$P" -I -B -W error "$V/pair.py" read "$mode" "$sector" pilot "$A/private" >receipt.json 2>reader.err || rr=$?
printf '%d\n' "$rr" > reader.exit
test "$rv" = 0 && test "$rr" = 0 || exit 1
test ! -s launch.out && test ! -s launch.err && test ! -s reader.err
(cd "$C" && sha256sum -c --quiet "$R/attempts/$part/full.sha256")
(cd "$R/snapshots/$suite" && sha256sum -c --quiet "$R/staging/$suite.sha256")
printf '%s\n' validated > phase

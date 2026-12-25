# Executes only named signed checks and scripted cases, no MC stream.
set -eu
umask 077
printf '%s\n' staging > phase
src="$R/snapshots/build-1/candidate"
(cd "$src" && sha256sum --quiet -c "$R/attempts/build01/full.sha256")
(cd "$R" && sha256sum --quiet -c snapshots/lf.sha256)
mkdir -m 700 unbuilt
cd unbuilt
cp "$src"/{vector,boundary,series}.py "$R"/snapshots/tests/test_*.py .
cp -r "$R/snapshots/legacy1/legacy_tests" .
sha256sum --quiet -c "$R/staging/legacy1.sha256"
printf '%s\n' legacy > "$A/phase"
"$P" -I -B -W error -m unittest discover -s legacy_tests -p test_reference.py >"$A/captured.out" 2>"$A/captured.err"
test ! -s "$A/captured.out"
grep -E -q '^Ran 8 tests in [0-9.]+s$' "$A/captured.err"
grep -Fxq OK "$A/captured.err"
printf '%s\n' eight_ok > "$A/phase"

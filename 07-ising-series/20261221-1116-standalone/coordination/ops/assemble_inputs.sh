# Distribution inputs only. No sampling executable or driver launch.
set -euo pipefail
umask 077
S="$R/snapshots"
T="$S/build-standalone-1/candidate/native/standalone"
mkdir "$A/private"
exec >"$A/private/assembly.out" 2>"$A/private/assembly.err"
check_provenance() {
    (cd "$R" && sha256sum --quiet -c "$A/inputs.sha256" snapshots/{preflight,lf,numpy-link,includes,ssl-headers}.sha256)
    (cd "$S/build-1/candidate" && sha256sum --quiet -c "$R/attempts/build01/full.sha256")
    (cd "$S/suite1" && sha256sum --quiet -c "$R/staging/suite1.sha256")
    (cd "$S/build-standalone-1/candidate" && sha256sum --quiet -c "$R/attempts/buildstand1/full.sha256")
    sha256sum --quiet -c "$R/attempts/buildstand1/shared.sha256"
    "$P" -I -B -W error -c 'import os,sys,numpy,scipy; assert len(os.sched_getaffinity(0))==1 and sys.version_info[:3]==(3,9,25) and numpy.__version__=="2.0.2" and scipy.__version__=="1.13.1"'
    for sector in boundary vector; do
        g="$R/attempts/g1s${sector:0:1}1"
        test "$(cat "$g/phase")" = validated
        (cd "$R" && sha256sum --quiet -c "$g/inputs.sha256")
        "$P" -I -B -W error "$T/validation/gate.py" read precheck "$sector" pilot "$S" "$g/private" > "$A/private/$sector.$1.read" 2> "$A/private/$sector.$1.err"
        test ! -s "$A/private/$sector.$1.err"
        cmp -s "$A/private/$sector.$1.read" "$g/receipt.json"
    done
}
check_provenance before
printf '%s\n' checked_before >phase
for sector in boundary vector; do
    dir="$A/private/$sector"
    mkdir -m 700 "$dir" "$dir/prep" "$dir/verify" "$dir/distribution"
    fresh="$dir/distribution/$sector.pack"
    (cd "$dir/prep" && env -i PATH=/usr/bin:/bin HOME="$PWD" TMPDIR="$PWD" PWD="$PWD" LC_ALL=C.UTF-8 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 "$P" -B -E -s "$T/prepare.py" "$sector" pilot "$fresh") < /dev/null >"$dir/prep.stdout" 2>"$dir/prep.stderr"
    printf '0\n' >"$dir/prep.exit"
    test ! -s "$dir/prep.stdout" && test ! -s "$dir/prep.stderr" || exit 22
    test -f "$fresh" && test ! -L "$fresh" && test -s "$fresh" || exit 23
    chmod 400 "$fresh"
    chmod 500 "$dir/distribution"
    (cd "$dir/distribution" && sha256sum "$sector.pack") >"$dir/input.sha256"
    (cd "$dir/verify" && env -i PATH=/nonexistent HOME="$PWD" TMPDIR="$PWD" PWD="$PWD" LC_ALL=C.UTF-8 "$T/check-pack" "$sector" pilot "$fresh" "$PWD/must-not-exist") < /dev/null >"$dir/check.stdout" 2>"$dir/check.stderr"
    printf '0\n' >"$dir/check.exit"
    test ! -s "$dir/check.stdout" && test ! -s "$dir/check.stderr" || exit 24
    test ! -e "$dir/verify/must-not-exist" && test ! -L "$dir/verify/must-not-exist" || exit 25
    test -z "$(find "$dir/prep" "$dir/verify" -mindepth 1 -print -quit)" || exit 26
    cmp -s "$fresh" "$R/attempts/g1s${sector:0:1}1/private/target/input.pack" || exit 27
    (cd "$dir/distribution" && sha256sum --quiet -c "$dir/input.sha256")
    printf '%s\n' "$sector"_verified >phase
done
check_provenance after
mkdir -m 700 "$A/ready"
for sector in boundary vector; do
    dir="$A/private/$sector"
    install -m 400 "$dir/distribution/$sector.pack" "$A/ready/$sector.pack"
    (cd "$A/ready" && sha256sum -c --quiet "$dir/input.sha256")
done
(cd "$A/ready" && sha256sum boundary.pack vector.pack > inputs.sha256)
chmod 400 "$A/ready/inputs.sha256"
chmod 500 "$A/ready"
test ! -s "$A/private/assembly.out" && test ! -s "$A/private/assembly.err" || exit 28
printf '%s\n' inputs_only_ok >phase

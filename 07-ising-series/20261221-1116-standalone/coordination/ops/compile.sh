set -eu
printf '%s\n' setup > phase
source "$R/staging/use_cc_v3.sh"
tag=$(cat "$A/build.tag")
c="$R/snapshots/build-$tag/candidate"
cd "$c"
sha256sum --quiet -c "$R/staging/backend$tag.sha256"
printf '%s\n' compiler > "$A/phase"
test -z "$(find native -name '_ising_mc*.so*' -print -quit)"
g++ --version > "$A/version"
make -B -C native PYTHON="$P" PYTHON_INCLUDE="$INC" PYTHON_PLATINCLUDE="$INC" > "$A/build.out" 2> "$A/build.err"
printf '%s\n' loader > "$A/phase"
"$P" -I -B -W error - <<'PY'
import os,sys,sysconfig
sys.path.insert(0, os.getcwd())
from native import _ising_mc
assert _ising_mc.__file__ == os.path.abspath('native/_ising_mc' + sysconfig.get_config_var('EXT_SUFFIX'))
assert callable(_ising_mc.measure)
PY
sha256sum --quiet -c "$R/staging/backend$tag.sha256"
sha256sum native/_ising_mc*.so > "$A/binary.sha256"
cat "$R/staging/backend$tag.sha256" "$A/binary.sha256" > "$A/full.sha256"
chmod -R a-w "$c"
printf '%s\n' build_ok > "$A/phase"

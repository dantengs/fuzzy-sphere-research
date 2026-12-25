# Compile only. No preparation, random calls, sampling, or scientific inputs.
set -eu
umask 077
printf '%s\n' setup > phase
source "$R/staging/cc_standalone2.sh"
(cd "$R" && sha256sum --quiet -c snapshots/includes.sha256)
tag=$(cat "$A/build.tag")
c="$R/snapshots/build-$tag/candidate"
cd "$c"
sha256sum --quiet -c "$R/staging/$tag.sha256"
{
  g++ --version | sed -n '1p'
  make --version | sed -n '1p'
  rpm -q glibc libstdc++ openssl-libs binutils
  uname -srmo
  grep -m 1 'model name' /proc/cpuinfo
  taskset -pc $$
  "$P" -I -B -W error -c 'import sys, numpy; print(sys.version); print(numpy.__version__); print(numpy.get_include())'
} > "$A/environment"
test ! -e native/standalone/ising-standalone
printf '%s\n' compiler > "$A/phase"
"$P" -I -B -W error - <<'PY'
import os, subprocess, time, pathlib, json
a=pathlib.Path(os.environ['A'])
cmd = ['make','-B','-C','native/standalone','PYTHON='+os.environ['P'],
       'PYTHON_INCLUDE='+os.environ['INC'],'PYTHON_PLATINCLUDE='+os.environ['INC']]
timing = {}
for label, targets in [('program',['all']),('check',['check-pack','probe'])]:
    with (a/(label+'.out')).open('xb') as out, (a/(label+'.err')).open('xb') as err:
        start = time.perf_counter_ns()
        p = subprocess.run(cmd+targets,stdout=out,stderr=err)
        timing[label+'_ns']=time.perf_counter_ns()-start
        p.check_returncode()
with (a/'compile.json').open('x') as f: json.dump(timing,f)
PY
printf '%s\n' linkage > "$A/phase"
for x in native/standalone/{ising-standalone,check-pack,validation/probe}; do
    test -x "$x"
    b=$(basename "$x")
    readelf -d "$x" > "$A/$b.elf"
    nm -u "$x" > "$A/$b.symbols"
    ldd "$x" > "$A/$b.ldd"
    if grep -Eq 'libpython|not found|(^|[[:space:]])_?Py[A-Z]' "$A/$b.elf" "$A/$b.symbols" "$A/$b.ldd"; then exit 53; fi
done
awk '/=> \//{print $3} $1~/^\//{print $1}' "$A"/*.ldd | LC_ALL=C sort -u | xargs sha256sum > "$A/shared.sha256"
test -s "$A/shared.sha256"
sha256sum -c --quiet "$A/shared.sha256"
(cd "$R" && sha256sum -c --quiet snapshots/{numpy-link,includes,ssl-headers}.sha256)
sha256sum -c --quiet "$R/staging/$tag.sha256"
sha256sum native/standalone/{ising-standalone,check-pack,validation/probe} > "$A/binary.sha256"
cat "$R/staging/$tag.sha256" "$A/binary.sha256" > "$A/full.sha256"
chmod -R a-w "$c"
printf '%s\n' build_ok > "$A/phase"

set -eu
printf '%s\n' setup > phase
source "$R/staging/use_cc_v3.sh"
(cd "$R" && sha256sum -c --quiet snapshots/numpy-link.sha256)
command -v readelf
command -v nm
command -v ldd
printf '%s\n' link > phase
np=$("$P" -I -B -W error -c 'import numpy,os; assert numpy.__version__=="2.0.2"; print(os.path.dirname(numpy.__file__))')
cat > link.cpp <<'CPP'
#include <numpy/random/distributions.h>
#include <charconv>
#include <filesystem>
#include <limits>
// Linkage probe only: the distribution functions are never called.
static auto volatile poisson = random_poisson;
static auto volatile bounded = random_bounded_uint64_fill;
static_assert(std::numeric_limits<double>::is_iec559);
int main() {
  char s[64];
  auto r=std::to_chars(s,s+64,0.123,std::chars_format::general);
  return (poisson && bounded && r.ec==std::errc{} && std::filesystem::exists(".")) ? 0 : 1;
}
CPP
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -frounding-math "-I$INC" "-I$np/_core/include" link.cpp "$np/random/lib/libnpyrandom.a" "$np/_core/lib/libnpymath.a" -lm -o link
printf '%s\n' verify > phase
readelf -d link > deps
nm -u link > syms
if grep -Eqi 'libpython|(^|[[:space:]])_?Py[A-Z]' deps syms; then exit 52; fi
./link
printf '%s\n' standalone_compatible > phase

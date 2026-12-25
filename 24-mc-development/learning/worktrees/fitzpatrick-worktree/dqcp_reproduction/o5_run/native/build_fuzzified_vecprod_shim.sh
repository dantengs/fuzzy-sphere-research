#!/usr/bin/env bash
set -euo pipefail

[[ $# == 3 ]]
source_cpp=$(realpath -e -- "$1")
original_lib=$(realpath -e -- "$2")
output=$3
[[ "${output##*/}" == libfuzzified_vecprod_balanced.so ]]
mkdir -p -- "$(dirname -- "$output")"
output=$(cd -- "$(dirname -- "$output")" && pwd -P)/$(basename -- "$output")

g++ -std=c++17 -O3 -fPIC -fopenmp -Wall -Wextra -Werror \
  -shared "$source_cpp" \
  -Wl,--no-as-needed "$original_lib" \
  -Wl,-rpath,"$(dirname -- "$original_lib")" \
  -o "$output.tmp"
nm -D --defined-only "$output.tmp" | grep -q \
  '__diag_re_MOD_vec_prod_re$'
nm -D --defined-only "$output.tmp" | grep -q \
  '__bs_MOD_generate_bs_grel$'
nm -D --defined-only "$output.tmp" | grep -q \
  '__bs_MOD_generate_bs_cfgr$'
nm -D --defined-only "$output.tmp" | grep -q \
  '__cfs_MOD_count_cfs$'
nm -D --defined-only "$output.tmp" | grep -q \
  '__cfs_MOD_generate_cfs$'
readelf -d "$output.tmp" | grep -q 'libfuzzified.so'

synthetic_source=$(dirname -- "$source_cpp")/test_balanced_flat_synthetic.cpp
[[ -f "$synthetic_source" ]]
synthetic_library="$output.synthetic-library.so"
g++ -std=c++17 -O3 -fPIC -fopenmp -Wall -Wextra -Werror \
  -shared "$source_cpp" -o "$synthetic_library"
g++ -std=c++17 -O2 -fopenmp -Wall -Wextra -Werror \
  "$synthetic_source" -ldl -o "$output.synthetic-test"
"$output.synthetic-test" "$synthetic_library"
rm -f -- "$output.synthetic-test" "$synthetic_library"

mv -T -- "$output.tmp" "$output"
sha256sum -- "$source_cpp" "$original_lib" "$output"

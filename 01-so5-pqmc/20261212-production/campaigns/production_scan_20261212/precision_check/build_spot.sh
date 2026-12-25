#!/bin/bash
# Build only an external diagnostic entry point using the frozen backend.
set -euo pipefail
release=$(realpath "$1")
bundle=$(realpath "$2")
out=$3
expected_release=$4
expected_spot_source=$5
[[ $(sha256sum "$release/freeze.sha256" | cut -d' ' -f1) == "$expected_release" ]]
[[ $(sha256sum "$bundle/spot_matrices.cpp" | cut -d' ' -f1) == "$expected_spot_source" ]]
(cd "$release" && sha256sum -c freeze.sha256 --quiet)
[[ $(g++ --version | head -n 1) == "$(head -n 1 "$release/compiler.txt")" ]]
mkdir "$out"
mapfile -t cpp < <(find "$release/src/backend" -maxdepth 1 -name '*.cpp' ! -name main.cpp | LC_ALL=C sort)
[[ ${#cpp[@]} -eq 7 ]]
flags=(-std=c++17 -O3 -Wall -Wextra -ffp-contract=off -march=znver3)
{
    g++ --version
    printf '%q ' g++ "${flags[@]}" -I"$release/src/backend" "$bundle/spot_matrices.cpp" "${cpp[@]}" -lcrypto -lquadmath -ldl
    printf '\n'
} > "$out/build.log"
g++ "${flags[@]}" -I"$release/src/backend" "$bundle/spot_matrices.cpp" "${cpp[@]}" -o "$out/spot_matrices" -lcrypto -lquadmath -ldl >> "$out/build.log" 2>&1
(cd "$release" && sha256sum -c freeze.sha256 --quiet)
sha256sum "$out/spot_matrices" "$bundle/spot_matrices.cpp" "$release/freeze.sha256" > "$out/sha256.txt"
printf 'release=%s\nspot_source=%s\nflags=%s\n' "$expected_release" "$expected_spot_source" "${flags[*]}" > "$out/binding.txt"
spot_binary=$(sha256sum "$out/spot_matrices" | cut -d' ' -f1)
printf '{"release_sha256":"%s","spot_source_sha256":"%s","spot_binary_sha256":"%s","arch":"znver3"}\n' \
    "$expected_release" "$expected_spot_source" "$spot_binary" > "$out/build_manifest.json"
sha256sum "$out/build_manifest.json"
printf 'build_ok=1\n'

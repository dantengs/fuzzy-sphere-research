#!/bin/bash
set -euo pipefail
g++ --version
for name in sampler_probe spin_probe; do
    g++ -std=c++17 -O3 -march=znver3 -ffp-contract=off -Wall -Wextra -fPIC -shared "$name.cpp" -o "lib$name.so" -ldl
done
sha256sum *.cpp *.hpp *.so

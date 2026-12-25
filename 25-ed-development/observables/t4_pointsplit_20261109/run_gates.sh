#!/bin/bash
# full small-N gate suite (local, 16 physical cores; run with JT threads)
cd "$(dirname "$0")"; mkdir -p logs/final
for a in "4 all" "5 all" "6"; do ./jl.sh g1_terms.jl $a > logs/final/g1_N${a// /_}.log 2>&1; done
for a in "4 kappa" "5 kappa" "6"; do ./jl.sh g2_compare.jl $a > logs/final/g2_N${a// /_}.log 2>&1; done
for n in 4 5 6 7; do ./jl.sh g3_values.jl $n > logs/final/g3_N$n.log 2>&1; done
grep -h "GATE" logs/final/*.log

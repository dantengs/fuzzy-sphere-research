#!/bin/bash
# local Julia launcher (16 physical cores of Ryzen 9950X, no SMT)
W=/c/Users/researcher/.codex/worktrees/_tcc_bridge/work
export JULIA_DEPOT_PATH="C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\depot;X:\research\fuzzy sphere技术学习\.julia-depot"
exec "/e/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe" --project='C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\v005\env' --threads=${JT:-16} "$@"

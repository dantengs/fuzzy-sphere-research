# Regression of v0.3.0 against the production code (2026-11-02)

Run locally (Windows, Julia 1.11.7, 8 threads per chain) for N = 5 and 6 with the production inputs of those N.

| File | Role |
|---|---|
| `common.jl` | paths (production code v0.2.7 copy, original scripts, this tree), production-style run file per N |
| `reg_ref.jl N` | the production chain: v0.2.7 coverage/ope3/parity drivers, `xy_full_sources.jl` 7d131f7d, `xy_half_extend.jl` 53d551e2 (half, and (1,1) for N ≤ 7), `xy_half_rawtarget.jl`, `xy_half_lean.jl` with `XY_MAX_KK_L = 3`; `REG_CHAIN=ref2` runs it a second time into `ref2/` |
| `reg_new.jl N` | the same calculation with v0.3.0: one plan file, `bin/tcc.jl`; a second plan with `[stageb] lmax = 3` |
| `compare.py N A B` | file-by-file comparison (magnitudes, sign flips per column, text cells, row counts) |
| `summarize.py N …` | the table of the top-level `README.md` §6 |
| `relcheck.py N FILE A B` | largest relative difference per column of one CSV (used to identify `source_support_count`) |
| `compare_N*_*.json`, `table.md` | results |

`common.jl` reads the paths of the machine from environment variables (`REG_JULIA`, `REG_PROJECT`, `REG_DEPOT`,
`REG_OLD`, `REG_EXTEND`, `REG_FULLQ`, `REG_RAWT`, `REG_LEAN`; see its header); set them to rerun.

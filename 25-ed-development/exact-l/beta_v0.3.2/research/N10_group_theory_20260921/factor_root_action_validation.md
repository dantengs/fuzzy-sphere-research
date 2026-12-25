# N10 raw-group root action: implementation and measured scope

`factor_root_action.jl` applies every saved edge as `coefficient * B * X * A'`, with `vec(X)` ordered cluster24 fastest. Its adjoint applies `coefficient * B' * Y * A`. It references the untrimmed saved local factors; no entry threshold, Kronecker expansion, global dense root matrix, Hamiltonian, or SO5 kernel is constructed.

Each output group has a single owner. Contributions within that owner are summed sequentially; different owners have disjoint output slices. Owners are distributed by estimated contraction cost. Scratch matrices are reused by shape within each owner. Forward and adjoint instances share factor payload but own separate scratch. A single action instance is not reentrant.

API: `f=load_root_factors(path); F=FactorRootAction(f;parallel=true); Ft=adjoint(F); mul!(y,F,x)`; the five-argument `mul!(y,F,x,alpha,beta)` is supported for Float64 vectors. `action_metrics(F)` separates caller input/output payload, owned scratch, unique shared factor payload, and `summarysize`. These quantities are not RSS and the forward/adjoint shared factors must not be counted twice.

Run `run_root_action.jl FACTOR_DIRECTORY COEFFICIENT_DIRECTORY OUTPUT_DIRECTORY`. Set `JULIA_NUM_THREADS`, `ROOT_ACTION_BLAS_THREADS` (default 1), and `ROOT_ACTION_REPETITIONS` (default 5). Each sector report is saved before proceeding. The caller/parent handles cluster submission.

## Actual local N10 run

Julia 1.11.7, `--compiled-modules=no`, 4 Julia threads, BLAS 1, 5 measured warmed calls per direction. The four requested payloads were loaded from `cluster/root_factors`; local Q/tower came from `cluster/coefficients`. Full output is in `local_root_action/root_action_*.toml`.

| Sector | source → target | F median ms | F† median ms | F scratch bytes | F† scratch bytes |
|---|---:|---:|---:|---:|---:|
| singlet L0 | 160916 → 394570 | 4.212 | 6.355 | 33149744 | 25586208 |
| singlet L1 | 469958 → 1172134 | 27.285 | 35.137 | 98558624 | 76017152 |
| singlet L2 | 773826 → 1915904 | 73.531 | 98.062 | 161337248 | 124515304 |
| vector L0 | 394570 → 649740 | 15.444 | 12.367 | 65717080 | 49450512 |

The process-lifetime peak RSS at the last case was 1,582,395,392 bytes. This includes the verification caches, local reference layouts/tower, actions, serial comparison workspace, and allocator history; it is not the required payload of one action and is not a cluster measurement. No matched baseline or parallel efficiency claim is made.

Three normalized random adjoint trials per sector gave maximum scaled discrepancy 1.26e-17. Owner-parallel and serial outputs agreed exactly; the alpha/beta accumulation contract passed. These are action implementation checks, not independent proofs of physical coefficients.

All unique one-cluster factor keys were checked against the raw cluster bilinear image. The maximum relative discarded target image was 3.24e-14. Both the single-raising target kernel and the vector second-cluster double-raising kernel were checked. In particular vector q20 retains local spin1 ⊗ (spin0 ⊕ spin1), and does not incorrectly apply source X− to that target. Reused keys across L share the same raw local operation. A final content-fingerprint guard detects inconsistent saved matrices for a reused key; the guard was separately checked on 2476 shared L0/L1 matrices after the physical run and the final runner was loaded successfully.

## Independent singlet trace check

Every saved (source group,target group) pair is unique. Therefore there is no omitted within-block interference in

`tr(F†F) = sum_edges coefficient² * ||A||F² * ||B||F²`.

The independent `local_branching.json` Kostant multiplicities give 908626, 2651386, and 4360150 for L0,L1,L2. Direct factor traces agree with relative errors 5.04e-14, 4.97e-14, and 4.79e-14, respectively. No normalization was fitted.

The theoretical identification uses the production Casimir quadratic form supplied by the independent root audit:

`C2=(H1²+H2²)/4 + ({T,T†}+{A,A†})/2 + ({F,F†}+{G,G†})/4`,

where `T=E13`, `A=E24`, `F=E12−E43`, and `G=E14+E23`. On the SO4-scalar source, Cartan and long-root terms vanish, and SO4 covariance equates the four short-root component norm bilinear forms. Thus the compressed C2 equals G†G; the full half/half target preserves that norm. The branching trace is consequently `sum_k m(k,k)*k*(k+3)/2`. The independent audit owns the Casimir-normalization premise; this action task tests its consequence on the actual many-body factors.

The vector trace is recorded without a theoretical comparison. A zero placeholder in its trace-error field means “not checked”, as indicated by `independent_branching_trace_checked=false`.

## Not yet established here

No C/X wrapper has been applied, no numerical root kernel or final SO5 basis has been obtained, and no Hamiltonian or spectrum has been computed. The local range and singlet trace tests strengthen the physical validation but are not an independent elementwise CAR check of every many-body edge phase. The structured character worker owns the future source lift/restrict interface.

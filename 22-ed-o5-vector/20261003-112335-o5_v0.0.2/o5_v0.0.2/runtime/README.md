# Isolated Windows runtime

Run from the repository root:

```powershell
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/runtime/smoke.jl
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/oracle/native_fock_baseline.jl 4
```

The launcher uses the existing Julia 1.11.7 executable at
`E:/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe`,
two Julia threads, one BLAS thread, and disabled compiled modules. This avoids
global configuration and compilation-cache changes. Its first depot is this
directory's ignored `depot/`. Existing binary artifacts and remaining cached
packages come from `E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot`; override that
fallback with `O5_JULIA_DEPOT_CACHE`. The fallback remains valid when this
directory is copied into a managed checkout on another drive.

The local manifest selects FuzzifiED 2.0.1 and its actual FuzzifiED_jll 1.3.0
Windows library. It does not substitute the older 1.2.4 native ABI. Small pure
Julia dependencies are vendored from pre-existing caches; no download occurred.
KrylovKit starts from vanilla 0.10.4, not the author's experimental LockedLanczos
fork. One recorded local repair computes the actual block residual-vector norm
instead of taking the square root of a Gram quadratic form that can round
negative near convergence. It does not clamp or take an absolute value of an
invalid estimate. The unmodified source, patch and pre/post hashes are retained
under `patches/` and in `source_provenance.json`.

`bootstrap.py` reconstructs the directory from the known local source/cache
locations. It applies exactly the frozen Zhou v0.0.3 channel-owned matvec and
bounded-assembly patches. The loaded `comp_operator.jl` SHA256 must be
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.
Other FuzzifiED files remain the pinned 2.0.1 source. The patch provenance is in
`source_provenance.json`; `.gitattributes` preserves vendored bytes on checkout.

`smoke.toml` verifies native Confs/Basis/OpMat construction, three nondegenerate
native ARPACK eigenpairs, and a two-flavour N=4 SO3lver `BuildSegSpace`. The
nondegenerate matrix is intentional: a scalar-Krylov solver's handling of exact
multiplicities is not a native ABI test.

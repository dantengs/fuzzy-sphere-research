# Required FuzzifiED adapter contract

For each task manifest, an adapter defines
`load_external_ope_adapter(manifest)::NamedTuple`.  It reconstructs only the
declared endpoint sector-pair caches, verifies payload/cache/basis SHA-256s
before `deserialize`, materializes complex KK legs, and supplies sparse
operator applications.  It must never load all charged sectors merely to
compute a zero-weight contraction.

Required fields are `contract::CacheContract`, projected `vacuum`, `singlet`,
`stress`, two or more projected `tensor_legs`, `candidate_response`,
`singlet_candidate_applies`, `tensor_probe_applies`, `lambda_vvt`,
`stt_permutation_values`, `forbidden_values`, `checks`, canonical
`provenance_json`, and measured `resource_telemetry_json`. Each leg has signed complex projection coefficients and a
reconstructed vector.  The adapter must reject abs-squared-only artifacts.

The adapter also supplies `lambda_vvt`, the accepted projected VVT value at
the same N and normalization.  The worker writes the three new individual
OPEs and their ratios to it; `TTT` remains both trace and isometric until a
non-numeric producer-convention audit resolves the comparison convention.

The adapter returns the two scalar L=0 actions in
`singlet_candidate_applies`, in the identical candidate order used by
`candidate_response`.  The worker forms the stress-null operator itself;
there is no adapter hook for replacing it with a fitted generator or a
current-orthogonalized diagnostic.

`candidate_response` also includes a nonzero Hamiltonian-direction stress
response and a candidate-rescaling replay error. `stt_permutation_values`
contains two measured orientations; `forbidden_values` contains exactly
`lambda_VVV`, `lambda_VSS`, `lambda_VST`, `lambda_VTT`, and `lambda_SST`, each
with its complex normalized value and normalized solver residual. The worker,
not a boolean, gates these numerical values.

`checks` is a dictionary with true values for `kk_projection`,
`complex_coefficients`, `state_norms`, `state_cutoff`, and
`component_permutations`.  It must additionally
perform direct-vector versus coefficient-transformed contractions,
forward/backward conjugacy, the 0.20/0.25/0.30 K†K count test, nested-cutoff
comparison, component/permutation checks, and the locked residual-aware
forbidden tolerance.  A failed key must abort before the create-only result is
published.

The adapter's resource telemetry append must record allocation/affinity,
Julia/BLAS threads, basis dimensions, cache bytes/read time, operator terms or
nnz, CPU/wall time, GC bytes, VmHWM, cgroup memory current/peak/swap/OOM, and
the cache/operator/source hashes.  Its candidate action norms are
`sqrt(norm(B00*vacuum)^2 + norm(B20*vacuum)^2)`.

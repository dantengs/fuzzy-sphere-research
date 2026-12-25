# Zhou SO(5) KK projection backend

This branch starts at annotated tag `Zhou_v0.0.3-freeze` (commit
`5415431`). It reads the immutable Zhou SO3lver checkpoints from Jobs
2860/2861 and builds a matrix-free, rank-one DQCP conformal-generator action
between an `L=0` source and an `L=1` target in a fixed `(sA,sB)` pair. No
full `D_target × D_source` operator is materialized. Each candidate action is
applied to one saved source vector; only small state overlap matrices and
the two-candidate image Gram matrix are checkpointed per pair.

## Physical convention

The historical September 5 Fock backend defines the two local candidates as
the `l=1,m=0` components of `GetDensityObs(N,4)'*GetDensityObs(N,4)` and
`GetPairingObs(N,4,Ω;mom_incr=false)'*GetPairingObs(...)`, with
`ObsNormRadSq=N`. It calibrates the combination using vacuum leakage and the
first singlet scalar to spin-one descendant, then forms `K²=3Λ_lower†Λ_lower`
on the scalar source window. The same strict energy-lowering and factor 3
conventions are in `KKProjection.jl`.

The pinned `GetPairingObs(...;mom_incr=false)` labels a component `m` that
decreases orbital `Lz`, while SO3lver expects components to increase it. The
pair observable is therefore reindexed `m→−m` before segment-operator
construction. The pinned electron angular mode also differs by
`i^(2m)=(-1)^m` for integer pair components. This phase is invisible in the
four-flavor `m=0` operator yet essential for the SO3lver matrix element
extraction from `m≠0` components. Clebsch-Gordan reversal of two integer
`J=N−1` factors changes
a rank-`L` component by `(-1)^L`; the backend restores the old `m=0`
component with this parity. The density observable keeps its original
`GetDensityObs` normalization; it is not replaced with `GetDensityMod`.

## Acceptance evidence

The first implementation failed N4 rank-zero pair content in `(1,1)` with
relative residual 0.242. The source-derived `m→−m` correction passed N4 and
N6 independently in `(0,0)`, `(0,1)`, `(1,1)`: the maximum affine residual
between the rank-zero density/pair integrals and Zhou's `Hden/Hpair` was
`8.20e-16` at N4 and `1.95e-15` at N6. The scales matched the historical
Fock results: `21.99114857512856` (N4) and `23.03834612632514` (N6).
The density shifts were `-14` and `-22` respectively. Both rank-one
candidate actions were finite and nonzero in these blocks.

An independent four-flavor, normal-ordered `Terms` gate compared the old
rank-one `m=0` pair component with the corrected component. All 112 N4 and
440 N6 operator strings matched with zero coefficient difference after
canonicalization (Slurm Job 2886). The scripts are `gate_n4_n6.jl` and
`gate_rank1_terms.jl`; the job scripts pin the same FuzzifiED package used
for the frozen N10 spectrum.

The initial N10 pilot (Job2887) failed the old generator/K² comparison and
remains archived as a rejected physical result. N4/N6 follow-up gates
localized the discrepancy to pair local/cross interference. Restoring
`(-1)^m` made their individual vacuum-image Gram matrices and S→∂S
amplitudes match the old Fock calculation to roundoff, with C2≈0 for all
three anchors (Job2903). Repeated production gates 2904–2906 passed.
The corrected N10 pilot is Job2907 in a fresh output directory. Its generator
coefficients, vacuum leakage, and K² spectrum on the same four-source,
three-target window match the September 5 result to approximately 1e-14.
Job2909 completed the four remaining `(sA,sB)` pairs and passed the
independent six-pair validator. See `REPORT_20260924.md` and the archived
`results/n10_pilot_phase/` checkpoints. Jobs2915/2916 subsequently completed every
available `L=1→L′=0,1,2` component over six pairs and passed the independent
validator. See `REPORT_SPIN1_20260924.md` and `results/n10_spin1/`.
`L=2` source states still need an unsaved `L′=3` target for complete KK;
the validated `L2→L1/L2` result in `REPORT_SPIN2_PARTIAL_20260924.md`
is only a Loewner lower bound. The exact same-C2 L3 energy-window needs are
in `L3_REQUIREMENTS_20260924.tsv`. No low L2 partial K² mode is labelled
as a primary.
`REPORT_UPPER_PILOT_20260924.md` records a separate `(0,0)` complete-image
upper-bound test. Its upper bound certified no additional low modes, so it
was not extended to six pairs. The targeted L3 low-energy eigensystem is
needed for old-convention complete L2 KK projection. The selected L3
eigensystems and the one targeted extended L2 **target** have since
completed; `REPORT_COMPLETE_KK_20260924.md` documents the final 24-group
energy-filtered result and its independent validation. The original frozen
L2 **source** eigenvectors were not replaced.

## Coverage and output contract

`run_zhou_kk.jl` validates the SHA-256 of each input eigensystem and result
checkpoint, basis dimension, eigenstate norms, H residuals, C2 residuals,
and source identity. It writes an immutable checkpoint per `(sA,sB)` pair.
The pilot sets `KK_PAIRS=0:0,0:1`, enough to calibrate the singlet and
current; full six-pair coverage uses no filter. A prior pair checkpoint is
reused only when its model, block, and generator source hashes match.

For each Casimir label, the output records source/target state counts,
`K²` eigenvalues, projected energies, H mixing residuals, and the norm of
the operator image outside the saved target window. No missing target is
represented by a zero matrix element. The `run_zhou_kk.jl` scalar adapter
is limited to `L=0→L=1`; `run_zhou_spin1_kk.jl` covers available L1
targets and `run_zhou_spin2_partial.jl` reports the L2 lower bound.
None can resolve distinct irreps with the same C2 or infer unsaved
high-energy states. `L=2→L=3` is outside the frozen `L≤2` state set.

The N10 pilot should be compared with the September 5 cached KK result at
the same low singlet window, notably generator coefficients
`(-678.8481390009334, 647.4376803695202)` and singlet K² nonzero values
`0.011490766621184534` and `8.931738453567624`. This is a comparison
gate, not an assumption of equality: source/target window differences and
representation multiplicities must be checked before interpreting values.

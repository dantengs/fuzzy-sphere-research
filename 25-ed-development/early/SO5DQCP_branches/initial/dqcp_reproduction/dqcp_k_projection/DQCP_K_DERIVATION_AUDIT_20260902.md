# SO(5) DQCP `K^dagger K` derivation and independent audit (2026-09-02)

## Scope and provenance

This note audits and extends only the four-flavour, half-filled DQCP branch.
The checked model contract is

\[
N_f=4,\qquad N_e=2N_{\rm orb},\qquad
H=H_{\rm density}+H_{\rm Sp(2)\ pair}.
\]

The pre-existing state `dqcp-k-v4-projected-ope` is genuinely from branch
`codex/so5-dqcp-k-projection`, not copied from the six-flavour O(5) vector
model.  Its provenance is the commit sequence

- `74c632a`: DQCP-specific K projection;
- `0aea752`: DQCP N=7/8 projection;
- `0879064`: atlas matching;
- `6cf69dc`: projected DQCP OPE through N=8.

The SHA-256 of the audited baseline implementation
`dqcp_k_projection.jl` is
`93B82E44E3535D79B84D499DF170DBF30F9BB0FE889F8D07AFD970EA4256EECF`.
The implementation constructs its Hamiltonian, states, observables, and fit
inside the DQCP branch.  It imports no O(5)-vector fitted coefficient or state.

## Microscopic ansatz and constrained fit

Let

\[
  \mathcal O_d(\Omega)=\rho(\Omega)^2,\qquad
  \mathcal O_p(\Omega)=\Pi^\dagger(\Omega)\Pi(\Omega),
\]

where `rho` is the four-flavour density and `Pi` uses the triangular
package-compatible Sp(2) form.  The generator ansatz is the singlet,
rank-one spherical component

\[
 \Lambda_0(c)=c_d[\mathcal O_d]_{1,0}+c_p[\mathcal O_p]_{1,0}.
\]

The optional SO(5)-vector gradient is a sensitivity candidate only and is not
used in the canonical two-candidate results.  The pairing observable uses
`mom_incr=false`; accepting that branch requires the integrated local operator
to affinely match `GetPairIntTerms`.  The N=4/6/8 density and pairing matching
residuals are `O(10^-15)`.

The fitted coefficients minimize vacuum leakage subject to one CFT
normalization relation.  With

\[
 G_{ab}=\langle0|\Lambda_a^\dagger\Lambda_b|0\rangle,\qquad
 b_a=\langle \partial S|\Lambda_a|S\rangle,
\]

the constraint is

\[
 b^Tc=\sqrt{2\Delta_S}.
\]

For a full-rank Gram matrix the solution is proportional to
`G^+ b`; an exact Gram nullspace is treated separately.  A fit is never used
unless it is full rank, below the condition-number gate, calibrated, improves
or preserves vacuum leakage, and passes the held-out phi/T fidelity gate.
The stored coefficients multiply the unintegrated FuzzifiED
`GetComponent(observable, 1, 0)` terms after fixing the calibration phase:

| N | coefficients `(density_squared, pair_squared)` | rank | condition | selected |
|---:|---:|---:|---:|---|
| 4 | `(-267.816460, 245.340430)` | 1/2 | 1 (nonzero subspace) | raw; fitted pair is non-identifiable |
| 6 | `(-375.169189, 334.946430)` | 2/2 | `7.847e3` | fitted DQCP generator |
| 8 | `(-524.302869, 476.610576)` | 2/2 | `5.417e3` | fitted DQCP generator |

The large coefficient magnitudes are convention dependent; the physical unit
is fixed by the `S -> partial S` matrix element above.

## From Lambda to K and the non-scalar reconstruction

In the energy eigenbasis, the lowering part is selected without using any
target classification:

\[
 \langle j|K_0|i\rangle=
 \begin{cases}
 \langle j|\Lambda_0|i\rangle,&E_j<E_i,\\
 0,&E_j\ge E_i.
 \end{cases}
\]

For a scalar source rotational invariance gives
`K^dagger.K = 3 K_0^dagger K_0`, which is the baseline implementation.
For spin `ell>0`, multiplying every channel by 3 is incorrect.  A fixed
`m=0`, `q=0` matrix element must be converted with its Wigner--Eckart weight.
For `ell' = ell +/- 1`,

\[
 w_{\ell\ell'}=
 \frac{(2\ell'+1)/(2\ell+1)}
 {|\langle \ell 0;1 0|\ell'0\rangle|^2}
 =\begin{cases}
 (2\ell+3)/(\ell+1),&\ell'=\ell+1,\\
 (2\ell-1)/\ell,&\ell'=\ell-1.
 \end{cases}
\]

Therefore the generalized matrix used here is

\[
 K^\dagger\!\cdot K\big|_{\ell}
 =\sum_{\ell'=\ell\pm1}w_{\ell\ell'}
 K_{0,\ell'}^\dagger K_{0,\ell'}.
\]

This reproduces the scalar factor 3 at `ell=0`.  As a numerical regression,
the N=6 tensor-scalar low modes from the generalized calculation are
`0, 0, 3.82184`; the independently computed baseline modes are
`0, 3.6e-15, 3.82635`.  The small difference in the third mode is the larger
source cutoff, not a normalization change.

The generator is an SO(5) singlet.  It preserves SO(5) representation,
particle-hole parity, and the resolved discrete flavour labels.  Its rank-one
`q=0` component flips `R_y`, since an `m=0` spin-`ell` state has
`R_y=(-1)^ell`.  These rules uniquely specify every source/target sector pair.

## Low-N gate audit

Fresh reruns were written to `results/audit_reproduction_nm4` and
`results/audit_reproduction_nm6`.  All reported fit and holdout fields agree
with the canonical artifacts to displayed precision.

| gate | N=4 rerun | N=6 rerun | conclusion |
|---|---:|---:|---|
| Gram rank | 1/2 | 2/2 | N=4 fit rejected; N=6 identifiable |
| condition number | 1 on rank-1 image | `7.847e3` | N=6 below `1e5` gate |
| vacuum leakage raw -> fit | `1.808e-4 -> 3.0e-30` | `2.969e-4 -> 8.552e-5` | N=4 zero is nullspace overfit; N=6 improves 3.47x |
| held-out phi fidelity | `0.999905 -> 0.999823` | `0.999741 -> 0.999612` | passes, but fit is slightly worse than raw |
| held-out T fidelity | `0.999983 -> 0.999936` | `0.999886 -> 0.999783` | passes, but fit is slightly worse than raw |
| selected generator | raw | fitted | gate behaves as designed |

Thus N=8 was permitted only after the N=6 full-rank/conditioning/leakage/
holdout gates passed.  N=4 correctly supplies a failure-mode smoke test, not a
fitted generator.

## Full retest-queue extension

The registered queue currently contains 171 levels at `ell<=3` and
`Delta<5.5`.  The sector planner found a valid zero-weight source and opposite
`R_y` target for every channel:

| N | queue levels | distinct channels | reachable | 72-state cutoff closed |
|---:|---:|---:|---:|---:|
| 6 | 69 | 38 | 38 | 38 |
| 7 | 50 | 34 | 34 | 34 |
| 8 | 52 | 33 | 33 | 33 |
| total | 171 | 105 | 105 | 105 |

There is no representation/spin/parity obstruction in the present queue.  An
unreachable channel would require either no zero-weight copy of its SO(5)
representation or no basis with the same `(P,Z1,Z2,X)` and opposite `R_y`;
the planner records these cases explicitly and never substitutes an energy
label.

Across the 105 canonical channels:

- minimum source and target closure margin above `Delta=5.5`: `1.08816` in
  Hamiltonian-energy units;
- maximum Hamiltonian residual: `9.16e-10`;
- maximum selected-state `L^2` residual: `5.23e-8`;
- maximum selected-state Sp(2) Casimir residual: `6.19e-9`;
- maximum constructed `K^dagger K` Hermiticity error: numerical zero;
- thresholds `0.10, 0.25, 0.50` are all retained in the artifacts.

The 48-state versus 72-state cutoff test leaves 169/171 queue labels stable.
Two unclassified medium-priority rows are explicitly downgraded to cutoff
sensitive: `n6_level_0111` and `n7_level_0091`.  No N=8 row changes label.

The final evidence classification is:

| evidence label | count | interpretation |
|---|---:|---|
| `K_primary_subspace_supported` | 49 | >=0.8 overlap with the low-K2 subspace and cutoff stable |
| `K_descendant_dominated` | 104 | <=0.2 low-K2 overlap with raw K2 above 0.25 |
| `K_mixed_or_threshold_indeterminate` | 16 | substantial mixing or threshold dependence |
| `K_cutoff_sensitive_indeterminate` | 2 | 48/72-state evidence changes |

Among the 64 high-priority rows the split is 15 supported-primary,
40 descendant-dominated, and 9 mixed.  These are finite-size K-subspace
statements, not replacements for exact CFT labels.

## Claims that exceed the evidence

The baseline numerical artifacts are valid, but the following language should
be read conservatively:

1. A near-zero truncated K2 eigenvalue establishes a **DQCP K-primary
   candidate/subspace**, not an exact primary of an exact CFT.  The model is
   pseudocritical and the generator ansatz has only two canonical microscopic
   candidates.
2. `T'` and the higher vector scalar are strongly supported K-primary
   candidates.  Calling them exact primaries without the finite-cutoff and
   finite-size qualifier exceeds the calculation.
3. The fitted generator improves vacuum leakage, but its held-out phi/T
   fidelity and amplitude errors are slightly worse than the raw energy
   density.  It passes the gate because both fidelities remain above 0.999,
   not because every held-out metric improves.
4. Conditions `5e3--8e3` are below the rejection threshold but are not
   numerically benign.  Coefficients are identifiable within the chosen
   two-dimensional ansatz; they are not universal coefficients.
5. The `partial S` calibration state is selected by the nearest expected
   dimension (N=6 mismatch `0.0673`), so that identification is a controlled
   finite-size assumption rather than an exact microscopic theorem.

No contradiction survives these qualifications, so a `max` escalation is not
recommended.

## Artifacts and reproduction

- `dqcp_k_queue_projection.jl`: generalized spin-0--3 K2 calculation;
- `build_dqcp_k_channel_plan.py`: exact-symmetry sector planner;
- `classify_dqcp_k_queue.py`: evidence-only per-level classifier;
- `results/dqcp_k_retest_queue_classified_n6_n8.csv`: all 171 levels;
- `results/queue_n{6,7,8}/`: 72-state channel diagnostics, raw-level metrics,
  and full K2 spectra;
- `results/queue_n{6,7,8}_s48/`: independent cutoff sensitivity;
- `test_dqcp_k_queue_projection.jl`: Wigner--Eckart/unit tests;
- `test_dqcp_k_queue_tools.py`: queue-plan coverage test.

Canonical N=8 example:

```powershell
$env:JULIA_DEPOT_PATH=(Resolve-Path -LiteralPath '.julia-depot').Path
.\.runtime\julia-1.10.12\bin\julia.exe --compiled-modules=no `
  --project=dqcp_reproduction --threads=8 `
  dqcp_reproduction\dqcp_k_projection\dqcp_k_queue_projection.jl `
  --nm=8 `
  --plan=dqcp_reproduction\dqcp_k_projection\results\queue_n8\channel_plan.csv `
  --generator-dir=dqcp_reproduction\dqcp_k_projection\results\nm8_default `
  --states=56 --target-states=72 --num-th=8 `
  --e0=11.403806595130542 `
  --outdir=dqcp_reproduction\dqcp_k_projection\results\queue_n8
```


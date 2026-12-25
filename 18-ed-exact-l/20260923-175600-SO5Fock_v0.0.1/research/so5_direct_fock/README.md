# Direct SO(5) singlet, exact-L Fock prototype

This bounded prototype constructs `Ne=2N, L=2, SO(5) singlet` states in physical
fermion bitstrings. It first couples symplectic singlet pairs with SU(2) CG
coefficients, then removes Pauli-zero and dependent vectors by sparse,
incremental two-pass orthogonalization. The optional `C+` projection is applied
to each coupled candidate. It never constructs a fixed-M singlet basis, a
global `L+` matrix/QR, or a dense ambient `C2`/`H` matrix. `H` acts directly
on accepted sparse target columns; only the final target-coordinate matrix is
dense. The source `models/SO5DQCP/src/angular.jl` supplies the project's CG
convention. All Fock signs and Hamiltonian quartics are evaluated here.
Each `couple` call currently stores every magnetic component `M=-L: L` of
its intermediate multiplet as a sparse dictionary. This is a concrete
intermediate memory and recomputation cost even though no full fixed-M sector
is assembled.

## Validated scope

`N=4, Ne=8, L=2` is the complete bounded case. Deterministic enumeration of
all 170 angular pair-coupling paths produces 125 nonzero final candidates.
Their singlet rank is 6, independently equal to the exterior-power/Weyl
character count. Taking `C+` gives rank 4; on the full six-dimensional
singlet basis, the directly evaluated C matrix has four `+1` and two `-1`
eigenvalues. The in-code character counter verifies the **pre-C** rank only.
The C+ rank uses this numerical C spectrum and the archived independent
signed-trace result; this prototype does not contain a second C-trace counter.
No target rank is used as an early stopping condition.

For `V0=-0.9437`, the four energies are
`[11.258669497628302, 14.325675977214145, 15.624067052678765, 19.804987472478764]`.
They agree to about `1e-14` with the separate occupation-local, fixed-M
construction in
`beta_v0.3.0/research/so5_standalone_20260921/local_N4/standalone_N4.toml`
(outside this worktree). Direct Fock residuals are about `3.84e-14` for Hd,
`9.07e-15` for Hp, `3.99e-14` for their combination, `3.09e-15` for L+,
and `2.19e-15` for C2 in the ten-generator normalization used by the beta
observable. Orthogonality error is `2.54e-15`; C+ error is zero within
floating-point arithmetic. The two simple SO(5) raising actions are below
`1e-15`. `N=2` gives singlet and C+ rank 1. The separate CAR test checks all
16,384 mode/state anticommutators on the eight-mode N2 Fock space.
Projected Hd, Hp and H are each checked for Hermiticity before any
symmetrization; a failing raw matrix raises an error. A regression injects
an antisymmetric component into raw projected Hd and confirms rejection.

Construction and validation are separately timed in the returned records:
`build_target(...)[2].construction_seconds` covers coupled candidate
generation and relation reduction; `validate_target(...).H_action_seconds`
covers direct Hd/Hp column actions; `validation_seconds` covers spectrum and
independent residual checks. These local N4 times make no claim about N8
performance. `stored_fock_states=212` for N4 counts the union of coordinates
actually present in accepted target vectors, not a pre-enumerated Fock sector.

## N8 boundary and next algorithmic step

The same angular path recurrence counts **2,869,716,780** complete paths for
`N=8, L=2`, before Pauli reduction. Exhaustive path enumeration as implemented
here is infeasible for N8. Independent character/finite-group trace work in
`beta_v0.3.0/research/stress_singlet_dimensions_20260921/README.md` fixes
the N8 `Ne=16, L=2, C+` singlet rank at **991** (1,937 before C). An
independent Exact-L/compact C2 kernel in
`beta_v0.3.0/research/so5_exactl_reduction_20260921/cluster_N8/results/reduced/report.toml`
also has rank 991 and next C2 gap 5. Neither is a direct N8 basis or full
N8 spectrum produced by this prototype. The historical 987 count is an
incomplete post-H classification, not a replacement target dimension.

The next implementation should replace path enumeration with a parent-space
pair-CFP recursion. For each pair depth `p` and reachable orbital `L`, keep
only independent orthonormal parent columns and sparse maps keyed by physical
occupancy bitstring, e.g. `Dict{Tuple{Int,Int},Vector{Dict{UInt64,Float64}}}`.
For each allowed next pair `ell`, couple the retained parents into child
channels `(parent_L, parent_index, ell, child_L)`, compute their sparse Gram
columns as they arrive, and immediately discard Pauli-zero/dependent child
states. Cache pair-multiplet coordinate maps once per `ell`; generate only
intermediate `L` values from which final `L=2` is reachable. At the final
layer apply C+ before rank admission. Such a recursion avoids retaining a
full path list, but its N8 cost and numerical completeness must be measured
against the 991 rank gate, separate Hd/Hp leakage and spectral references.
More scalable CFP/overlap recursion may be required if retained sparse Fock
parents still grow too large.

## Run

With Julia 1.11 from repository root:

```text
julia --project=. research/so5_direct_fock/runtests.jl
```

The test imports only Julia standard libraries and the local CG source; it
does not load beta/gamma prototypes or the archived oracle during execution.

## Parent-space recursion milestone

`parent.jl` replaces full angular-path enumeration with independent parent
multiplets keyed by `(pair depth, L)`. It couples each retained parent to each
allowed pair multiplet, performs canonical bitstring CAR expansion, and
orthogonalizes each child against only the existing children in that `L`
block. All `M=-L: L` components use the same rank-reduction coefficients.
Backward angular reachability removes child `L` values unable to reach the
target. Completed `(p,L)` ranks are **hard checked** against a separate
exterior-power/Weyl character calculation at `Ne=2p` in the fixed orbital
shell. `maximum_local_gram_order` reports the largest accepted local block;
no Gram matrix is allocated. `orthogonalization_inner_products` records the
actual local dot-product work. Each completed layer also checks representative
magnetic components of its parent multiplets for normalization and mutual
orthogonality. No known final rank stops the recursion.

The complete N4 parent sequence accepts `2, 9, 16, 6` independent multiplets
at depths 1–4 after `2, 16, 56, 27` candidate channels, respectively (101
total candidates versus 170 full paths in `direct.jl`). The final rank is 6,
then C+ rank 4. Its target projector agrees with the original path
enumerator; four energies and separate Hd/Hp, L+, C2, C+ and H residuals pass
the same checks. The largest local block has six multiplets. The parent
implementation still stores every magnetic component of every retained
parent; it removes redundant paths, not this multiplet-storage cost.

Under a local N6 budget of 60 s, 1,400,000 live Fock dictionary entries,
200,000 entries per candidate, and 5,000 candidates per layer, depths 1–3
complete with exact character-verified ranks `3, 25, 115`. At depth 3 the
parents hold 1,377,632 dictionary entries across magnetic components and
17,000 distinct physical bitstrings; the largest local block has 18
multiplets. Depth 4 stops at the live-entry cap after 42 tested channels and
39 accepted parents, with 1,404,246 entries. Its independent required rank
is 354, so this is an **incomplete** N6 construction; no N6 C+ rank 43 or
spectrum is claimed. The next storage reduction is to retain highest-weight
parent columns and generate other magnetic components on demand, or to move
their coupling/overlap into pair-CFP matrices. That step must be validated
against each layer's character ranks before approaching the N8 rank-991 gate.

`parent_probe.toml` records each layer's candidate/accepted counts, Fock
support, maximum local block order, dot products, wall time, and process RSS
high-water mark. Its N4 timing comparison is one warm local run: parent
construction 0.042 s and path construction 0.065 s. These small timings are
not evidence of an N6 or N8 speedup. RSS values are cumulative process
high-water marks and include Julia runtime/compilation; they are not
per-layer allocations. For the bounded N6 probe the process high-water mark
reaches about 516 MB. The standard N6 regression disables the deadline and
uses the 1.4-million-entry cap as its deterministic stop. The separate saved
diagnostic probe retains a 60 s cap. Reproduce with:

```text
julia --project=. research/so5_direct_fock/parent_tests.jl
julia --project=. research/so5_direct_fock/parent_probe.jl
```

## Highest-weight-only storage experiment

The uncorrected measurements in this subsection use `purify=false`.
`highest.jl` now defaults to the matrix-free ambient purification described
below.

`highest.jl` keeps only the (M=L) sparse Fock component of each independent
parent. While processing one parent, it obtains the magnetic components needed
by reachable child channels using physical orbital `L-` with the exact
`sqrt((L+M)(L-M+1))` ladder factor, then releases them before the next parent.
Only the child's highest component is coupled and admitted by local two-pass
orthogonalization. The implementation keeps the independent per-layer
character gate and checks representative normalization and raising/lowering
covariance across generated components. It does not make a fixed-M ambient
basis or global QR.

N4 completes: every layer rank matches the all-M mode, the C+ projectors
agree, and the four energies plus separate Hd/Hp/H, L+, C2, C and
orthogonality checks pass. A direct N4 pair multiplet agrees with its
ladder-generated components for every (M). At the last N4 layer,
highest-only storage holds 1,180 Fock entries versus 6,820 in the all-M
mode. `highest_tests.jl` contains these regression checks.

The bounded N6 highest-only probe uses 120 s, 4 GiB process RSS, 2 million
live-plus-staged entries, 400,000 staged parent entries, and 120,000 entries
per child. It finishes deterministic channel enumeration through pair depth
4: all 354 reachable multiplets match the exact character ranks. At that
point only 1,217,044 highest-weight entries are retained and peak staged
parent size is 14,316 entries. The all-M mode, under its separately recorded
1.4-million-entry cap, stops in depth 4 after 39 accepted parents. These
different stop points preclude an end-to-end N6 speed comparison.

**N6 depth 4 does not pass the ladder gate.** The first failing layer's worst
recorded spot is `(depth=4, L=4, parent index=50, M=-4)`: raising covariance residual
`1.62695e-5` versus the `2e-8` limit. The maximum accepted highest-weight
`L+` error in that layer is `3.60572e-9`, and its minimum accepted rank
residual is `0.0185`. `highest.jl` returns `complete=false` with
`ladder_stop`; the fourth layer is a **character-matched candidate set**, not
a validated parent layer. Only depths 1–3 pass both character and ladder
checks. No N6 C+ rank or spectrum is claimed.

`ladder_diagnostic.jl` replays the failing vector. Repeating the lowering at
256-bit precision **from the same Float64 highest vector** gives covariance
residual `1.626949859e-5`, close to Float64 `1.626949658e-5`; the final
lowered components differ by only `3.44e-13`. Thus ordinary arithmetic or
the `1e-14` pruning inside the lowering loop does not explain this failure.
The stored highest vector already has `L+` residual `1.0446e-9`. A small
higher-L contaminant amplified under repeated lowering is a plausible cause,
but this diagnostic does not identify whether it came from CG coupling,
parent materialization, or rank reduction. The next physics step is a local
highest-weight correction or higher-precision parent construction, followed
by the same layer-4 ladder and character gates. The next memory step, after
that correction, is to measure depths 5–6 under the existing caps; dimension
43 and a spectrum are not established here.

`highest_probe.toml` records both modes' per-layer candidates, products,
retained/staged Fock entries, time and process RSS high-water marks.
`ladder_diagnostic.toml` preserves the focused precision comparison. Both
are single local runs, and their process RSS values are cumulative high-water
marks. Reproduce with:

```text
julia --project=. research/so5_direct_fock/highest_tests.jl
julia --project=. research/so5_direct_fock/highest_probe.jl
julia --project=. research/so5_direct_fock/ladder_diagnostic.jl
```

### Where the N6 defect first grows

`onset_diagnostic.jl` records every candidate's normalized `L+` residual
before admission, after each of two local Gram-Schmidt passes, and after
pruning, together with the covariance of every temporarily materialized
parent. The 2,607 chronological events are in `onset_diagnostic.csv`; the
small `onset_diagnostic.toml` selects the first relevant cases. Near-null
**rejected** candidates can have large relative residuals after subtraction;
they do not establish an onset in the retained physical basis.

Among **accepted** states, the first residual above `1e-10` occurs at depth
4, source `J=1`, parent 10, pair `ell=3`, target `K=2`, child candidate 85
(accepted index 20). The staged parent at `M=-1` has raising covariance
`1.5367e-10`; the raw child has `L+` ratio `1.5954e-10`, rising to
`1.7119e-10` after two Gram-Schmidt passes. At the later failing target
`K=4` parent index 50 (candidate 296 from source `J=3`, parent 6,
`ell=3`), the raw child ratio is only `2.2931e-13`, but it rises to
`1.0446e-9` after the first pass and remains there after the second pass and
pruning. Its rank residual is `0.03147`, so it is an accepted independent
state. This identifies propagation through subtraction against earlier
accepted columns, while the earliest recorded parent-stage covariance error
precedes it. It does not establish the original source of that parent error.

`cg_diagnostic.jl` recomputes the **parent-pair coupling** CGs for the first
accepted drift channel with 256-bit factorial arithmetic, keeping the same
Float64 parent and pair Fock inputs. The largest CG change is `1.67e-16`;
the raw `L+` ratio changes from `1.5954122618e-10` to
`1.5954120538e-10`. Thus these coupling CG entries do not explain that
onset. This focused test does not rule out errors in earlier CG use or other
sources. A minimal next correction to test is local highest-weight
purification after rank admission, preserving the `(p,L)` and character
gates; any correction must also pass the same N4 projector and separate
Hd/Hp checks before N6 is extended.

```text
julia --project=. research/so5_direct_fock/onset_diagnostic.jl
julia --project=. research/so5_direct_fock/cg_diagnostic.jl
```

## Matrix-free ambient highest-weight purification

`project_highest.jl`, included by `highest.jl`, corrects each accepted highest
column after local Gram-Schmidt. For `v` at orbital `M=K`, it solves
`(L+ L-) y = L+ v` by sparse matrix-free conjugate gradients in the physical
Fock `M=K+1` coordinates and sets `v_clean = v - L- y`. Both operator actions
use bitstring CAR signs. The solve has explicit operator-residual,
positive-curvature, stagnation, time, RSS and sparse-entry gates. The cleaned
vector is reorthogonalized locally and must retain the same `2e-8` `L+` and
orthogonality gates. No global fixed-M matrix or QR is formed. Purification
is the default; `purify=false` preserves the uncorrected reference mode.

On the previously failing N6 depth-4 `L=4` parent 50, 12 CG iterations
reduce `L+` from `1.0446e-9` to `6.18e-16`; the explicit
`||(L+ L-)y - L+ v||` is `3.97e-24`. The `M=-4` ladder residual falls from
`1.62695e-5` to `5.58e-12`. The Fock correction norm is `1.05e-10`, and
particle number, magnetic weight, SO(5) simple-root residuals and overlap
with earlier block vectors remain within the recorded gates. See
`projection_diagnostic.toml` for the focused check.

With purification after **every** accepted parent, N4 again passes all
character and ladder gates, matches the all-M C+ projector and archived
four-level spectrum, and passes separate Hd/Hp/H, L+, C2, C and
orthogonality checks. `highest_tests.jl` and `purified_probe.toml` retain
those results. A bounded N6 run (120 s, 4 GiB RSS, 2 million live-plus-staged
entries) completes all 354 depth-4 parents with exact per-L characters;
its worst ladder residual is `2.13e-11`. It stops at the depth-5 entry cap
after 68 parents. Depth 4 is thus validated in the corrected mode.

A second bounded run allows 8 million live-plus-staged entries and stops its
construction loop at the 120 s time cap after accepting 477 depth-5 parents.
`p5_certificate.jl` then spends at most 60 s independently checking that
**each** reachable `L=1,...,7` block equals the exact exterior-character
dimension `[44,48,78,72,88,72,75]`. It checks all 477 columns: correct
`Ne=10` and orbital magnetic weight, maximum `L+` residual `4.51e-14`,
maximum pairwise highest-weight orthogonality error `6.44e-15`, and maximum
required lower-component ladder residual `2.07e-11`. The strengthened gate
also verifies that depths 1–4 passed their character and ladder checks,
every occupied Fock key has internal charge `(q1,q2)=(0,0)`, and both SO(5)
simple-root actions on **all 477** columns are below `2e-8`: maxima
`1.1371e-8` and `4.3089e-9`, respectively. The first root has a relatively
narrow 1.76-fold margin; its worst vector is `L=7`, accepted index 75
(also the worst vector for root 2), and should be monitored in any larger
calculation. `p5_certificate.jl` fails after writing its report if any
hard gate fails. These
checks and the
independent exact dimension upper bounds certify the **depth-5 singlet
exact-L span at the stated numerical tolerance**, despite the unfinished
channel enumeration. The saved `p5_certificate.toml` records build time
120.18 s, validation time 26.69 s and process RSS high-water 610 MB.
It does not construct or validate depth 6, the C+ rank 43, Hd/Hp closure,
or the N6 spectrum.

The next construction step may stop a layer once every reachable `L` block
has the independent character rank **and** each retained vector has passed
the symmetry and independence gates; matching a total rank alone is
insufficient. Then advance to depth 6 under an explicit budget and compare
the final C+ projector and full spectrum with the archived Fock/Exact-L
oracle. Reproduce the corrected measurements with:

```text
julia --project=. research/so5_direct_fock/projection_diagnostic.jl
julia --project=. research/so5_direct_fock/purified_probe.jl
julia --project=. research/so5_direct_fock/p5_certificate.jl
```

## N6 complete physical target

`highest.jl` can stop depth 5 once **every** reachable angular block has
the independent exact character rank and `certify_full_layer` passes all
477 parents' Ne/M/q00, both unpruned SO(5) roots, L+, orthogonality and
lower-component ladder checks. In the complete run, this occurred after
1,174 depth-5 channels; depth 6 then exhausted all 885 target-coupling
channels. The direct physical Fock construction gave `Ne=12, L=2` SO(5)
singlet rank **78**, and C+ rank **43**. No fixed-M singlet basis, global
L+ QR, or global dense C2/H was constructed.

At `V0=-0.9437`, the complete 43-level spectrum agrees with the independent
occupation-local fixed-M oracle
`beta_v0.3.0/research/so5_standalone_20260921/local_N6/standalone_N6.toml`
to a maximum absolute difference of `2.0961e-13`. The first and last
energies are `13.234334675487142` and `34.20516017591174`.
Full physical Fock residuals are Hd `2.8510e-12`, Hp `1.2917e-12`,
combined H `2.7188e-12`, L+ `2.9080e-13`, C2 `1.3264e-12`, C+ zero and
orthogonality `7.9871e-14`. Both projected Hd and Hp were checked for raw
Hermiticity **before** symmetrization. Every target vector passed Ne12/M2/q00
and both SO(5) simple-root checks. `n6_physics.toml` stores all 43 energies,
the full gate values, per-layer counts and oracle path. The bounded local run
took 247.9 s with process RSS high-water 818 MB; these are single-run
resource observations, not N8 performance evidence. Reproduce with:

```text
julia --project=. research/so5_direct_fock/n6_physics.jl
```

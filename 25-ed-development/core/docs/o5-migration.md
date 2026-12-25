# O(5) six-flavour model and initial M-scheme bridge

The M-scheme example below records the initial bridge. The package also provides native general L/M spaces, tensors and N8 matrix preparation; see [native Exact-L](o5-exact-l.md) and [N8 results](exact-l-n8-report.md).

`models/O5Vector` is an ordinary Julia package. It prepares matrices and raw
insertions; the common `FuzzySphereCore` owns solving and state contractions.
There are no runtime includes of old worktrees and no copied legacy source files.

The model has five vector flavours and one singlet flavour, `Nf=6`, `Ne=Norb=N`,
and radius squared `R²=N`. Its sole affine convention is

```math
H(U_1,h_1)=H_{\rm density}-U_1H_{\rm gradient}+h_1H_{\rm field}.
```

Here `H_density=∫n†n`, `H_gradient=∫Σₐvₐ†∇²vₐ`, and
`H_field=Σₘc†ₘ₆cₘ₆`; the Laplacian eigenvalue is `-l(l+1)/N`.
The weight-basis transform is `[1 1; i -i]/√2` on flavours `(1,2)` and `(3,4)`.
Sector labels are `q1=n1-n2`, `q2=n3-n4`, parity of vector occupancy,
and the eigenvalue of `Ry(π)`, with `Lz=0` throughout. `C2(vector)=2`,
`C2(A2)=3`, and `C2(T2)=5`, following the original `2GetC2Terms` normalization.

```julia
using O5Vector, FuzzySphereCore
terms = model_terms(4)
source = prepare(4; terms)
target = prepare(4; ry=-1, terms)
theta = (U1=0.197, h1=-0.0985)
s = lowest_states(at(source.family, theta); nev=6, tol=1e-9)
t = lowest_states(at(target.family, theta); nev=6, tol=1e-9)
field = transition(source.space, target.space; channel=:field, l=1, terms)
density = transition(source.space, target.space; channel=:density, l=1, terms)
field_elements = matrix_elements(field, s, t)
density_elements = matrix_elements(density, s, t)
```

Adding the second insertion reuses both eigensystems. `transition` produces
target-by-source complex matrices. It exposes raw spherical-harmonic components,
not CFT-normalized OPE coefficients. The Cartesian vector components are available
with `channel=:vector, component=1:5`; between `00p` and `10p`, the zero-angular-
momentum components satisfy `v₂=-i v₁`. This provides a nontrivial complex-phase
test in addition to the field insertion. Only `m=0` is accepted by these `Lz=0`
spaces. The density `l=1,m=0` matrix vanishes here because it is proportional to
total `Lz`; it is a selection-rule check, not a nonzero OPE prediction.

## Function-level provenance

| New function | Source examined | Retained physics and changes |
|---|---|---|
| `matrix_unit`, `model_terms` | `ac27cbe:dqcp_reproduction/o5_run/o5_vector_scan.jl`, `mat_one` and the term-definition part of `build_workspace`; `7e0a637:.../O5NativeExactLFullCPU.jl`, `_fuzzified_terms` | Six-flavour matrices, density, gradient, field and Casimir normalization. Rewritten as explicit input/output functions with radius and angular direction passed by keyword. |
| `Sector`, `build_space` | `ac27cbe` `build_workspace`; `7e0a637` `O5SectorKey` definitions | Same Cartan charges, parity and Ry conventions. Build only the requested sector; no entire-sector scan or Weyl table. |
| `affine_hamiltonian` | `7e0a637` O5 Hamiltonian coefficients and root design's `HU=-H_gradient` | One authoritative coefficient map `[1,-U1,h1]`, ordinary sparse matrices handed to common core. |
| `sparse_operator` | Installed FuzzifiED 1.3.0 `Operator`/`OpMat` API | New bridge. Native row indices are canonicalized through triplets before Julia CSC algebra; lower Hermitian storage is expanded once. |
| `prepare` | New orchestration from the planning documents | Explicit reuse of term bundle, basis, affine matrices, L2 and C2. |
| `transition` | Installed FuzzifiED 1.3.0 `GetDensityObs`/`GetComponent` API; old six-flavour matrices | New rectangular assembly preserving complex phases; `GetComponent` takes physical l,m, not doubled labels. |

No old launcher, receipt, qualification or release policy is part of this package.
FuzzifiED 1.3.0 remains the generic configuration and operator assembler. This is
an M-scheme slice with Ry resolution and measured L2/C2, not a migration of the
native recoupled exact-L implementation. Native exact-L and direct K remain
future model work; the adapter sources were consulted for signs and conventions.

## Executed comparison, 2026-09-14

An isolated temporary oracle evaluated only the original `build_workspace`
function extracted from Git `ac27cbe` plus its small `mat_one` helper. The full
old program was not loaded. It built the same `00p` bases independently and
compared native `Matrix(OpMat(...))` against each new affine matrix. The normal
test suite uses the resulting numerical references and never reads donor trees.

| N | 00p / 00m dimensions | density difference | gradient difference | field difference |
|---|---:|---:|---:|---:|
| 4 | 78 / 64 | 1.36e-15 | 4.22e-15 | 0 |
| 6 | 4450 / 4322 | 3.65e-14 | 3.60e-14 | 0 |

Differences are Frobenius norms. L2 and C2 matrices agreed below `1e-11` for both
sizes. A second independent solve assembled the original combined term list and
used FuzzifiED's native ARPACK `GetEigensystem` at tolerance `1e-11`. After sorting
its output, the six energies agreed with the common solver to `5e-16` (N4) and
`2.7e-14` (N6). At `(U1,h1)=(0.197,-0.0985)`, the first six `00p` energies are

| N | E1 | E2=E3 | E4 | E5 | E6 |
|---|---:|---:|---:|---:|---:|
| 4 | 0.137858785622 | 0.226816021145 | 0.244404362118 | 0.348450854191 | 0.351901756053 |
| 6 | 0.244164376119 | 0.313114222508 | 0.331660386821 | 0.412577974545 | 0.415365400009 |

The corresponding `(L2,C2)` are `(0,0),(0,5),(0,5),(0,0),(6,0),(6,5)`.
Maximum solver residuals were `3.66e-16` (N4 dense) and `9.18e-10`
(N6 iterative). N6 residual convergence alone does not certify an entire
multiplet census. The six-state field transition norms were `0.13205689385`
and `0.09613144297`. Both adjoint-direction defects were zero.

An importer regression was found and fixed during this comparison: directly
wrapping unsorted native row indices as a Julia CSC matrix made sparse addition
and diagonal access inconsistent with `mul!`. Canonical triplet assembly restores
agreement between the common affine action and explicit H to `1.12e-16` at N4.

The dedicated `test/o5.jl` passed 33 assertions in 14.2 seconds after package
loading. It checks both sizes, reference energies, L2/C2 subspace action,
canonical storage, affine sign, solver residuals, nonzero field insertion,
adjoint direction, density selection rule and the complex vector phase.

Representative single runs on this Windows host, BLAS/native assembly threads=1:
N6 term preparation 0.14 s, source affine plus observables preparation 0.31 s,
source solve 1.13 s, target preparation 0.30 s, target solve 0.33 s. Adding field
assembly and contraction took about 0.00123 s and 0.00011 s. These are illustrative
warm-process timings, not a repeated performance benchmark or claimed speedup.

The tested Julia is 1.11.7. The installed package depot contains FuzzifiED 1.3.0
and its Windows DLL. `--compiled-modules=no` avoids this host's Julia precompile
pipe failure. All model calls pass numeric type, normalization and thread count
explicitly; they do not change FuzzifiED globals. Use the root project to resolve
dependencies, rather than a donor project manifest, for normal runs.

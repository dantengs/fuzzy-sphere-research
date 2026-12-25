# N=10 KK backend: L=1 source, all available angular targets

Base: `Zhou_v0.0.3-freeze` commit `5415431`; the frozen N10 spectrum is
18 blocks, 610 eigenstates at `g=0.9437`. This report extends the validated
`L=0→1` slice in `REPORT_20260924.md`. It uses all six `L=1` source blocks
(207 saved states) and the available `L′=0,1,2` targets. Each
`(sA,sB,L1→L′)` component has an immutable, SHA-bound checkpoint.

The same two-candidate generator coefficients reproduced from September 5
are used without refitting:
`[-678.848139000925,647.4376803695179]` for density² and symplectic pair².
SO3lver stores reduced matrix elements after division by Clebsch-Gordan
coefficients. Summing the three vector components gives weights
`(2L′+1)/(2L+1)`, hence **1/3, 1, 5/3** for `L=1→L′=0,1,2`.

## Physical gates

- The production rank-one `CoupleDecomps` expanded to the old four-flavor
  Fock operator terms for every `q=-1,0,+1` at N4/N6; the largest relative
  coefficient error was `5.89e-16` (Job2914).
- For `L1→L2`, the N4/N6 singlet `∂S→stress` candidate matrix elements,
  multiplied by `CG(1,0;1,0|2,0)=√(2/3)`, agreed with independent old Fock
  values to `5.3e-16` (Jobs2910/2911).
- `L1→L0` reduced amplitudes obeyed
  `R_{0←1}=-√3 R_{1←0}*` at N4/N6 to `1.7e-18` (Job2912).
- `L1→L1` is nonzero; N4/N6 candidate reduced matrices were Hermitian to
  `1.4e-16` (Job2913). The pinned CG coefficients passed an independent
  numerical check for the stated weights.

N10 pilot Job2915 passed input H/C2, image-Gram, `L1→0` adjoint, and
`L1→1` Hermitian gates for `(0,0)`. Job2916 reused those components and
computed the other 15. Independent `validate_spin1.jl` accepted all 18
components and six-pair summary. The maximum input H and C2 eigenstate
residuals were `8.8423e-9` and `2.3486e-8`; every candidate-image Gram
matrix was positive within the numerical gate.

| Pair `(sA,sB)` | L1 source states | L′=0/1/2 target states | C2 groups: projected / no low mode / no common energy window / missing same-C2 target |
| --- | ---: | ---: | ---: |
| `(0,0)` | 32 | 32 / 32 / 33 | 1 / 3 / 1 / 1 |
| `(0,1)` | 36 | 41 / 36 / 33 | 3 / 0 / 0 / 1 |
| `(0,2)` | 33 | 34 / 33 / 33 | 2 / 0 / 0 / 0 |
| `(1,1)` | 32 | 33 / 32 / 32 | 2 / 2 / 2 / 1 |
| `(1,2)` | 40 | 32 / 40 / 33 | 3 / 0 / 0 / 1 |
| `(2,2)` | 34 | 33 / 34 / 34 | 3 / 1 / 1 / 1 |

These are **finite saved-window** K² matrices. For example, the `(0,0)`,
`C2=0` common energy window contains one spin-one source state with
`K²=5.668659714760152`, whereas `(0,0)`, `C2=2` has one eigenvalue
`0.000100275655913862`. Some higher states have target-image capture near
zero, and five C2 groups have no same-C2 L2 target in the saved window.
Neither a small finite-window eigenvalue nor a missing target establishes a
conformal-primary label. The per-channel matrix, projected energies,
Hamiltonian mixing residual, target ceiling, and uncaptured image norms are
serialized in `results/n10_spin1/summary.ckpt`.

The old September 5 work supplied a strict comparator for the `L0→1`
singlet channel, not for every `L1` channel here. The small-N Fock gates and
N10 internal identities establish the operator convention; high-energy
window truncation and Casimir-only representation matching remain visible.

The `L=2` source still lacks its `L′=3` target. Any subsequent `L2→L1/L2`
calculation is a lower bound, never complete `L2` KK projection. This report
does **not** claim complete KK classification of all 18 blocks.

## Receipt and artifact

Job2915: 1:43.68 wall, peak RSS 5,591,840 KiB, exit 0.
Job2916: 7:02.30 wall, user CPU 10,132.67 s, system CPU 471.99 s,
peak RSS 10,380,892 KiB, exit 0. The corrected generator and frozen
eigenstates were read on isolated `example-node-384-2`; the remote root is
`/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/n10_spin1`.
The 18 component payloads and pilot/full summaries are archived locally
under `results/n10_spin1/`. All 18 component SHA manifests were verified
after copying. Full summary payload SHA-256:
`cd9fb8ce891aba4434ece72bcac304beb90f53389a68ca5442c36dbee94855d1`.

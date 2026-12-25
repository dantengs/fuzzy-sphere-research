# N=11 SO(5) DQCP paper OPE at the approved same-g point

## Inputs and scope

The approved coupling is `g*=0.9753477137817606`. The read-only input is the
18-block `Zhou_v0.0.3` run at
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40`.
The independent output root is
`/nfs/work/researcher/ZhouOPE_N11_phi_20260924`. No frozen Hamiltonian block was
recomputed. The half-integer `(sA,sB)=(1/2,1/2)`, weight-(1,1) `L=0,1`
blocks needed for φφJ are new and separately checkpointed.

This run computes the **specific Γ² local-density edges needed for the four
paper-normalized φφ channels**. It is not the full 18-block, 84-edge raw
density atlas. The density is `GetDensityObs(N,4,Γ²)` in the September
convention, equivalent after frozen flavor reordering to `n_A−n_B`; its
observable radius is `R²=N=11`.

## Independent dimension and resource gates

Two integer calculations gave identical half-sector dimensions. The first
decomposed each segment's occupation-number character into spin-1/2 and
orbital angular momentum irreps before coupling. The second convolved both
spin-1/2 segment weight characters and extracted the composite `L` directly
by finite difference. They also reproduce N=4 `(10,22)`, N=6 `(180,508)`
and N=10 `(394570,1172134)` at `L=(0,1)`. At N=11 they give
`L=0: 3,274,744`, `L=1: 9,750,284`, `L=2: 16,011,464`.
Frozen `BuildSegSpaces`/`BuildCompSpace` independently confirmed the N=11
`L=0,1` dimensions. The half segment payload is 1,960,889,839 bytes and
has SHA-256
`35ad002388c5affa7dbeff436a355f9d81dbe1393c4220a00253976684045d14`.
The segment stage used 244.90 s wall and 30,240,504 KiB peak process RSS
on example-node-384-3 (Job 2974).

The N=11 model script was rerun as a low-N physics gate using the pinned
package. At N=4 it gives `fφφJ=0.7343328726998967` and
`fφφT=1.101456463881861`; at N=6 it gives
`fφφJ=0.7504299632109123` and `fφφT=1.151548928698046`.
These reproduce the independent September references within `6e-14` and
pass H/C₂ residuals below `4e-12`. The two gate CSVs are saved locally.

## Integer-sector finite-size OPE

Every frozen eigenvector used below passed payload/index SHA, run metadata,
dimension, energy, norm and H/C₂ residual checks. The absolute vacuum-to-φ
density matrix element is `0.25350438455428614` at `R²=11`. Group/spin
factors are the same as the N=10 same-g verified implementation.

| Channel | Matrix element | Factor | N=11 finite-size estimate |
| --- | ---: | ---: | ---: |
| φφS | `+0.049759703988651011` | `1` | `0.19628735051718732` |
| φφT, internal SO(5) 14 tensor | `−0.26993619223410442` | `√5/2` | `1.1905034236077536` |
| φφ spacetime stress tensor | `+0.024441057646576239` | `√(15/8)` | `0.13201861011054053` |

State identities are vacuum `s0_s0_L0#1` (E=13.907015245143073, C₂=0,
P=+), φ `s0_s0_L0#2` (E=14.843172891728013, C₂=2, P=−), internal T
`s0_s0_L0#3` (E=16.23878498341567, C₂=5, P=+), S `s0_s0_L0#5`
(E=18.404368219571314, C₂=0, P=+), and stress `s0_s0_L2#2`
(E=18.688167513632916, C₂=0, P=+). The largest target-state exchange
parity residual is `1.59e-14`. Rank-0 density Hermiticity error is
`5.55e-17`; the largest pure-parity forbidden rank-0 element is `3.84e-10`
against a `1e-7` gate.

The two 41×41 reduced-density edge tables and their hashes are under
`ope_route/results/n11_gstar/edges/`. The paper-channel CSV, JSON and
integer parity audit are in `ope_route/results/n11_gstar/`.

## Half-integer φφJ and cross-check

The `L=0` checkpoint has dimension 3,274,744, 16 saved states and an open
energy-window boundary gap `0.1023615282070729`. Its maximum H and C₂
residuals are `4.04e-10` and `1.86e-9`. Job 2981 used 1,960.07 s wall
and 43,291,208 KiB peak process RSS. Payload SHA-256 is
`daa8f4059ea21f1a002666523a331c210ad4184db11f14e33eb8c41ab6a807d6`;
index SHA-256 is
`57b57ca20d6483133ba8b6ab529c3c8462fd23e0d2f354b7a2f40361892083ae`.

The initial L=0 parity audit (Job 2983) **failed** because it copied the
N=10 *raw segment-swap* signs `φ11:−`, `T_F:+` to odd N. Its original script
and failure log were preserved. The library's `PermFirstSecondSegs` is an
angular-coupled segment-space swap. It is not by definition the four-flavor
Fock-space flavor permutation `X=GetFlavPermQNOffd(N,4,[2,1,4,3])`.
At N=5, independent same-g four-flavor/two-segment state comparisons found
vacuum `X/Praw=+/+`, half φ11 `−/+`, half T_F `+/−`, with same-state
energy differences below `6.5e-14`; the corresponding four-flavor/segment
local tensor matrix elements agree within `4.83e-16`. The independent
evidence CSVs have SHA-256
`b2d5cd4f28d1597fc26bc35aef2c2924582e1c4c912aefefe3267e7d1ff372a2`
and `6bd56cb9f9a74beac2e9ecb132fbce56707db3abf8d3b050e288624224c8d0d6`.
Independent N=5 and N=7 two-segment
calculations repeat half `φ11:Praw+`, `T_F:Praw−`. Thus the validated
mapping **for these odd-N half weight-(1,1) targets** is `X=−Praw`; it
must not be applied to every sector.

The corrected Job 2993 passed and atomically saved a 16-state parity CSV
(SHA-256
`11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546`).
The φ11 target is `L0#1`, E=`14.843172891728035`, C₂≈2,
`Praw=+1`, `X=−1`, exchange residual `1.73e-15`. The internal tensor
`T_F` target is `L0#2`, E=`16.238784983415687`, C₂≈5,
`Praw=−1`, `X=+1`, exchange residual `2.78e-14`.

The `L=1` checkpoint has dimension 9,750,284, 16 saved states and an open
energy-window boundary gap `0.22454264330403717`. Its maximum H and C₂
residuals are `4.55e-10` and `3.08e-10`; Job 2986 used 2,260.90 s wall
and 43,280,356 KiB peak process RSS. Payload SHA-256 is
`9ca4beba010c6046d1b9f54853bc4e1fe7c9402add5433173e4efd61166ebe69`;
index SHA-256 is
`8b30ce62c825eb9f2f7e4253b705494a14d8bbb55d2b0fd516b25a0dbc8a4c4d`.

An additional same-g N=5 comparison with the true four-flavor Fock `X`
established the current J11 mapping: E=`10.069494469769404` in the
four-flavor sector versus `10.069494469769408` in the two-segment sector,
`X=+1`, `Praw=−1`. This validates the absolute odd-N J character separately
from φ and T_F. N=11 Job 2984 then passed for J11 `L1#2`,
E=`17.09444752526437`, C₂≈3, `Praw=−1`, `X=+1`, exchange residual
`5.80e-14`. Its 16-state CSV SHA-256 is
`b8d1623ab80df52e2f92f776bea23bfb9002ffb2f19a0708359a4de33521cd0e`.

Job 2985 then applied the same Γ² local density at `R²=11` using the
integer-sector normalization `|M₀φ|=0.25350438455428614`. Its signed
forward reduced current amplitude is `−0.11123076459318172`; the converted
reverse `m=0` amplitude is `+0.1112307645931818`, with conjugacy mismatch
`8.33e-17`. The paper factor `√3` gives
**`fφφJ=0.759976345098946`**. Its half-integer internal-tensor rank-0
amplitude is `+0.21340329759320886`; the factor `√2` gives
`fφφT=1.1905034236077674`, independently agreeing with the integer
T_G result `1.1905034236077536` to `1.38e-14`.

The Job 2985 measurement used 213.51 s wall and 19,586,312 KiB peak RSS.
Its immutable CSV is
`/nfs/work/researcher/ZhouOPE_N11_phi_20260924/checkpoints/n11_half_weight11/paper_phi_phi_J.csv`
with SHA-256
`4b4b4b5c60c0defb191684ff34506432cc7bbe70ba4595cd400a02cc6aca2b12`.

## Final four-channel table

| Paper-normalized finite-size channel | N=11 at g* |
| --- | ---: |
| φφS | `0.19628735051718732` |
| φφJ | `0.759976345098946` |
| φφT, internal SO(5) 14 tensor | `1.1905034236077536` |
| φφ spacetime stress tensor | `0.13201861011054053` |

These are same-coupling, finite-size N=11 values. The old N=10 results
serve only as a trend comparison, not as an N=11 validation target. Other
three-point coefficients require distinct calibrated local insertions and
are handled in separate singlet/tensor routes.

## Jobs, memory and receipts

All primary eigensystems and matrix elements were calculated on separate
EPYC nodes after checking Slurm availability. L0 ran on example-node-384-3;
L1 ran concurrently on example-node-384-4. Memory values below are peak
process RSS, as printed by `/usr/bin/time`.

| Job | Work | Wall seconds | Peak RSS KiB |
| ---: | --- | ---: | ---: |
| 2974 | Half segment and both dimensions | 244.90 | 30,240,504 |
| 2981 | Half L0 H/C₂ and eig | 1,960.07 | 43,291,208 |
| 2986 | Half L1 H/C₂ and eig | 2,260.90 | 43,280,356 |
| 2985 | Rank-0/rank-1 Γ² and J/T ratios | 213.51 | 19,586,312 |

All eig checkpoints were written as atomic directories with separate
SHA-256 payload and index receipts. Job 2982 subsequently loaded the L1
checkpoint read-only and reconfirmed the identity and vector shape.
The local archive is `ope_route/results/n11_gstar/`. It contains the
integer anchor tables, four-channel outputs, low-N gates, both corrected
half parity tables, and half-checkpoint payload/index receipts. The original
Job 2983 failure log and its exact source were retained for the parity
correction audit.
The combined four-channel CSV has SHA-256
`6c3bcd2f2d565c406080be13b984675944e8aaa2cfb8109a27c30f93f2e4ba78`.
The local `archive.sha256` lists 33 files and passed a fresh full-file hash
verification; its own SHA-256 is
`fc9a9e5825827289e0abbe369a37ef871e93c7acda7db7dbec03978997731135`.

# N=10 L=2 complete-image upper bound: `(sA,sB)=(0,0)` pilot

The historical KK definition first retains only target eigenstates with
`E_target < E_source−1e−10`, then forms `K²`. Applying the local rank-one
generator to the entire L3 basis gives `Λ†Λ`, which also includes energy
raising components. It cannot replace the old lowering K².

For a mathematically valid bracket on the **saved L2 source subspace**, the
pilot used all three *complete* angular target bases, L′=1,2,3:

`G_lower = saved-state energy-lowering K²` and
`G_upper = (3/5)Λ₁†Λ₁ + Λ₂†Λ₂ + (7/5)Λ₃†Λ₃`.

Here each `Λ_l` maps into the entire corresponding SO3lver CompSpace, with
no target eigenvector truncation. Therefore
`G_lower ⪯ K²_true ⪯ G_upper` on the chosen saved-source subspace, and
`G_upper−G_lower` must be positive semidefinite.

N4/N6 direct old four-flavor Fock all-`q=-1,0,+1` image Grams matched
the SO3lver weighted L′=1,2,3 candidate Grams to
`1.73e-18`/`5.42e-19` (Jobs2929/2932). The N10 pilot Job2934 then
processed `(0,0)` only, with complete target dimensions
`[469958,773826,1048210]` and 33 saved L2 source states. Independent
`validate_upper.jl` accepted the three SHA checkpoints, candidate image
norms against the prior L1/L2 components, Gram positivity, and every
same-C2 Loewner difference.

At threshold `0.25`, the four comparable C2 groups span 27 saved-source
dimensions. The lower bound already guarantees 17 eigenvalues above
threshold. The upper bound certifies **zero** eigenvalues below threshold;
10 remain undecided. The smallest eigenvalue of the full upper Gram is
`21.40756697031268`, far above `0.25`. The large energy-raising image
therefore makes this upper bound ineffective for identifying low KK modes.
No six-pair upper-bound run was submitted under the information gate.

The old-convention complete K² still requires an L3 **energy** projector,
using verified L3 eigenstates to the required same-C2 window or an
independently validated equivalent spectral filter. The one-pair upper
pilot does not classify any additional primary and is retained only as a
rigorous no-go cost/physics receipt.

Job2934: 1:55.76 wall, user CPU 3224.72 s, system CPU 34.94 s,
peak RSS 5,989,364 KiB, exit 0 on isolated `example-node-384-2`.
The three component payloads and pilot summary are archived at
`results/n10_spin2_upper/`, each hash verified after copy. Summary
SHA-256: `1b6b3c816ccbf907f321521686314401760f162b6cfe5ba20d020653d48e65b0`.

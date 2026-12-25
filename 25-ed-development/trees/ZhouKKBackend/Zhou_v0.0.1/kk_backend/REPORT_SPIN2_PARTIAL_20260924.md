# N=10 L=2 KK: validated partial lower bound

This result extends the frozen `Zhou_v0.0.3-freeze` N10 spectrum at
`g=0.9437` to the two available target angular momenta for an `L=2`
source. The source comprises 198 saved states in six `(sA,sB,L2)` blocks.
The generator is the same independently calibrated density²/pair²
combination used in `REPORT_20260924.md` and
`REPORT_SPIN1_20260924.md`.

For a fixed `L=2` source multiplet, the rank-one component sum has target
weights **3/5** (`L′=1`), **1** (`L′=2`), and **7/5** (`L′=3`). The frozen
18-block spectrum has no L3 states. This backend calculates only

`K²_partial = (3/5) K_{1←2}†K_{1←2} + K_{2←2}†K_{2←2}`.

The omitted L3 term and unsaved higher target eigenstates are positive
semidefinite, so this is a Loewner lower bound **inside the selected saved
L2 source subspace**. A small partial eigenvalue cannot certify a primary.
The full L2 KK decision needs L3 eigenstates and a fresh target-window
closure audit.

## Gates and evidence

N4/N6 precursor Job2917 verified
`R_{1←2}=-√(5/3) R_{2←1}*` to at most `8.7e-19`, and the two L2→L2
candidate actions were Hermitian to at most `1.2e-18`. The L1→L2 action
had independently matched old four-flavor Fock matrix elements to
`5.3e-16`; every rank-one spherical component matched the old four-flavor
operator terms to `5.89e-16` or better.

The one-pair N10 pilot (Job2918) passed independent Gram, adjoint,
Hermitian, H/C2, and SHA checks. It had meaningful exclusion power:
17 of 27 eigenvalues in four common-window C2 channels already exceed
the historical threshold `0.25`. Job2919 reused that pair's two immutable
checkpoints, computed the other ten components, and passed the six-pair
`validate_spin2_partial.jl`. Every checkpoint has its own SHA-256.

| Pair `(sA,sB)` | Saved L2 source states | Available C2 groups / unavailable common windows | Comparable saved-source dimension | Partial eigenvalues >0.25 |
| --- | ---: | ---: | ---: | ---: |
| `(0,0)` | 33 | 4 / 1 | 27 | 17 |
| `(0,1)` | 33 | 3 / 0 | 30 | 23 |
| `(0,2)` | 33 | 2 / 0 | 31 | 20 |
| `(1,1)` | 32 | 5 / 1 | 25 | 15 |
| `(1,2)` | 33 | 3 / 0 | 30 | 19 |
| `(2,2)` | 34 | 5 / 0 | 29 | 16 |
| **Total** | **198** | **22 / 2** | **172** | **110** |

The 110 threshold exclusions are an upper bound of 62 possible low-K²
eigenvalues in these **172 selected saved-source dimensions**. They are
not a count of primaries, nor an assertion about all L2 states. Some target
image capture ratios are very low; these ratios and each C2 group's target
ceiling, unrepresented image norm, K² spectrum, and missing-L3 marker are
saved in `results/n10_spin2_partial/summary.ckpt`.

The two unavailable C2 groups are `(0,0),C2=14` and `(1,1),C2=14`:
the existing L1/L2 target windows already fail common energy closure.
Computing L3 alone cannot fix those groups.

## L3 requirement and provenance

`L3_REQUIREMENTS_20260924.tsv` lists the 22 `(pair,C2)` channels that
can be completed with L3, their maximum selected L2 source energy, the
existing L1/L2 target ceiling, and a requested same-C2 L3 guard energy.
All six subgroup pairs need an L3 block. The maximum guard energy by pair is
approximately 22.913, 23.241, 25.869, 22.799, 25.600, and 26.975.
This is a targeted low-energy requirement; no high-energy completeness is
inferred from a fixed `nev` alone.

Job2918 used 1:26.27 wall and peak RSS 5,794,292 KiB.
Job2919 used 5:22.92 wall, user CPU 8,218.64 s, system CPU 614.88 s,
peak RSS 10,638,116 KiB, and exited 0 on isolated `example-node-384-2`.
The 12 component payloads and two summaries are archived under
`results/n10_spin2_partial/`; their SHA manifests verified after copy.
Full summary payload SHA-256:
`435e82bcac8a3510829f1c93d2883fdb7b59b346b2d9630be56a6cbdb45f5bbe`.
L3 requirement TSV SHA-256:
`9d846644a94e2370f8e138ff7ca9fb173734049ce2bea37d016fa6de97fb0a5f`.

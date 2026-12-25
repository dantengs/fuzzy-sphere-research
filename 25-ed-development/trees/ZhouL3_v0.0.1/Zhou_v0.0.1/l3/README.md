# N=10, L=3 target blocks for finite-energy KK projection

This directory extends frozen commit `541543104f00677adcaebbd1adfd61806df92130`
in the independent `codex/zhou-l3` branch. The pinned Hamiltonian, Casimir,
FuzzifiED source, and original resume runner are unchanged.

The six exact reduced dimensions are:

| `(sA,sB)` | `L=3` dimension |
|:--|--:|
| `(0,0)` | 1,048,210 |
| `(0,1)` | 1,660,378 |
| `(0,2)` | 735,155 |
| `(1,1)` | 2,624,986 |
| `(1,2)` | 1,170,937 |
| `(2,2)` | 526,654 |

`count_l3.py` checks every integer by both occupation-bit dynamic programming
and a separate Gaussian-binomial recurrence. These are highest-weight
dimensions: each `SU(2)_A x SU(2)_B x SO(3)` multiplet is counted once.
The source count and an actual `BuildCompSpace` calculation agree on `(2,2)`.

The existing `run_so5_resume.jl` accepts `ZHOU_BLOCKS` and `lmax=3`. Its
segment checkpoint metadata excludes `nev`, `lmax`, and `g` but includes the
source, package, runner, helper, Julia, and element-type fingerprints. Thus the
unchanged runner can load a checksum-verified copy of the N=10 segment
checkpoint in an independent root. Its run, eigensystem, and result metadata
include `nev` and `lmax`, so distinct state counts use distinct roots.

The remote root is `/nfs/work/researcher/Zhou_v0.0.3_l3_20260924`. `k32` first
solves the six L=3 blocks. `k48` is reserved for blocks whose specified C2
sector lacks a same-C2 state above the required energy guard. `k64` is a
fallback. All eigensystem and result checkpoints are written atomically by
the frozen runner and carry SHA-256 digests. `audit_l3.py` checks per-state H
and C2 residuals, near-integer C2, normalization, and the KK backend's
per-C2 energy guard before a block may be used as a closed target window.

The requirement table is the KK backend's `L3_REQUIREMENTS_20260924.tsv`,
SHA-256 `9d846644a94e2370f8e138ff7ca9fb173734049ce2bea37d016fa6de97fb0a5f`.
The old finite-energy KK projection keeps target states below each source
energy, so a complete target-space image Gram does not replace these
Hamiltonian eigenstates; it can instead bound truncation effects.

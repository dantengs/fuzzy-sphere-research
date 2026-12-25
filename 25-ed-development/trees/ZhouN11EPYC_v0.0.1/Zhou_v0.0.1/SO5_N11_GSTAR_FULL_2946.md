# N=11 SO(5) DQCP spectrum at the measured paper coupling

## Provenance and scope

The immutable `Zhou_v0.0.3-freeze` code at commit
`541543104f00677adcaebbd1adfd61806df92130` was used at `N=11`,
half filling, `U=1`, and the measured
`g*=V/U=0.9753477137817606`. The calculation covers the six subgroup
pairs `(sA,sB)=(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)` at `L=0,1,2`:
**18 specified blocks**. It requested 40 low eigenstates per block and
measured both Hamiltonian and global SO(5) Casimir residuals.

The coupling was approved only after a three-point physical scan bracketed
the root and a fresh same-affine-basis two-point calculation measured
target-state overlap at the proposed g*. The signed paper condition was
`F(g)=2*(ET-E0)/(EJ-E0)-3`. The final same-basis scan gave
`F(g*)=+2.4146759107779303e-6`, with ground/current/stress overlaps of
at least `0.999998938` from the recomputed `g=0.98` reference. The
scan SHA-256 is
`ad15d084392f8de53fbdc3a6e707fc18d0242dc59e850e43b726e1d47f59d97f`;
the separate branch-continuity receipt and approval are saved in
`results/gstar_approval_20260924/`.

cluster-example Job **2946** ran alone on `example-node-384-4` with
`--exclusive --mem=0`. Slurm allocated `cpu=512,mem=376000M,node=1`;
the launcher selected 64 distinct physical cores, 32 on each socket.
The source-archive, package, runner, helpers, dimensions, g* approval,
and reused N=11 segment-space checkpoint all passed SHA-256 gates. The
segment basis loaded in **10.657566 s**. Each block's eigensystem and
H/C2 result were saved in separate atomic, checksum-protected directories
under `/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/`.
The earlier Job 2945 stopped at a read-only path typo before any physics
or checkpoint work; its failed receipt remains separate.

## Physical and numerical acceptance

The runner's final coverage file says `blocks_complete=18/18` and
`states_saved=739`. Two independent read-only checks passed: the Python
full-spectrum auditor checked all 18 exact dimensions, all saved state
norms, H/C2 residuals, energy-window gaps, and anchor labels; the Julia
per-checkpoint auditor independently recomputed and checked all 18 result
payload SHA-256 digests, dimensions, state counts, residuals, and gaps.
Every block returned **40–44 states** for 40 requested. The largest H
residual across all 739 states was `9.612194453216861e-9`; the largest
C2 residual was `7.138181977202793e-8`. The smallest terminal gap was
`0.011275508453817196`, above its per-block closure tolerance.
The separate streaming checksum audit also reread all 18 full eigenvector
payloads, 18 eigen-index files, and 18 compact H/C2 result payloads and
matched every stored SHA-256 receipt; its 19-line manifest is archived.

| State | Block `(sA,sB,L)` | Raw E | C2 | H residual | C2 residual |
|:---|:---:|---:|---:|---:|---:|
| E0 | (0,0,0) | 13.907015245143073 | -2.452058333881954e-15 | 1.1028661782792214e-13 | 1.0303016570396917e-13 |
| J | (0,1,1) | 17.094447525264314 | 2.9999999999999987 | 6.885732399055648e-14 | 9.26719442581814e-14 |
| T | (0,0,2) | 18.688167513632916 | -3.7233707114552664e-15 | 6.424376169762134e-14 | 1.01735556004969e-13 |

The selected E0 is the lowest saved energy **among these 18 blocks**.
Using the raw energies, `F(g*)=+2.414675916107001e-6`, agreeing with
the affine scan to about `5.3e-15`. The Casimir labels and numerical
residuals establish these selected anchors within the solved windows;
this calculation does not claim all angular momenta or physical SO(5)
channels beyond those windows.

| `(sA,sB,L)` | Exact D | Returned k | Terminal gap | Max H residual | Max C2 residual |
|:---:|---:|---:|---:|---:|---:|
| (0,0,0) | 1,280,172 | 41 | 0.04812 | 9.30e-9 | 3.27e-8 |
| (0,0,1) | 3,785,172 | 40 | 0.1479 | 3.32e-9 | 1.14e-8 |
| (0,0,2) | 6,235,308 | 41 | 0.03295 | 3.11e-9 | 1.27e-8 |
| (0,1,0) | 2,107,440 | 42 | 0.1787 | 8.59e-9 | 1.18e-8 |
| (0,1,1) | 6,295,212 | 40 | 0.07764 | 6.48e-10 | 1.81e-9 |
| (0,1,2) | 10,323,096 | 41 | 0.01729 | 5.89e-9 | 2.25e-8 |
| (0,2,0) | 1,046,222 | 44 | 0.01705 | 8.39e-9 | 9.14e-9 |
| (0,2,1) | 3,103,550 | 42 | 0.01327 | 9.61e-9 | 7.14e-8 |
| (0,2,2) | 5,098,606 | 42 | 0.03338 | 3.84e-9 | 9.07e-9 |
| (1,1,0) | 3,513,968 | 40 | 0.01476 | 6.45e-9 | 2.93e-8 |
| (1,1,1) | 10,446,552 | 42 | 0.06544 | 8.30e-9 | 6.21e-8 |
| (1,1,2) | 17,155,256 | 40 | 0.05865 | 3.30e-9 | 4.94e-9 |
| (1,2,0) | 1,738,024 | 40 | 0.01128 | 6.18e-9 | 1.02e-8 |
| (1,2,1) | 5,179,662 | 40 | 0.08256 | 6.89e-9 | 2.26e-8 |
| (1,2,2) | 8,488,658 | 40 | 0.05433 | 8.43e-9 | 1.20e-8 |
| (2,2,0) | 869,902 | 40 | 0.02951 | 2.11e-9 | 5.07e-9 |
| (2,2,1) | 2,583,110 | 44 | 0.05624 | 1.97e-9 | 4.28e-9 |
| (2,2,2) | 4,234,386 | 40 | 0.01364 | 4.71e-10 | 1.80e-9 |

## Time and memory

GNU time recorded wall time **4:51:48**, user CPU time 406,014.72 s,
system CPU time 23,507.47 s, maximum process RSS
**79,361,500 KiB = 75.685 GiB**, and exit status 0. The Slurm job record
was already purged when checked after completion, and this cluster has
disabled `sacct` storage, so a separate final Slurm ExitCode could not be
retrieved. The runner wrote `run done new_blocks=18`; the job printed
`UTC_END` only after the full Python audit succeeded.

Summed in-process stage times were 8,119.748 s for 18 eigensolves,
4,541.586 s for six C2 segment-operator groups, and 3,038.685 s for
six H segment-operator groups. The largest block `(1,1,L=2)` had
`D=17,155,256`, 40 returned states, eigensolve time **2,018.821 s**, and
an observed process HWM of **60,879,996 KiB = 58.06 GiB** at its
eigensystem checkpoint. The whole-job peak of 79,361,500 KiB occurred
later during the `(1,2)` H segment-operator construction, rather than in
the largest-D eigensolve. It consumed about 20.6% of the 376,000 MiB
Slurm node allocation. An earlier 130–160 GiB working forecast was
conservative; the actual peak supersedes it.

For N=12 capacity planning, the independently counted largest block
dimension is 158,405,709, about 9.23 times the largest N=11 block.
Naively multiplying the measured N=11 peak by that ratio gives roughly
0.68 TiB, but row construction, basis data, Krylov storage, and Julia
retention can scale differently. This is **not** an N=12 feasibility
guarantee; a staged N=12 resource preflight is required before claiming
that 1.5 TB suffices.

## Archived receipts

Small receipts, raw levels, and stage telemetry are archived in
`results/n11_epyc_gstar_2946/`. SHA-256 values matching the remote files:

- `full-audit-2946.json`: `eab8ea9ccb8765cf58ad44994bb15c54fec93430a77ced98aaff036534eec94f`
- `raw_spectrum_h.tsv`: `11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b`
- `stages.tsv`: `432db3422585f8d04d7e6244f511413575a588bf2016589b95888367f1bb3718`
- `checkpoint_sha_2946.tsv`: `b8a63db3268cc9391ebc455ed3bb6a5a149f8095c9224d01f67afd6cf4343db2`

The approximately 29 GB of D-by-k eigenvector checkpoints remain in the
separate remote run directory; they were not copied into Git. The failed
Job 2945 and successful Job 2946 stdout/stderr receipts are archived as
separate `slurm-2945.*.txt` and `slurm-2946.*.txt` files.

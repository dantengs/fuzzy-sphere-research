# N=10 Zhou v0.0.3 versus September 4–5 DQCP results

This read-only comparison uses the September legacy atlas archived under
`review/n10_physics_comparison_20260922/old/` and the corrected Zhou
Jobs 2860+2861 raw table in `results/n10_v003_2861/`. Both use four
flavors, 20 fermions, `U=1`, `V/U=0.9437` (`V0=-0.9437` in the legacy
sign convention). The earlier uncorrected Zhou Job 2833 is **not** a valid
SO(5)-label comparison because its even-N segmented Casimir did not commute
with the Hamiltonian.

## Physics comparison

The legacy September 5 atlas saved 20 discrete PH/X1/X2/X/Ry sectors,
exactly 50 states per sector (1,000 rows). Zhou saves 18 fixed
`(sA,sB,L=0,1,2)` blocks, 32–41 states per block (610 rows). The two
symmetry partitions and stored multiplicities differ. The reproducible
read-only candidate search in
`review/n10_zhou_v003_sep45_compare_20260923/compare.py` matches equal
orbital `L`, raw energy, and global Casimir expectation; it does not
identify eigenvectors or require a one-to-one old-row match.

| Comparison | Result |
|---|---:|
| Zhou rows with an old spectrum-value candidate | 309 / 610 |
| Different old `raw_key` values among those candidates | 207 |
| Maximum accepted raw-energy difference | 3.33955e-13 |
| Maximum accepted C2 difference | 1.62892e-12 |
| Zhou rows below raw E=23.15 with an old candidate | 252 / 252 |
| First Zhou energy without an old candidate | 23.157315607482914 |

The 309 candidate rows are **not 309 independent state matches**: multiple
subgroup-weight rows can share an SO(5) multiplet energy. The remaining
301 Zhou rows are not proven disagreements; the old mixed-L sectors saved
only their first 50 states. The E<23.15 overlap is an observed common
saved window, not proof that the old archive was complete below it.

| Low state | Legacy raw E | Zhou raw E | Absolute difference |
|---|---:|---:|---:|
| Ground | 13.317396353877907 | 13.317396353877918 | 1.07e-14 |
| SO(5) vector phi | 14.267767806626569 | 14.267767806626628 | 5.86e-14 |
| Internal tensor t | 15.684566128909621 | 15.684566128909607 | 1.42e-14 |
| Current J | 16.565310379798575 | 16.565310379798554 | 2.13e-14 |
| Scalar S | 17.915367585776618 | 17.915367585776522 | 9.59e-14 |
| Stress T | 18.189263577010021 | 18.189263577010141 | 1.21e-13 |

The direct September 4 weight-(1,1) vector receipt separately gives
`E_phi=14.267767806626635`, only 7.11e-15 from Zhou's vector energy.
Using the same paper calibration `Delta_J=2`, the old scale factor is
0.6157798463994314 and Zhou's is 0.6157798463994412. The resulting
stress dimensions are 2.999997650338832 and 2.9999976503388326.
The old atlas maximum saved H residual is 2.26193e-7; Zhou's is
8.84230e-9. They cover different windows and algorithms, so this is a
numerical-quality observation, not a performance ratio. Old atlas L2/C2
residual columns are blank; blank does not mean zero.

## Resource and work-scope comparison

| Work actually performed | Hardware / process setting | Wall time | Observed peak RSS |
|---|---|---:|---:|
| September 4, seven newly solved spectrum sectors 14–20, Jobs 57–63, 50 states each | Xeon 8474C; 96 allocated physical cores, 48 workers; 400 GiB requested per job | Serial span 9 h 29 m 21 s | About 64–116 GiB per job, sampled Slurm RSS |
| September 4 OPE sectors 5–8, Jobs 64/65/68/69 | EPYC 9755; 256 allocated physical cores, 48 workers; two jobs at a time | 84.7–106.2 min per job | About 154 GiB, sampled |
| September 5 missing zero-weight vector recomputation, Jobs 94/96/97 | EPYC 9755; 256 physical cores, 48 workers | 29.9–33.2 min each | About 56.6–56.9 GiB, sampled |
| September 5 cached KK/projected OPE, Job 120 | EPYC 9755; 256 physical cores, 48 workers | 60.72 min | About 268.4 GiB, sampled |
| Zhou Jobs 2860+2861, 18 subgroup blocks, 610 returned states | Xeon 8488C; 96 pinned physical cores, 96 Julia threads; full node allocated | 5:30.39 + 28:08.44 = 33:38.83 | 14.392 GiB for full resumed process, GNU time |

The September 4 spectrum campaign reused its first 13 sectors from still
earlier calculations; September 5 atlas assembly reused cached spectrum.
Its seven newly solved sectors each had dimensions 10.79–21.78 million and
mixed several orbital `L` values. Zhou's largest fixed `(sA,sB,L)` block
had dimension 1.935 million. Zhou Jobs 2860+2861 did **no KK/OPE or atlas
analysis**. Machines, numerical partitions, worker counts, solved windows,
and RSS measurement methods differ. Thus 9 h 29 m versus 33 m 39 s, or
64–116 GiB versus 14.392 GiB, cannot be attributed to an isolated
algorithmic speedup or memory factor.

Within the Zhou resumed run, segment-operator construction took 1,081.412 s
and 17 new eigensolves 424.056 s. These stages identify where this current
implementation spends time; they are not like-for-like old-stage timings.
Old raw launch/exit/Slurm samples are archived under
`zw_v0.0.3/evidence/inherited/inherited/results/clusterseu_prod_20260904_batch01_spec_s*/`
and `review/n10_physics_comparison_20260922/old/resources/`.

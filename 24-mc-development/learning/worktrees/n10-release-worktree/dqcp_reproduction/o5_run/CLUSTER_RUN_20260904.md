# Ordinary O(5) Fitzpatrick — first continuation run

Submitted 2026-09-04 21:19:38 Asia/Shanghai. This file supersedes the pre-launch
status in CONTINUATION_STATE_20260904.md; it does not declare the full plan done.

## Verified local results

- Historical N6 stress=3 regression passed after degenerate-state resolution.
- N6 current=2, Delta_max=4.2, threshold=0.25: coarse 48/48/64 and fine
  64/64/96 both passed local validation and the scalar cutoff comparison.
- Seven-sector cache-only replay passed, with zero eigensolve time; sector-only
  current-cache reconstruction also passed.
- Python audit 29 tests; independent Julia algebra/publication 65 tests;
  eigencache suite 787 tests; real N6 integration 20 tests passed.
  Independent degeneracy resolution/rank/label/cache tests also passed.
- Raw, projected candidate, and descendant-candidate labels remain distinct.
  Physical acceptance and continuum extrapolation remain disabled.

Current-scale N6 coarse values (finite-size diagnostics):

| Quantity | Value |
|---|---:|
| Delta_phi | 0.4932653452558045 |
| Delta_S | 1.4578524912902018 |
| Delta_T2 | 1.1488375815768157 |
| Delta_stress | 2.8060957529519897 |
| Delta_Sprime candidate | 3.2828793287337095 |
| lambda_phi_phi_S | 0.27539420319074337 |
| lambda_phi_phi_T2 (bootstrap convention) | 0.8346606036346411 |
| lambda_phi_phi_Sprime candidate | 0.011370255024633411 |
| alpha^2 Var(H) of Sprime candidate | 0.05389320947122432 |

In particular, Delta_phi below 1/2 at this finite N and the nonzero candidate
energy variance preclude treating this table as certified continuum CFT data.
The second small-K vector state has level-two-descendant-direction overlap
about 0.9696; it is not automatically a new primary.

Local output directory, relative to the main workspace:
`.fitzpatrick-artifacts/n6_integration_v2/` (stress/coarse/fine/replay CSVs,
per-state classifications, compact projection matrices, audits and markers).

## Immutable deployed version

- Branch: codex/o5-fitzpatrick-improvement.
- Numerical implementation commit: dbd65f01b810f457c65d300392b35c9b96217c34.
- Portable snapshot commit: 1e4023cc34803e211b9df317ff434c737905a201.
- Root: `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829`.
- Snapshot: `versions/fitz_1e4023c/` under that root.
- Archive SHA256: `38f42f234e4e3caeee3e597c41fb56b3d285ba5c3b4adef1fa97f72d98219ec5`.
- snapshot.sha256 manifest hash:
  `57c1c98f802c18eb8d28a7ba19c496e2aa41291350359cbbf609dec92b76c1f7`.
- Built with `git -c core.autocrlf=false archive`; Slurm script has zero CRLF.
- An earlier `fitz_dbd65f0` deployment failed Bash newline preflight. It was
  preserved, never used to submit jobs, and must not be used as production code.
- Remote Python 3.9.25 audit suite passed 29 tests; Bash syntax and archive
  hashes verified. Both job runtime checks confirmed Julia1.10.12/FuzzifiED1.3.0.

## Submitted jobs

| Job | Node | Scope | Result subdirectory |
|---:|---|---|---|
| 70 | example-node-384-2 | N8 qualification | n8_1e4023c |
| 71 | example-node-384-3 | N6, then N7 qualification | n6n7_1e4023c |

Result parent under the root above:
`results/fitzpatrick_continuation_20260904/`.

Each job is one exclusive AMD node, 180 GiB request, 8-hour limit, native32
threads, Julia/BLAS1, physical-core allocation, NUMA-local binding. AMD4 is
excluded. Existing DQCP jobs/data were not changed.

Each size: historical stress regression, current coarse/fine comparison,
then thresholds 0.1/0.5/0.8 using the same deep eigencache. N8 additionally
varies source, target and anchor independently. No N9/N10 or coupling grid
is submitted automatically. Job exit0 is not physical acceptance.

Logs under root `logs/`:
`o5_fitz_n8_70.{out,err}` and `o5_fitz_n6n7_71.{out,err}`.
Per-point logs in each result subdirectory contain /usr/bin/time -v resource
measurements. Exit metadata records status; incomplete artifacts lack valid
completion markers and must not be treated as successful output.

At 21:20 CST both jobs were RUNNING and had passed runtime preflight, starting
their stress regression. No recurring monitor has been installed.

## Next decision gate

Read job/exit metadata and audits; compare the same physical energy window,
threshold platform, candidate/descendant identity, and resource measurements.
Then finish complete candidate-generator/OPE small-matrix persistence and
cross-cutoff subspace checks before the low-N coupling grid or N9 pilot.
The currently stored compact matrices support fixed-generator projection
inspection only; they are not yet a complete refit/OPE replay bundle.

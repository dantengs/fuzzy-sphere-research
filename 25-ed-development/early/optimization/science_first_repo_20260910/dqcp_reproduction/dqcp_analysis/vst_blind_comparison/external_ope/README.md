# Cache-aware external-OPE worker contract

This directory implements the target-blind numerical core for the missing
`lambda_SSS`, `lambda_STT`, and `lambda_TTT` V-S-T channels.  It does not read
or name bootstrap numeric inputs.  The only permitted input is an immutable,
hash-bound FuzzifiED cache bundle together with signed complex K†K
coefficients.

`external_ope_cache_core.jl` is intentionally independent of FuzzifiED.  A
small adapter must reconstruct exact bases and expose sparse operator actions;
it must not convert coefficients to `abs2`, select states by a bootstrap
target, or build a dense raw-state operator matrix.  Required state legs are
the accepted projected vacuum, S, stress, and at least two T polarizations.

The two singlet probes are density-squared and symplectic-pair-squared.  The
worker obtains their stress and S response matrix, requires a common real
phase, solves `R beta=(0,1)`, checks the rescaling-invariant condition number
is at most `1e5`, and constructs that exact linear combination from the two
L=0 sparse actions before centered diagonal contractions for SSS and STT.
The N=6 fuzzy-only pilot showed that the two F/G components agree inside the
`O_S`-diagonal estimator and inside the crossed `O_T` estimator, while the two
microscopic proxy families differ at finite N.  The hash-bound
`external_ope_blind_addendum_v1.json` therefore freezes the diagonal family as
the primary STT estimator and the crossed family as a separate continuum
systematic.  No family may be selected by later agreement with an external
answer.  SSS likewise retains both individually normalized microscopic
candidate proxies.  Failure of a frozen continuum proxy gate is
`NOT_COMPARABLE`, never an alternative isolation prescription.

TTT is exported in both trace and isometric conventions.  The isometric value
is `sqrt(27/20)` times the trace value.  Until producer metadata proves the
bootstrap tensor convention, neither one may be individually compared.

Task manifests are TOML, not JSON. They require cache schema
`dqcp-full-spectrum-kk/v1`, a lowercase 40-hex source commit, lowercase
SHA-256 fields, and a `result_root` exactly equal to the worker output root.
The Slurm scripts use separate immutable source and Julia-runtime roots.
Scientific contractions first create a receipt-covered staging bundle;
`finalize_external_ope_shard.py` then attaches real `/usr/bin/time -v` and
cgroup telemetry before atomically publishing the final shard.  Only the
independent validator may create `SUCCESS`.  Charged F/V cache jobs are split
by N and endpoint pair so that the two extreme-size pilots can set resources
before the remaining independent jobs are submitted across idle nodes.
The campaign gate is exact: the two pilots are N6-F and N9-F.  Only after
both independent validation reports and scheduler terminal receipts pass may
`admit_charged_fg_campaign.py` create the six-task table for N6-V, N7-F/V,
N8-F/V and N9-V.  `clusterseu_charged_fg_production.slurm.sh` rejects any
task outside that table and enforces the manifest's 4- or 8-thread class.
Create the scheduler receipt with
`collect_charged_pilot_scheduler_receipt.py collect`; the admission gate binds
each scheduler job id to the producer provenance and rejects duplicate pilot
jobs.  It interpolates N7/N8 resource observations geometrically between the
N6/N9 pilots, adds fixed memory/time safety factors, and records rounded
per-task allocations.  Production rejects both under-provisioning and an
allocation more than 25% above that admitted value.
Before transfer, run `audit_charged_control_bundle.py` against the immutable
commit and local bundle; it replays the archive/Git blob, manifest,
generator, solver, root and deployment hashes without reading bootstrap
values.
The `#SBATCH` resources are starting defaults; change them only by an explicit
`sbatch --cpus-per-task/--mem/--time` override justified by the immediately
preceding same-adapter pilot telemetry. The included
`clusterseu_full_spectrum_v1_adapter.jl` implements the producer's v1 payload
checks, exact `dqcp_qnf`/`dqcp_qnd` Basis reconstruction, vector
deserialization and signed complex K†K-mode reconstruction.  Read-only smoke:

```
julia --project="$DQCP_CONTROL_ROOT" clusterseu_full_spectrum_v1_adapter.jl \
  --inspect n9_full_spectrum_v1_template.toml
```

The N9/v7 and N10/v8 templates bind four exact state-cache hashes each but
remain deliberately non-submittable: both currently bind one validated
zero-weight G tensor leg only.  A second raw or degenerate pair07_08 state is
not automatically H.  Before STT/TTT, bind either a probe-identified,
K†K-accepted zero-weight H leg with cross-component Wigner--Eckart checks, or
a validated charged F cache with F/G phase-tie and Wigner--Eckart checks.  The
adapter returns `BLOCKED_TENSOR_COMPONENTS` rather than manufacturing identity.

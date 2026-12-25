# Independent integration review — 2026-09-14

**Decision: CONDITIONAL_PASS (implementation/oracle evidence).**  The local
scientific checks are internally consistent and the project honestly keeps
`backend_ready = false`.  The completed N=9 run passes every implemented
automated gate and is numerically strong, but this is **not** an unconditional
release or independent physics-certification pass: the current Git state has
no commit/all reviewed material is untracked, and the affine Hamiltonian is
independently checked at only one coupling.  These remain the P0/P1 conditions
below.

## Scope and reproduction

Read-only review covered `rbm/`, `exact_l_oracle/`, and
`exact_l_feasibility/` (this report is the sole new file).  The following local
checks passed:

| Check | Result |
|---|---:|
| `python -B -m unittest -v` in `exact_l_oracle` | 17/17 PASS (23.9 s) |
| Rebuild `preflight_n9.json`, `discrete_exact_l_census_n9.json`, and `dqcp_n4_oracle.json` in memory and compare parsed JSON | all three `IDENTICAL=True` |
| `test_rbm_core.jl` under Julia 1.10.12 | 18/18 PASS (3.8 s) |
| N=9 Julia `--dry-run=true` | physical/configuration contract PASS; required NFS cache absent locally, as expected |
| SHA-256 manifest for `rbm/results/smoke_n5` | all seven listed artifacts match |

The stored N=5 smoke summary has `physics_pass=true` and
`performance_pass=false`.  It is soundly presented as an N=5 validation of
execution/gates, not as an N=9 result.

## RBM / EC assessment

The model contract is appropriately narrow: four flavours, half filling,
`H=H_density+V0 H_pair`, and one fixed production m-scheme/discrete block
`q00_P+_W+++_Ry+` of dimension 942,277.  It does not conflate this block with
an exact-L/J basis.  The cache route validates hash, model/filling/sector,
dimension, selected-state norms, stored residuals, re-applied Hamiltonian
energies/residuals, and overlaps before reuse.  This makes cache reuse
conditional on the current Hamiltonian action rather than merely a filename or
metadata match.

The reduced model is correctly organized around an orthonormal basis and
affine actions.  Its residual Gram construction uses
`R_k=(I-QQ')H_kQ`, which is materially safer than subtracting projected
`H^2` blocks.  The independent direct full-space residual at holdouts checks
the certificate; the unit test verifies that equality for a generic real
symmetric affine matrix.  Modified Gram--Schmidt is reorthogonalized and
rank-drops redundant snapshots.  The holdout criteria use ordered Ritz
min--max bounds, energy errors, residual agreement, and principal-subspace
fidelity for EC, avoiding fragile column-by-column comparisons within the
four-state target subspace.

Timing evidence is correctly gated rather than assumed: nine sparse exact
ground solves must exist before a ground-RBM speed statement can pass, online
scans are warmed/repeated, and Slurm requests GNU-time plus `sacct` receipts.
However, a later speed statement must say that it is conditioned on the
pre-existing validated 72-state cache: the reported RBM offline time excludes
the historical cost of creating that cache, while the exact baseline performs
its own scans.  It is not a cold-start end-to-end speedup.

## Exact-L and N=4 oracle assessment

The additive q00 counter is physically/combinatorially well scoped.  Since
the Cartan charge constraints are orbital-independent, each q00 weight space
is closed under spatial SU(2), and
`d_L=D(M=L)-D(M=L+1)` is the correct highest-weight multiplicity identity.
The fixed-flavour convolution and per-mode charge DP are genuinely different
counting constructions.  Their N=9 q00 M=0 count reproduces 29,549,824, while
the 213,944 `L=0` value is explicitly marked additive-charge-only and is not
divided into the 942,277 discrete block.

The discrete census uses the correct fixed-L relation
`C=P*Ry` and `c=p*(-1)^L`, D8 character projection, and the proper
two-dimensional-row weight when reconstructing m-scheme sectors.  It
reproduces all twenty registered N=9 q00 sectors and gives the like-for-like
`q00_P+_W+++_Ry+, L=0` dimension 14,238.  Thus the quoted 66.18x value is a
vector-dimension ratio, not a Hamiltonian/timing result.  The two signed-Fock
trace methods are a valuable algorithmic cross-check, but share the same
authoritative trace-source implementation; they should not be described as a
fully independent external reproduction.

The N=4 global-Fock oracle is credible as an acceptance oracle: it uses the
FuzzifiED orbital-major convention, verifies 264 density and 176 pair terms
against the stored direct FuzzifiED export (maximum coefficient errors
`1.78e-15` and `8.88e-16`), retains flavour-occupancy-changing pair-transfer
edges, and passes componentwise pair identity, Hermiticity (including complex
probes), rotation, charge conservation, and independent L2/nullspace spectral
checks.  It is not a four-tower reduced backend, and the documentation/json
files correctly say so.

All three oracle payloads and the status text explicitly retain
`backend_ready=false`; this boundary is honest.  No evidence supports changing
it until a four-flavour CFP/reduced-tensor action, compact C/D8 basis, SO(5)
copy resolution, rectangular-operator orientation, and the stated N=6/N=8
regressions are present.

## Findings and required disposition

### P0 — release/certification blocker: no immutable provenance

`git log -1` reports that branch `codex/rbm-exact-l-j-scheme-n9` is unborn;
`git status --short` reports `optimization/` untracked, including the reviewed
implementation and evidence.  The N=5 output self-checks only its result
files, and the planned Slurm control records source hashes only after a run;
neither substitutes for a committed source tree/revision that can be tied to
the review and job receipt.

Before treating job 2188 (or any later run) as a certified/releasable result:
create an immutable commit (and preferably a signed/tagged review baseline),
record `git rev-parse HEAD` and clean-tree status in the run control/summary,
and archive hashes of the exact-L trace source and FuzzifiED export generator
as well as the already listed inputs.  Do not overwrite or retrofit output
artifacts to mask this gap.

### P1 — physics-certification blocker: affine equivalence is checked at only one coupling

`affine_equivalence` independently rebuilds FuzzifiED only at `V0=-0.915`.
For a possible merged-action error `D(V)=D_0+V D_1`, agreement at a single V
does not prove both coefficients vanish: a defect can cancel at the cache
coupling and still contaminate every off-point RBM/EC residual and holdout.
The cache replay does not close this, because it is also at the same coupling.

Before accepting an N=9 `physics_pass`, add a hard gate applying independently
assembled `H0` and `H1` (or direct Hamiltonians at two distinct couplings) to
multiple deterministic real and complex-capable probes, at `<=1e-12`.  Record
all probe errors/couplings in `summary.toml`.  This validates the affine model
over the scan rather than at a single cancellation-prone point.

### P2 — target-boundary degeneracy is not explicitly diagnosed

Subspace fidelity correctly handles rotations *within* the four EC states, but
there is no reported gap/cluster diagnostic at the fourth/fifth exact-state
boundary.  A near-degeneracy crossing that boundary makes a fixed-rank
state-specific interpretation non-robust even when residuals and energy
ordering pass.  Report the nearest exterior gap (or validate a cluster
projector with an enlarged target) at snapshots and holdouts before extending
claims to individual excited-state identities or observables.  This does not
invalidate the current narrowly stated ground/low-Ritz benchmark.

### P2 — N=4 exported-Term provenance is strong but not self-contained

The N=4 literal-vs-TSV comparison is excellent; nevertheless the checked TSV
is a stored export, not a fresh Julia/FuzzifiED export in this review.  Preserve
the exporter source, its pinned project/manifest, package/source hash, and the
TSV digest together in the future immutable provenance bundle.  This is
secondary to P0 and does not challenge the passing local N=4 numerical gates.

### P2 — missing scheduler MaxRSS receipt for the completed N=9 job

The documented `/usr/bin/time` fallback was correctly used when the node
lacked that executable, but the receipt bundle has no actual `sacct` output.
`Sys.maxrss()` reports 9.0526 GiB in-process; retain it, but collect and archive
`sacct -j 2188 --format=JobID,Elapsed,TotalCPU,MaxRSS,State,ExitCode` (or an
equivalent scheduler record) before using 64 GiB/4 h as externally confirmed
resource evidence.  This does not affect the numerical physics gates.

## Post-run addendum — cluster-example v2 job 2188

The result bundle was independently read and checked after job completion.
`SHA256SUMS` verifies all ten result artifacts.  The deployment hashes in the
job control receipt exactly equal the local hashes of
`dqcp_rbm_ec_benchmark.jl`, `RBMCore.jl`, and `benchmark_n9.toml`; this is good
content-addressed linkage to the reviewed local implementation, although it
does not cure the unborn/untracked Git provenance issue.  The v2 stdout records
the normal successful program termination and all `sha256sum -c` lines as OK;
the stderr receipt is empty.

The numerical evidence is coherent:

| Item | Independently read/recomputed value |
|---|---:|
| Implemented gates / `physics_pass` / `performance_pass` | all true / true / true |
| Ground RBM rank and snapshots | 3 at -0.915, -0.925, -0.905 |
| EC rank and snapshots | 18 (three six-state blocks at the same points) |
| Worst query normalized residual (ground / EC) | `2.0776e-9` / `3.1255e-9` |
| Maximum holdout energy error | `4.9738e-14` |
| Minimum state/subspace fidelity | `0.9999999999999987` |
| Maximum certificate-versus-direct absolute residual discrepancy | `4.1210e-9` |
| Maximum nine-point full-ED/RBM energy discrepancy | `6.0396e-14` |
| Julia process peak RSS | 9,720,193,024 bytes = 9.0526 GiB |

The greedy histories give the expected residual reduction: ground
`9.25e-4 -> 4.74e-6 -> 2.01e-9`, EC
`7.14e-4 -> 5.21e-6 -> 3.01e-9`.  The two off-grid holdouts supply ten rows
(one ground plus four EC values at each coupling), so this is not merely a
training-grid comparison.

I independently recomputed the timing arithmetic from `timing.csv` and
`summary.toml`:

```text
sum of 9 sparse full-ED ground solves             = 34.739587715 s
ground training + median online 9-point RBM scan  = 10.982168499 + 0.018977664
                                                  = 11.001146163 s
shared-setup-excluded ratio                       = 3.1578153x
(shared setup + exact) / (shared setup + RBM)     =
(283.631492184 + 34.739587715) /
(283.631492184 + 11.001146163)                    = 1.0805696x
```

Thus 3.16x is a correct **shared-setup-excluded, cache-conditioned** scan
ratio, while 1.081x is the correct one-run setup-inclusive ratio.  The latter
is the more conservative number for a first isolated scan.  Neither supports
a cold-start claim that includes creation of the pre-existing 72-state cache,
and neither is an EC speedup measurement.

The run also exposes a resource-evidence limitation.  Job 2187 failed before
Julia because `/usr/bin/time` was absent; v2 deliberately took the documented
fallback and completed.  Its fallback receipt confirms that no GNU-time
measurement exists, but no executed `sacct` output/MaxRSS receipt is present
in `n9_cluster_receipts` (only the post-completion command is printed).  The
in-process `Sys.maxrss()` value is useful but does not meet the document's own
external scheduler-confirmation standard.  This is a P2 resource-accounting
gap, not a challenge to the reported energies/residuals/timings.

**Post-run verdict:** the job provides convincing evidence that the reviewed
implementation achieves the documented fixed-block N=9 RBM/EC result and its
conditional sparse-scan speed comparison.  Retain the overall
**CONDITIONAL_PASS** rather than upgrading to PASS until (1) the P0 immutable
source/archive baseline, (2) the P1 two-coupling or componentwise affine
equivalence gate, and (3) the missing `sacct` receipt for resource claims are
closed.  It still does not establish an exact-L backend, SO(5)/K-dagger-K/OPE
physics, other sectors, continuum conclusions, or a cold-start performance
claim.

## Post-commit hardening addendum — 2026-09-14

### P0 disposition: CLOSED for the reviewed v2 evidence

Commit `efb3b347be431b52500aebeb5e46b4974eb98b37` (`efb3b34`,
`feat: add N9 RBM and exact-L validation`) is now the narrow immutable project
baseline: it contains exactly the 52 reviewed N=9 RBM/exact-L files and did
not absorb the unrelated pre-existing untracked material.  It also contains
`rbm/results/n9_cluster_receipts/deployment_v2/`, the exact deployed v2
driver, core, config, and Slurm control.

I verified directly that the archived v2 driver, core, and configuration hashes
equal the corresponding entries in the job-2188 control receipt.  The current
driver deliberately differs from archived v2 because it contains the v3
hardening; the core and configuration remain identical.  Therefore the prior
P0 finding (an unborn branch with no versioned reviewed source) is closed for
the v2 run and the evidence it supports.  Future changes still need their own
commit and deployment-hash linkage; the present review addendum itself is a
post-baseline review update, not a claim that v3 is committed or executed.

### P1 disposition: code fix validated at N=5; N=9 evidence remains pending v3

The current driver correctly upgrades `affine_equivalence` from one cache
coupling to independently assembled FuzzifiED operators at both query-window
endpoints, with two deterministic probes at each endpoint.  This is sufficient
to rule out the prior affine linear-cancellation loophole.  It also requests a
fifth exact holdout state, records the fourth/fifth target-boundary gap, and
requires that gap to be at least `1e-6`.

The rebuilt N=5 smoke evidence passes these added gates: four endpoint probes
give a maximum affine discrepancy `2.5664e-16`, and the minimum holdout
boundary gap is `0.0278918`; all gates are true.  The Julia reduced-core suite
also remains 18/18 PASS after hardening.

However, job 2188 executed the archived **v2** source, whose affine check was
only at `V0=-0.915` and which did not contain the boundary-gap gate.  An N=5
smoke pass cannot retroactively establish these N=9 conditions.  The v3 N=9
upload/rerun is presently unperformed because the transfer was rejected by the
environment policy and awaits explicit user approval.  Thus P1 is **open for
the v2 N=9 result** and will close only when an approved v3 N=9 run preserves
the new source/control hashes and passes both hard gates.

**Updated final verdict: CONDITIONAL_PASS (unchanged).**  P0 is now closed;
the v2 numerical result and its two timing ratios remain reproducible against
a committed source archive.  The single remaining physics-validation condition
for upgrading the fixed-block N=9 conclusion is the approved and successful
v3 rerun with the two-endpoint affine and boundary-gap gates.  The earlier P2
requirement for an archived scheduler `sacct` record still applies only to
externally confirmed resource-sizing claims, not to the N=9 spectral accuracy
evidence.

## Final v3 independent rerun addendum — cluster-example job 2189

**Final decision: PASS for the declared fixed-block N=9 RBM/EC benchmark.**
This supersedes the preceding conditional v2 verdict: v3 executed the hardened
driver, and closes both the affine-over-the-window and EC target-boundary
conditions.  The pass is deliberately limited to the documented real,
four-flavour, half-filled `q00_P+_W+++_Ry+` m-scheme block and its short
coupling scan.  It does not alter the exact-L `backend_ready=false` boundary.

### Result, artifact, and deployment verification

I independently parsed every v3 CSV/summary and recomputed the result
manifest: all nine files listed by `n9_certified_v3/SHA256SUMS` match.  The
archived `n9_cluster_receipts_v3/deployment_v3/` driver, core, and configuration
hashes each match the job-2189 control receipt and `summary.toml`; those three
archived files also match the current source/configuration.  Stdout records a
normal completed run and successful `sha256sum -c`; stderr is empty.

All 18 reported v3 gates are true.  There are ten off-grid holdout rows (one
ground plus four EC states at each of two couplings) and nine pointwise sparse
full-ED/RBM comparison rows.  Independent values read from the artifacts are:

| Check | v3 result |
|---|---:|
| Max affine action mismatch | `6.04762081642308e-16` |
| Affine direct constructions / probes | endpoints -0.925, -0.905 / 2 at each |
| Minimum fourth/fifth holdout boundary gap | `0.546222123309505` |
| Ground / EC worst query residual | `1.7747e-9` / `3.3423e-9` |
| Maximum holdout energy error | `6.0396e-14` |
| Minimum state/subspace fidelity | `0.9999999999999967` |
| Maximum holdout certificate/direct discrepancy | `2.4892e-9` |
| Maximum full-ED/RBM nine-point energy discrepancy | `3.5527e-14` |
| Julia `Sys.maxrss()` | 11,150,991,360 bytes = 10.3852 GiB |

The 10.385 GiB in-process peak is comfortably below the 64 GiB allocation.
As in v2, GNU time was unavailable and no captured `sacct` record is present;
that is a non-blocking limitation on externally authoritative scheduler-memory
accounting, not on the reported numerical gates or the substantial allocation
margin.

### Closure of the former P1 conditions

The deployed v3 diff is exactly the intended hardening: it independently
assembles FuzzifiED operators at both endpoints and applies each to two seeded
full-space probes.  For an affine difference `D(V)=D0+V*D1`, two distinct
couplings remove the one-point cancellation loophole identified for v2.  The
four observed relative action errors are in `[5.8247e-16, 6.0476e-16]`, far
below the `1e-12` gate.  This closes the former P1 numerical-equivalence
condition to the stated floating-point/probe standard.

V3 also solves five exact holdout states, explicitly records
`E5-E4`, and gates it at `>=1e-6`; the observed minimum 0.546222 is safely
positive.  The EC fidelity therefore concerns a spectrally separated
four-state target at both holdouts.  This closes the former missing-boundary-gap
condition for the scope of this benchmark.

### Timing audit

I recomputed all requested performance ratios from `timing.csv` and
`summary.toml`:

```text
exact nine-point sparse ground scan                 = 35.179586709 s
ground training + median online nine-point scan     = 10.941111478 + 0.0194680095
                                                    = 10.9605794875 s
shared-setup-excluded ratio                         = 3.2096466x
setup-inclusive first-scan ratio                   =
(288.969328111 + 35.179586709) /
(288.969328111 + 10.9605794875)                    = 1.0807489x
online-only ratio after training                    = 35.179586709 / 0.0194680095
                                                    = 1807.0459x
```

These are arithmetically correct.  They support a ground-state RBM scan-speed
claim with the labels “shared-setup-excluded” and “cache-conditioned”; they do
not measure a cold-start cache-generation cost or a multistate-EC speedup.

### v2/v3 union-pattern variation

`h0_nnz=88,803,277` and `h1_nnz=65,022,281` are unchanged, while
`affine_union_nnz` changed from 150,445,783 (v2) to 150,467,850 (v3), a
22,067-entry structural difference.  The v3 source change is confined to the
affine-validation and holdout gates, not the union merge.  The available
artifacts therefore do **not** prove whether this is multi-threaded assembly
ordering, explicit floating-point zero retention/elision, or another benign
FuzzifiED structural-representation effect; it should not be stated as a
settled causal fact.

It does not block this pass: direct independently constructed actions agree at
both endpoints, all scan/holdout residual and min--max gates pass, and v2/v3
ground and exact nine-point energies differ by at most `3.55e-15` and
`4.26e-14`, respectively.  For future bitwise-reproducibility work, record
canonical sparse-pattern/value hashes (and explicit-zero counts) for `H0`,
`H1`, and their union, ideally across repeated thread-count-controlled builds.

### Remaining non-blocking risks

The v3 result and receipt directories, their exact deployment snapshot, and
this review evidence are now versioned by commit
`639ef41254f524188b845022e580b9ae813b225e` (`639ef41`,
`test: certify hardened N9 RBM validation`).  I independently verified that
the commit contains the narrow 25-file v3 evidence/update set and that the
reviewed directory has no remaining uncommitted v3-scope changes.  The former
“v3 evidence untracked” provenance risk is therefore **closed**.

The final verdict remains **PASS** for the declared fixed-block N=9 RBM/EC
benchmark.  Retain a real `sacct` receipt when scheduler-verified
memory/accounting is needed.  Finally, the pass never extends to OPE, `K†K`,
other sectors, continuum claims, SO(5) copy/primary resolution, or a production
exact-L/J-coupled backend.

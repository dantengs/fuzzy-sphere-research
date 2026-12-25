# Frozen direct comparison and supplemental screens

## Scope

The report worker is directjoin, with interface multi.

Its four immutable input directories are dmain, drep, proof_dmain and
proof_drep. Each producer directory contains exactly raw.npz and
summary.json. Each proof directory contains exactly audit.json.

The dispatcher authenticates receipts, source snapshots, execution
status and scheduler node identity. Each proof must originate from
the independent audit of the corresponding producer on its assigned
node. The join does not infer scheduler identity from raw arrays.

Use the pinned direct.py, direct.json, direct_verify.py, direct_join.py
and mechanically transformed states.py in the report worker.
Use the same single-thread numerical runtime as the audited jobs.
The snapshot excludes ED and reference calculations.

## Integrity and comparison

Require completed producer records and successful independent proofs.
Verify the complete producer source map, configuration, validator digest,
full archive and summary digests, every uncompressed array digest,
array layouts, finite values, replay counts and all group seed tuples.

The seed tuple order is root, N, current, level, group. The two jobs
have distinct roots. There are 256 prescribed seed tuples per job.
No tuple may recur across families, levels, groups or jobs.

The sampled left keys may legitimately recur. A repeated sampled key
does not establish stream crossover.

Recompute the moment reductions and sampled-only screens from raw data.
The structural left-column support comes from the authenticated sparse
replay. Require shared column declarations and both streams to agree.
Never infer the absence of structural support from absence of observed
draws.

The independent sparse replay and high-precision Ritz checks remain
the responsibility of the individual audit workers. The join checks
the recorded metric ranks, root availability, ordering and residual
signs, then calls direct.aggregate and direct_verify.check_combined
on the original unmodified summaries.

No pooled estimate, replacement group, alternate window or secondary
choice of stream is permitted.

## Sampled-only screens

There are twelve sampled moments per job.

- vac, J and phi each contribute 11, 12 and 22.
- T contributes 00, 01 and 11.

For each moment examine level 1, level 2 and the combined sampled
portion. Exclude the exact core. Use the stored absolute peer
contributions after inverse-proposal weighting.

For a selected set of levels, let A_g be the sum of all absolute
peer contributions in independent group g, and let A be their total.
Let w_g = A_g / A.

The effective group count is 1 / sum_g w_g².
The maximum group share is max_g w_g.
The maximum draw share is the largest single absolute contribution
over all selected levels and groups, divided by A.

The signed and absolute estimates divide their respective totals by
64 × 1536, including when adding both sampled levels. The two stratum
means are additive.

The sampled sign is the total signed contribution divided by A.
The negative mass fraction is (1-sign)/2. These quantities refer to
the analytically contracted peer contributions.

Apply exactly the following classifications.

1. An absent audited left column is STRUCTURAL_ZERO. Require zero
   signed and absolute contributions. This is a structural diagnostic.
2. A potentially contributing selection with A=0 is NO_OBSERVED_MASS.
   Raise NO_SAMPLED_MASS.
3. Otherwise retain OBSERVED, including the concentration statistics,
   maximum locations, sign and negative mass fraction.
4. Raise SAMPLED_CONCENTRATION if effective groups are below 32,
   maximum group share exceeds 0.10 or maximum draw share exceeds 0.02.
5. Raise SAMPLED_MASS_LOST_ON_DELETION if removing any group leaves
   nonpositive absolute mass.
6. Preserve IDENTICAL_SIGNED_DELETIONS and NO_EMPIRICAL_DELETE_SPREAD
   exactly as recorded by the successful independent proof. Require
   zero empirical SE for constant sampled deletion vectors.
7. Disclose all constant sampled signed deletions separately, including
   moments whose zero-mass branch returned before the proof annotation.
   The existing NO_MASS gate remains effective there.
8. Constant sign-ratio deletions are disclosed separately. A constant
   sign ratio by itself introduces no additional failure.

Every level and combined screen is retained, including structural
zeros and simultaneous failures.

## Dependency mapping

| Supplemental origin | Affected estimates in the same job |
|---|---|
| vac/11, vac/12, vac/22 | vac2, J2, phi2, S2 |
| J/11, J/12, J/22 | J2 |
| phi/11, phi/12, phi/22 | phi2 |
| T/00, T/01, T/11 | T1 |
| vac2/NO_EMPIRICAL_DELETE_SPREAD | vac2, J2, phi2, S2 |
| J2/NO_EMPIRICAL_DELETE_SPREAD | J2 |
| phi2/NO_EMPIRICAL_DELETE_SPREAD | phi2 |
| S2/NO_EMPIRICAL_DELETE_SPREAD | S2 |
| T1/NO_EMPIRICAL_DELETE_SPREAD | T1 |

The moment mapping applies to every sampled-only support,
concentration and identical-signed-deletion flag.

The dependency includes insertion identities and residual checks.
The depth-two vacuum supplies the subtraction for J2, phi2 and S2.
Both scalar Ritz roots enter S2. The T1 subtraction uses vac1.

Vac1, J1 and phi1 retain their deterministic core classifications.
A failure in a sampled level cannot contaminate their core-only
estimates.

Apply each flag only to its originating job's affected estimates.
Propagate it with the job identifier to each corresponding paired
comparison. Preserve its originating moment, level and exact code.

TRIAL_ONLY may become UNRESOLVED. UNRESOLVED remains UNRESOLVED.
MISSING remains MISSING. Never promote a status, suppress an existing
flag or erase a comparison because another screen failed.

## Output and delivery

Write only direct.json and audit.json inside the private output
directory. A successful audit.json has verified=true, the SHA-256 of
the exact direct.json bytes and both stream provenance records.

The sealed audit retains complete original producer summaries,
independent proofs, all deletion vectors and the unmodified aggregate.
It also retains the canonical original comparison digest.

The delivery-facing direct.json preserves the existing estimates
layout. Its original_comparison is a compact copy of pre-screen
comparisons. The complete original remains in the sealed audit.

Each visible estimate retains original_status and supplemental_flags.
Each paired comparison retains both original statistical evidence and
the screened evidence. Stochastic replication denotes empirical
variation in both sampled streams. Passing every screen is a separate
condition.

The existing renderer can use the final component of each flags path.
The exact supplemental code precedes its compatible display category.

| Exact code | Existing display category |
|---|---|
| SAMPLED_CONCENTRATION | CONCENTRATION |
| NO_SAMPLED_MASS | NO_MASS |
| SAMPLED_MASS_LOST_ON_DELETION | NO_MASS |
| IDENTICAL_SIGNED_DELETIONS | NO_STOCHASTIC_VARIATION |
| NO_EMPIRICAL_DELETE_SPREAD | NO_STOCHASTIC_VARIATION |

For an expanded presentation, read diagnostics[job].sampled_portion,
constant_signed_deletions, constant_sign_deletions, rounding, moments,
tables and roots. Use estimates[label].required_roots to locate the
source and vacuum roots, including both roots required for S2.

For every available root display the signed residual2.value and its
jackknife SE, negative_full, negative_groups and the minimum deleted
squared residual. Display residual.value and residual.se only when
residual is non-null. Preserve negative estimates without clipping,
absolute values or replacement norms.

Report the rank, missing groups and all unresolved diagnostics even
when the selected estimate is unavailable. Preserve both independent
values whenever available.

The full per-deletion squared residuals remain sealed in audit.json.
The presentation object avoids introducing additional deletion vectors
outside the existing delivery filter.

## Failure and interpretation

An integrity failure prevents a verified report. Retain the failed
worker and its input receipts under the dispatcher's sealing policy.
A correctly audited statistical failure remains a reportable outcome.

TRIAL_ONLY characterizes the prescribed trial space. It establishes
neither exact spectral identification nor a rigorous truncation bound.
The scalar ordering alone implies nonnegative ordered separation.
Deterministic core agreement supplies no independent stochastic
replication evidence. The screens supply no simultaneous confidence
guarantee.

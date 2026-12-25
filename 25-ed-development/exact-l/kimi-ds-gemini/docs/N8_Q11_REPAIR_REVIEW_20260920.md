# N=8 q11 joint-degenerate repair review

**Date:** 2026-09-20  
**Scope:** independent read-only review of the frozen legacy q11 operator path, a bounded adapter repair, and the 40-state cutoff evidence. No Julia computation, cluster query, job submission, or code change to the exporter/adapter was performed here.

## Frozen legacy operator path

The inspected source was X:/research/SO5 DQCP fuzzy sphere/SO5DQCP_branches/so5-dqcp-k-projection_6cf69dc/git_snapshot/dqcp_reproduction/dqcp_k_projection/dqcp_k_projection.jl. Its Windows byte hash differs from the exporter's Linux hash because the checked-out text has CRLF line endings; normalizing CRLF to LF gives the exporter's expected source SHA256 93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf exactly.

build_workspace(spec) creates the frozen operators from the q11 sector basis:

    h_terms = SimplifyTerms(
        GetDenIntTerms(spec.nm, spec.nf, [spec.u0]) +
        GetPairIntTerms(spec.nm, spec.nf, [spec.v0], spec.omega),
    )
    l2_terms = GetL2Terms(spec.nm, spec.nf)
    c2_terms = GetC2Terms(spec.nm, spec.nf, :Sp)

diagonalize_sector wraps each in OpMat(Operator(sector.basis, terms); num_th, disp_std=false). It asks GetEigensystem(H,count; tol=eig_tol,ncv=krylov,...), sorts the returned Ritz energies and columns, then applies all three operators to each vector. The source does not orthogonalize or resolve degenerate clusters and does not test the full state Gram matrix. It only rejects on the maximum H residual.

The source's residual definitions and the outer export gate are:

- l2 = real(v'*(L2*v)), c2 = real(v'*(C2*v)); both residuals are full-action, absolute norms: norm(L2*v-l2*v) and norm(C2*v-c2*v).
- H uses the returned Ritz value E: norm(H*v-E*v)/max(norm(H*v),abs(E),1.0).
- ell is inferred by spin_from_l2(l2), which rounds a nonnegative expectation and uses near(...; atol=8e-4). That label tolerance is too loose to define a joint cluster by itself; compare the raw L² values and verify full action after refinement.
- The exporter accepts H <=1e-7, L² and C² full-action residuals <=5e-7, and vector norm deviation <=1e-8. Its Gram gate is maximum absolute entrywise deviation <=1e-8. The downstream payload validator also checks the Frobenius norm of the full Gram defect against 1e-8; a repair must satisfy both metrics and report both.
- In the frozen q11 configuration, a 40-state request gives count=40, effective ncv=80; the old path has no guard state after index 40.

The controller reports the original q11 failure as a valid rejection: 40 returned vectors, maximum H relative residual 1.220e-10, Gram maximum absolute defect 0.0065845318750887595. The controller also reports that diagnostic job 2581 found all overlaps above 1e-8 inside common (E,ell,C2) groups: (7,8) at E=18.0832975086657, ell=0, C2=14; (20,21,22) at E=19.621553219175, ell=2, C2=10; (30,31) at E=20.2141245059108, ell=2, C2=10. The reported Gram eigenvalue range [0.9968208,1.0041381] has no rank loss in this sector. This supports a narrowly scoped repair hypothesis; it is not a q11 pass and does not certify the other seven sectors or the cutoff.

## Adapter interface and fail-closed conditions

Keep the frozen source and solver output untouched. The adapter should receive the actual sector basis, H/L²/C² OpMats built from the frozen terms above, the sorted legacy energies and state matrix, and declared thresholds. For each candidate joint cluster:

1. Record pre-repair column norms, V'V-I entrywise maximum and Frobenius norm, source Ritz energies, raw L²/C² expectations and labels, and per-state full-action residuals.
2. Form candidate clusters only when every member is within the declared diameter tolerance in energy, raw L², and raw C², and all members have the same ell and C² label. Use an anchored/max-minus-min grouping rule, not adjacency chaining: three successive gaps below tolerance must not merge a group whose total spread exceeds tolerance. Different joint-label groups remain separate.
3. Compute a thin SVD V=UΣW'. Require all requested columns to be numerically full rank under a documented rank_rtol; if σmin/σmax is too small, fail without dropping columns. Use the polar basis Q=U*W', retaining exactly the input cluster span and multiplicity.
4. Diagonalize Hermitian(Q'*(H*Q)) and form the Ritz vectors in that span. Re-sort by the resulting Ritz energies. Re-measure every vector with the original full H/L²/C² actions; do not accept projected-subspace residuals in place of full-space residuals.
5. Require the sorted post-Ritz energy multiset to remain within 1e-8 of the pre-repair cluster energies; require unchanged ell/C² labels, raw L²/C² values within the declared matching tolerance, norms within the existing 1e-8, H residuals <=1e-7, L²/C² residuals <=5e-7, and full 40-state Gram entrywise and Frobenius defects both <=1e-8.
6. Check the final Gram across all clusters. An overlap above 1e-8 across different joint clusters is a hard rejection; never use global QR/Gram-Schmidt to remove it. Keep before/after metrics and input/source/environment hashes in a new adapter provenance record. Describe the payload as adapter-refined legacy-source output, not vectors emitted unchanged by the old source.

If a near-degenerate but distinct H cluster is included under the 1e-8 energy tolerance, H Ritz refinement must recover eigenvectors and satisfy the full action and energy-drift checks. If it does not, reject. If an H-degenerate span contains different L²/C² labels, do not combine it: split by joint labels, and reject if the cross-group Gram defect remains above tolerance. A Rayleigh quotient or a small projected residual alone cannot establish a full-space eigenstate.

Suggested pure-helper negative fixtures are: duplicate/rank-deficient columns; nearly rank-deficient columns on both sides of the declared rank threshold; an overlap between different ell or C² groups; nonzero cross-group overlap above 1e-8; an energy chain with successive gaps 0.9tol but total spread 1.8tol; an H-Ritz energy shift above 1e-8; changed L²/C² label; post-Ritz full H, L², or C² residual above its existing threshold; nonfinite or nonunit vectors; and a cluster cut by the 40-state boundary. The positive fixture should use a small exactly joint-degenerate subspace whose columns are deliberately mixed by a non-unitary full-rank transform, then verify polar+Ritz recovery and all full-action checks.

## 40-state boundary and guard evidence

The v4 reference contains exactly 40 states and no state at index 41, so it cannot independently establish that index 40 is a complete cutoff. The proposed v5 design—solve 48 internally, publish 40 main states, and preserve eight validated guard records/vectors—is a reasonable finite-window gate if it does all of the following on both the old-source reference and the current computed side:

- Revalidate all 48 returned vectors (including guard states) for finite values, norm, H/L²/C² full-action residuals, and full 48-by-48 Gram. The default ncv corresponding to 48 requested vectors is 96, not the old 80.
- Require at least two valid states after the target cluster, with contiguous indices 41 and 42 or beyond, and require a strict E[41]-E[40] > 1e-8 gap. If the energy cluster containing state 40 extends to 41, fail closed rather than silently enlarging the published scope.
- Record the reference and computed boundary gaps, cluster start/end and diameter, number of independently validated guards, residual maxima, and whether the exact 40-state target is closed. The current row matcher must validate these two windows separately before comparing the 40 main-state spectra and multiplicities.
- Treat a cluster wholly inside states 1–40 as complete when it ends at 40 and the 40-to-41 gap exceeds tolerance. Requiring the cluster containing state 40 to be a singleton is sufficient but unnecessarily strict; cluster closure at the requested cutoff is the relevant condition. Conversely, a cluster_stop implementation that grows clusters by adjacent gaps should not be reused for joint-state mixing unless it also enforces a maximum cluster diameter.

Eight guards provide finite local evidence that the returned 40-state boundary is separated and that at least two higher Ritz states were checked. They do not prove that GetEigensystem returned every globally lower eigenstate or establish a rigorous global spectral lower bound. Keep the status scoped to a validated returned Ritz window; full physical acceptance remains subject to all independent N=8 gates.

At the time of this static read, the shared working tree showed consumer code expecting v5 48-state guard fields while the exporter header still showed schema v4 and a 40-state request. This may reflect concurrent edits; perform one final exporter/consumer schema and field audit after the implementation worker finishes. No edits were made here to either worker-owned source file.

## Audit disposition

The measured q11 failure should remain a failure unless the bounded adapter meets every invariant above in all eight sectors and the consumer independently validates the new provenance and both reference/computed windows. No threshold is relaxed, no frozen-source output is overwritten, and this review makes no statement that the postprocessing has passed.

## Static review of the joint-refinement helper v1

The helper snapshot reviewed was `experiments/legacy_q11_joint_refinement.jl` (refinement version `legacy-q11-joint-degenerate-polar-ritz/v1`). It performs a fresh full H/L²/C² action for every input and output state through three callbacks. Its scalar definitions match the frozen source: H uses the source Ritz energy and the same relative denominator; L²/C² use their full raw action minus the measured expectation times the vector. It checks every refined state, all 48 final vectors, both maximum-entry and Frobenius Gram defects, unchanged integer labels, and a 40-to-41 gap with the requested guards. The thin-SVD polar factor and condition-number fail-closed path are sound for preserving the observed span; the projected H Ritz solve is followed by the required full-operator residual checks.

The controller has already sent the implementation worker two issues present in this snapshot: `_energy_clusters` grows clusters by adjacent gaps rather than bounding total diameter, and `_polar_ritz` accepts but never uses the source energy vector. In particular, it has no sorted source-versus-Ritz energy multiset drift check. These are recorded here as known fixes in progress, not as new requests. Without the second check a small high-energy component can enter the input span; polar+Ritz may extract a clean high-energy state that still passes residual tests. Require the sorted pre/post Ritz energies within the declared `1e-8` tolerance for every rotated cluster, including a tail cluster if it is rotated.

The current 48-state tail policy deliberately leaves any energy group touching index 48 unchanged, because its degeneracy closure is unknown, then still demands the complete 48-by-48 Gram be within `1e-8`. This is fail-closed, but it can reject an otherwise valid 40-state target solely because returned guard columns in a same-joint-eigenspace tail cluster are nonorthogonal. A partial, full-rank subspace of an exact common `(E,L²,C²)` eigenspace can be polar-orthogonalized without knowing the eigenspace's full multiplicity; H/L²/C² act within that span, and the final full-action checks test the numerical case. It is therefore reasonable to allow polar+Ritz for the observed tail span only when it remains wholly above the 40-state boundary, has full rank, passes the energy-drift and full-action tests, and the post-refinement 40-to-41 gap plus at least two validated guards still pass. Continue to record the tail multiplicity as `not_assessed_beyond_48`; do not call that high-end cluster complete. If any refinement shifts/reorders the 40-state boundary or loses guard validity, reject.

At this read, the helper exposes `apply_h`, `apply_l2`, and `apply_c2` function callbacks and does not construct operators itself. Its correctness depends on the caller passing actions from the frozen legacy `OpMat(Operator(sector.basis, workspace.*_terms))` objects in the same old q11 M=0 basis. The exporter snapshot still requested 40 states and declared schema v4, and did not yet include or call this helper. That is an integration-in-progress finding: when the worker finishes, confirm the exporter requests 48 from the frozen `diagonalize_sector`, passes those exact legacy H/L²/C² actions into the helper, exports 40 refined main states plus validated guards, and hashes the helper/provenance. No new operator action was run during this audit.

## Follow-up status: v5 adapter and bounded verification (2026-09-20)

This update supersedes the earlier integration-in-progress status above where the two differ. The earlier v1 observations remain historical review notes; the statements below describe the later frozen v5 snapshot.

- The q11 v5 exporter/helper snapshot is frozen for this round. The joint-refinement helper SHA256 is `850a0c21208ce360dde77553276238b3ea74620f23b60f8905e8c1bbde77efe3`.
- Helper job 2587 completed with 23/23 helper tests passing and exit code 0. This is pure-helper evidence; it does not establish a complete eight-sector export or physical acceptance.
- The read-only FuzzifiED 1.3.0 interface review found the adapter calls consistent with the available API: `OpMat(Operator(basis, terms); num_th=num_th, disp_std=false)` for the full H/L²/C² actions, and the `diagonalize_sector` diagnostics value is a `NamedTuple`, so merging the replacement `max_h_residual` field is supported. This establishes interface compatibility, not correctness of an eight-sector numerical result.
- Per the controller's latest status, D integration job 2589's main test exited 0; its robustness test is still running. Do not treat the running robustness test as a pass.
- The v5 path is frozen, but all eight sectors have not yet passed acceptance. The original q11 Gram rejection remains a valid failure until the frozen-source adapter and consumer gates pass on every sector.
- A source-binding gap remains under repair by `acceptance_audit`: the consumer checks the refinement-helper SHA but does not bind the exporter's recorded source SHA to the exporter used for the run, and it does not cross-check the payload's `postprocessing` exporter/helper/version fields against the manifest. The repair is in progress and has not been independently verified or accepted.

### Finite eight-sector acceptance checklist

Apply this bounded checklist independently to each of the eight frozen P×X×Ry sectors in the v5 reference export; it does not add a new physical validation route. The computed-side cutoff remains subject to the runner's existing guard/completeness rule.

1. Preserve exactly 40 published states plus 8 solved guards per sector, with contiguous indices 1:48, sorted energies, finite vectors, and norm deviations at most `1e-8`. Keep sector tags and basis dimensions tied to the frozen contract.
2. For every refined joint-degenerate cluster, require full numerical rank at the declared rank threshold and retain every input column. Recheck that joint labels are unchanged and that the sorted pre/post Ritz-energy shifts stay within `1e-8`.
3. Reapply the frozen full H, L², and C² operators to all 48 final vectors. Require each H relative residual to be at most `1e-7` and each L²/C² absolute residual to be at most `5e-7`; verify the raw L²/C² labels against the original thresholds.
4. Record pre-refinement Gram defects over all 48 inputs as diagnostic evidence and use the declared SVD rank test to reject column loss. On all 48 post-refinement vectors, including overlaps across refined clusters, require both maximum absolute entrywise Gram defect and Frobenius defect to be at most `1e-8`.
5. For the reference export, verify the 40-state boundary from the ordered 48-state window: the state-40 cluster is closed before state 41, `E41-E40` is strictly greater than `1e-8`, and at least two actual, revalidated guards lie beyond the boundary cluster. Recompute and compare the boundary gap/cluster fields with the manifest; fail closed if the cutoff splits a cluster. Independently verify the computed-side cutoff using the runner's existing guard/completeness rule; do not require eight computed-side guards unless that path requests them.
6. Bind the frozen source, exporter, helper, manifest, and evidence identities across the manifest and vector/evidence payloads before accepting any residual or boundary record. The exporter/payload binding repair is still pending independent review.

Passing this checklist would certify the returned, finite 40+8 Ritz windows in all eight sectors under the stated numerical tolerances. It would not prove global spectral completeness beyond the oversampled window or by itself release the full physical acceptance gate.

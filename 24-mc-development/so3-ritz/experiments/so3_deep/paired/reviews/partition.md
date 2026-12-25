# Independent physics review of the proposed common-pattern Monte Carlo

This is an excerpt of the independent source review. The middle of the optional symmetry check was truncated by the transport. No result or formula depending on the omitted passage is used.

**Verdict — Conditional pass for the mathematical design. Hold production until the sampling, stability and verification rules are frozen.**

The proposed correlated MC estimator can recover the intended projected capped Ritz matrices without importing reference energies or eigenvectors. The main remaining risks are incomplete Hamiltonian contributions, stochastic metric instability, nonlinear Ritz bias and an unverified assumption that sharing samples improves precision.

## 1. Physics and contribution identities

Write \(Q_s\) for the analytic columns in sector \(s\), \(\Psi_s\) for their correctly normalized internal projections, and \(P_w\) for the projector onto orbital occupation pattern \(w\).

The essential identities are

\[
G_{s,w}=\Psi_s^\dagger P_w\Psi_s,
\qquad
B^*_{s,w}=\Psi_s^\dagger P_wD^*\Psi_s.
\]

These follow because \(P_w\) commutes with internal rotations, including the stabilizer operations used to reduce the projection kernel. Each contact component \(H_t\) also respects the internal symmetry.

Consequently,

\[
\sum_wG_{s,w}=G_s,\qquad
\sum_wB^*_{s,w}=B_s
\]

provided the angular quadrature is exact on the complete trial columns.

| Property | Individual pattern | Complete sum |
|---|---|---|
| \(G\) symmetric positive semidefinite | Yes | Yes |
| \(B^*\) symmetric | Generally no | Yes |
| \(B^*+UG\) positive semidefinite | Not guaranteed | Yes |
| Fixed spatial angular momentum | Not guaranteed | Yes |
| Internal representation preserved | Yes | Yes |
| Weighted insertion equals full insertion | Not guaranteed | Yes |

Here \(U=2N-1\).

**The proposed grouping is physically legitimate.** In particular, the raw asymmetric insertion is necessary. Replacing it with \(\Psi^\dagger P_wD^*P_w\Psi\) would discard transitions between different occupation patterns and introduce systematic bias.

### Angular quadrature

For equal-\(\ell\), \(M=0\) matrix elements, odd tensor ranks vanish. The remaining ranks are at most \(2\ell\). Thus S requires only the constant moment, and J requires the constant and quadratic moments.

Let

\[
\mu=\frac{N(N-1)}3,\qquad k=\lfloor\sqrt{\mu}\rfloor.
\]

A valid common positive stencil is

\[
W_{N-1+k}=U\frac{(k+1)^2-\mu}{2k+1},
\]

\[
W_{N+k}=U\frac{\mu-k^2}{2k+1}.
\]

All other weights vanish. A coincident quadrature node simply receives the full weight.

This satisfies both required moment identities. Freeze the branch of the stencil and verify the moments using integer or rational arithmetic.

The existing `trace()` in [orbit.cpp](../../../../../../04-so3-ritz/20261215-ising/so3_deep/capped/orbit.cpp#L117) implements a different stencil. The proposed replacement must affect only the measurement insertion. The recurrence generating \(Q_s\) must continue using the complete \(PDP\).

## 2. Highest-priority implementation corrections

### P0 — Preserve every right-side contribution

The implementation should construct

\[
Y=D^*Q,\qquad
B_w^*=\sum_{x\in w}q_x^\top(RY)_x.
\]

The right image must include contributions originating in **every** source pattern. Filtering source words to the sampled \(w\) before applying \(D^*\) is incorrect.

In particular:

- Preserve the \(h=\mathrm{cap}+2\) output rows.
- Preserve both charged J branches and their interference.
- Preserve the exact fermionic signs and charge-dependent kernel factors.
- Apply the subtraction \(-UQ\) exactly once.
- Never truncate the right image back to the parent cap.

The existing [Image implementation](../../../../../../04-so3-ritz/20261215-ising/so3_deep/capped/orbit.cpp#L379) provides the appropriate structural model.

### P0 — Distinguish the two grouping keys

The proposed \(w\) is an appropriate **sampling key**.

The existing `group(x)` in [orbit.cpp](../../../../../../04-so3-ritz/20261215-ising/so3_deep/capped/orbit.cpp#L33) records the separate occupations of the 02 and 31 doublets. It is a finer **rotation-kernel key**.

Retain both. Replacing the latter with \(w\) would admit forbidden rotation matrix elements.

A zero left row can be skipped after its complete contribution is established to vanish. Zero trial amplitude must never justify dropping a potentially contributing right-image row.

### P0 — Use a dedicated two-matrix solver

The existing [spectrum.py](../../../../../../04-so3-ritz/20261215-ising/so3_deep/capped/spectrum.py#L110) expects \(K\), checks joint moment positivity and subsequently combines all three sectors.

The MC experiment needs a separate \(G,B\)-only analysis path. Do not supply artificial \(K\) or T data to satisfy that interface.

Without \(K\), the experiment cannot assess full-Hamiltonian residual widths or certify the accuracy of individual physical eigenstates.

## 3. Stratification and unbiased sampling

The proposed strata are complete for the left trial support.

- \(d=0\) corresponds to the unique pattern with every orbital occupied twice.
- \(d=1\) is excluded by conservation of total orbital magnetic quantum number.
- \(d\le h\) bounds the remaining support.
- J has no left support in \(d=4\).

For each nonempty stratum define

\[
m_s(w)=\sum_{x\in w}\|q_{s,x}\|_2^2,
\qquad
M_{sd}=\sum_{w\in\Omega_d}m_s(w).
\]

With \(A_d\) the sectors having positive \(M_{sd}\), use

\[
p_d(w)=
\frac{0.2}{|\Omega_d|}
+\frac{0.8}{|A_d|}
\sum_{s\in A_d}\frac{m_s(w)}{M_{sd}}.
\]

Freeze the uniform fallback for an empty active-sector set.

For either matrix contribution \(F\), the estimator is

\[
\widehat F_s=F_{s,0}+
\sum_{d>0}\frac1{L_d}
\sum_{i=1}^{L_d}
\frac{F_{s,w_{di}}}{p_d(w_{di})}.
\]

Use the **actual marginal mixture probability**, including when the draw originated from a specific component.

Do not normalize by the observed sum of inverse weights. Do not remove zero contributions or duplicate draws from the statistical denominator.

The uniform floor ensures support. It does not guarantee efficient estimation of signed insertion contributions.

## 4. Additional symmetry checks

I recommend three independent identities.

**Gram positivity.** Every complete \(G_w\) must be symmetric positive semidefinite within a declared floating-point tolerance. The optional additional symmetry argument is omitted here.

## 5. Common versus independent batches

**Keep common S/J draws as the primary design.** Their benefit must be measured.

Use the same pattern draws for:

- \(G\) and \(B\).
- Both sectors wherever supported.
- Both scalar roots.
- All depths and metric cuts.
- Every occurrence of the scalar vacuum.

Maintain independent random streams across seed replicates, batches and strata.

For

\[
s=e_{S,1}-e_{S,0},\qquad
j=e_{J,0}-e_{S,0},\qquad
r=\frac{2s}{j},
\]

the first-order variation is

\[
\delta r=
\frac2j\left[
\delta e_{S,1}
+\left(\frac sj-1\right)\delta e_{S,0}
-\frac sj\delta e_{J,0}
\right].
\]

The sign of the effective cross-sector covariance determines whether sharing improves precision. Positive correlation between individual matrix elements alone is insufficient evidence.

Predeclare a comparison between the full paired covariance and the covariance obtained by removing the S/J cross-block terms while retaining the shared scalar vacuum. This provides a useful independent-sampling variance benchmark without another production wave.

## 6. Stabilization and nonlinear bias

This is the principal statistical concern.

Unbiased matrix estimators do **not** imply unbiased Ritz roots, gaps or ratios. Minimization over noisy matrices introduces selection bias, especially near weak metric directions.

I recommend freezing the following rules.

| Issue | Required treatment |
|---|---|
| Metric rank | Record retained rank in the full estimate and every deletion |
| Cut proximity | Compare distance from the cutoff with sampled metric uncertainty |
| Rank changes | Flag unstable inference and retain every failed deletion |
| Gram negativity | Treat significant negativity as an integrity failure |
| Raw insertion asymmetry | Retain and assess against sampling uncertainty |
| Missing roots | Report missing, without substitutions |
| Root crossings | Preserve ordered-root convention and flag poor separation |
| Nonpositive denominator | Withhold the ordinary ratio and report Fieller status |
| Numerical cancellation | Use compensated accumulation and high-precision whitening |

Use delete-one-**batch** jackknife, recomputing the complete matrix averages, rank selection, whitening, eigenproblem, gaps and ratio for each deletion.

Fieller inference should retain disconnected and unbounded confidence sets. Rank-changing or missing-root deletions invalidate ordinary smooth jackknife inference.

**Predeclare exact \(G\) as a secondary estimator now.** Its construction from the same analytic columns requires no reference spectrum. It provides a clean diagnostic of stochastic metric sensitivity. Specify how the \(-UG\) term is handled in that estimator.

The two independent seed replicates also permit a post-lock diagnostic in which coefficients obtained from one replicate are evaluated against the other replicate’s matrices. This can reveal optimization bias without feeding information back into production sampling.

## 7. Efficiency

The proposed importance law targets trial mass. Large insertion contributions can also arise from small trial amplitudes coupled to substantial right-image amplitudes.

Record per-stratum contribution variance, maximum weighted contribution, cancellation, unique-pattern fraction and computational cost.

Cache deterministic pattern contractions and retain independent draw multiplicities. This preserves the estimator while avoiding repeated expensive evaluations.

Before production, compare the anticipated unique-pattern workload with exhaustive contraction. The full trial-generation and right-image construction costs remain even under pattern sampling. An MC speedup is not established by the proposal alone.

The current ranges for batch count and draws are insufficiently frozen. My recommendation is **64 independent batches per replicate and two independent replicates**, with a single fixed draw allocation chosen from a results-blind resource assessment.

## 8. Independent verification gates

Before accepting any future test wave, require a separate verifier to establish:

1. Exact quadrature moments and pattern partition completeness.
2. Independent determinant-level rotation and contact-transition construction.
3. Agreement of exhaustive pattern sums with the original complete moment definition.
4. Replay of sampled keys, probabilities, multiplicities and raw batch matrices.
5. Independent reconstruction of jackknife estimates and failure classifications.
6. Post-lock comparison against the deterministic capped calculation using identical trial conventions.

The deterministic capped control can establish statistical calibration and implementation agreement. It cannot establish that the capped ansatz exhausts the physical spectrum.

## Review scope

I reviewed the specified `orbit.cpp`, `THEORY.md` and `spectrum.py` sources, together with the required blind-workflow instructions and scientific review guidance. Git access was restricted, so I relied on the dispatcher’s branch verification.

No scientific code was executed, no files were changed, and no outcomes or reference data were accessed. **尚未进行真实数据核验。** No raw test evidence was available for this prospective protocol.

**Final recommendation — Approve the estimator design in principle. Require the P0 corrections, frozen statistical rules and independent verification gates before production authorization.**

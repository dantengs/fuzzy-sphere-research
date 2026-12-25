**CLEAN.** No related empirical information was present in my available initial context or the seven permitted documents. I take the supplied worktree, branch and source revision as given, without independent Git verification. This is an analytical recommendation only.

## 1. Why the existing representation can fail

Write \(G=aI-H\), \(R=G/q\), and \(n\sim\mathrm{Poisson}(\beta q)\). The existing estimator uses

\[
D_n=t^\top R^nt,\qquad K_n=t^\top HR^nt.
\]

Both reduced moments are unbiased, with the common absolute restoration factor \(F=e^{\beta(q-a)}\). The ratio is consistent but generally biased at finite sample size.

For \(E=\mathbb E K/\mathbb E D\), its leading variance is

\[
\operatorname{Var}(\widehat E)
\simeq\frac{\mathbb E[(K-ED)^2]}
{M(\mathbb E D)^2}.
\]

Consequently, denominator concentration and energy influence concentration are distinct problems.

**At modest projection time**, exact contraction removes all randomness conditional on order. Neighboring orders can have very similar conditional energies. A relatively uncommon set of orders can then account for most of the centered variance, even when denominator ESS looks satisfactory. Missing these orders can produce deceptively precise estimates, unstable jackknife errors and substantial finite-sample ratio bias.

**At long projection time**, two mechanisms become more severe.

* The maximum-row-sum rate can exceed the physically relevant growth rate. For analytical reasoning only, let \(\rho\) denote the Perron root of \(G\). The leading contribution behaves as \(D_n\propto(\rho/q)^n\). Its relative second moment grows as
  \[
  \exp\!\left[\beta(q-\rho)^2/q\right].
  \]
  The important orders for the mean and second moment are displaced toward smaller orders than the proposal typically generates.
* The leading propagated direction increasingly dominates both moments and cancels in their ratio influence. Subleading contributions can become concentrated in exceptionally small orders. A sample can consequently miss the very events determining its uncertainty.

Neither positivity nor an empirical ESS screen excludes unseen tails. Meanwhile, repeated multiplication can lose small components, and subtracting nearly proportional numerator and denominator contributions can destroy meaningful precision. Underflow, overflow, cancellation and exactly repeated rounded conditional energies require explicit failure handling.

## 2. Recommended alternative — stochastic boundary-label resolution with a block-norm Poisson rate

I recommend one combined representation. It retains exact four-dimensional internal contraction, samples a genuine physical boundary label, and uses a source-only upper bound to improve order importance sampling.

### Frozen proposal

Keep the original \(H,t,a,G\) and gauge. Define

\[
q_0=\|G\|_\infty,\qquad
b=2^{\lceil\log_2\max(1,\beta q_0)\rceil},
\qquad q=\|G^b\|_\infty^{1/b}.
\]

Compute this bound through scaled repeated squaring, retaining only the scalar rate for sampling. This requires no eigenvectors, eigenvalue solver, reference data or order summation.

For every draw independently generate:

1. All prescribed layer orders from \(\mathrm{Poisson}(q\,dt)\).
2. One uniform label \(J\in\{0,1,2\}\), using the same stream.

Set \(n\) to the total order, \(w=(G/q)^nt\), and \(c=Ht\).

Partition the four boundary components into

\[
S_0=\{0\},\quad S_1=\{1\},\quad S_2=\{2,3\}.
\]

The fourth component belongs with the third because the trial has zero fourth amplitude while its Hamiltonian insertion need not vanish there.

### Paired estimator

For the sampled label return

\[
D=3\sum_{i\in S_J}t_iw_i,\qquad
K=3\sum_{i\in S_J}c_iw_i.
\]

Restore both absolute moments with \(F=e^{\beta(q-a)}\). Use the unchanged ratio of retained means and odd-minus-even gap.

Uniform averaging over the three labels recovers exactly \(t^\top w\) and \(t^\top Hw\). Poisson averaging therefore recovers the two required continuous projected moments. The estimator includes every coherent trial cross term and the complete Hamiltonian insertion.

Every label has positive denominator support here, including order zero. No division by an individual small component is needed.

### Why this should be more robust

The block norm gives the analytical bound

\[
\rho\le q\le 4^{1/(2b)}\rho
\]

by symmetry and the relation between induced infinity and spectral norms. Thus the leading-mode proposal mismatch is controlled prospectively through the projection length. No spectral quantity enters implementation.

The boundary label supplies physical fluctuations even when propagated vectors approach a common direction. The three conditional contributions generally have distinct insertion-to-overlap ratios. Their probabilities remain fixed and substantial at every projection time.

This is genuine importance sampling of an exact boundary decomposition. It sacrifices some conditional variance reduction to avoid relying exclusively on small differences between nearly identical order-conditioned energies. It does not guarantee smaller energy variance or passage of any gate.

## 3. Freeze and validation requirements

Preserve the complete stage schedule, layer meshes, total times, 512 retained draws per parity, original discards and all existing statistical and reference gates. Use exactly one fresh `PCG64([20261221,301..305,trial])` stream per parity and stage, in stage order. Freeze the within-draw generation order and record the label alongside existing raw fields.

Independent validation should establish:

* **Physics** — retain the reviewed signed pair contractions, gauge, exchange, trial normalization and coherent odd trial. Verify the grouped boundary identity componentwise, including the fourth insertion term.
* **Projector** — verify order zero, adjacent-order insertion after label averaging, midpoint commutation, layer composition, absolute restoration and independently reconstructed block norms.
* **Arithmetic** — use scaled powers and checked restoration. The new \(G/q\) need not be substochastic. Replace the old representation-specific unit-bound assertion with a proved scaled-power bound, preserving fail-closed arithmetic checks.
* **Statistics** — independently reconstruct every unchanged window, paired jackknife, influence and weight gate, Poisson-tail diagnostic, comparison and stopping decision. Additionally record label counts and label-resolved influence for sealed diagnosis, without conditioning inference on them.

The independent reference interface remains unchanged. Projection adequacy remains a separate physical question, and no stochastic redesign guarantees asymptotic resolution at the fixed times.

**Recommendation:** adopt this as a separately frozen candidate for independent review. No execution, testing, stage advancement or release is authorized.
# PHYSICS_READY_FOR_N5_CONVERGENCE

Verified the sole production change in slabs(). Zero initialization keeps both auxiliary cross-spin blocks zero. The author reports the targeted repeated-call test passed with poisoned empty storage and zero field. Settings unchanged.

Separate convergence_compare.py snapshot SHA256 a193a36cc4328cdcff3a87f44b8d8eea242b23edeb1b284d60311bf82fbda95a matches PLAN 4–5 and uses the existing local and required change gates. Source inspection only.

CLEAN at entry. Source-only prospective N5 review. No empirical inputs or physical runs.

* Ordered pair projectors, field sign, trial ordering and parity agree. ED resolves L² within X and rotation blocks, checks eigenpair residuals and compares half-time spectral G,K with the full exponential using pairwise scales. H ≥ −Nh bounds growth of exp(−βH) by exp(βNh). No fitted normalization.
* With zero spin-off-diagonal auxiliary blocks, E[z²]=0 and E[z(−z*)]=−dt for nonidentity channels. Integrating the omitted imaginary identity gives exp(−βλ₀N/4). Every half ends on QR. Conjugate left and ordinary right det R multiply both SVD cofactor insertions before trial mixing. Log and conditioning gates screen numerical range.
* IID draws need no burn-in. Three independent 8192-pair runs per cell, disjoint halves, joint ratio/gap jackknife, influence, phase, G precision and G/K concentration tests expose unstable denominators and dominant paths. Unseen tails remain possible. Small jackknife errors alone cannot establish convergence.
* All nine points require both steps, all repeat and half checks, matching continuous matrices and energies, all pairs of the deepest three times and independent sector-minimum checks. Full SE ≤0.035, deep differences ≤0.10 and ED projection bias ≤0.05 prevent a noisy or short plateau passing. Apply plan gates 4–5 after both locks. MC tables alone do not decide. Missing or failed tests stop advancement.

- contract_commit 7f72bca7ec883d2f5b57dea2a05726d81decce63
- contract_digest 389d462945edba65a65553db66f07db5ac7d802c9d7d976deab813c568bd4d09
- plan_digest f64a6d72b23001962cfedf2d5be0f06bb060c7ba677aafda3860baacc8c4e2dc
- mc_commit 61c2b296d4c4a631b4af28261b36e17a09b44dac
- ed_commit 87211b6d01a104cd9167f80947003a07f92a430b

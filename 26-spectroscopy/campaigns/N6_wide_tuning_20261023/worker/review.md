# Independent review: N6 affine export and wide root scan

Reviewed 2026-10-23. Scope: source/design review only; no SSH, submission, eigensolve or edits to the exporter/scanner. The exporter was read in full, alongside the saved production-source audit and the matching `model.jl` / `tuning.jl` assembly API.

**Verdict: approve the design with the numerical/scope conditions below. No blocking Hamiltonian-construction or sign error found in `export_n6_affine.jl`.** Execution results remain to be checked.

## Exporter

- `A=H(0)`, `B=H(0)-H(1)` agrees with the production `H(g)=H_den-g H_pair`. Each dense column is obtained by the actual production matvec; Casimir is also built through the production API.
- The extra `(sA,sB,L)=(0,0,1)` assembly uses `BuildCompSpace(...,2)` consistently with the production `2L` argument. Full-space export and the expected dimensions are appropriate fail-closed checks.
- Casimir diagonalization before energy diagonalization is the correct way to avoid arbitrary C2 labels inside SU(4)-degenerate energy eigenspaces at g=0. Target C2=0 and3 are unambiguous low-Casimir representations.
- Disabling exchange reduction retains the full space. Production notes state the C2=0 singlet lies in X=+; consequently selecting C2=0 in the full diagonal block recovers the singlet anchor without losing it. This is not a PH-parity certification.
- The frozen-g energy regression, nontrivial-g matvec comparisons including g=10, symmetry/commutator gates and binary checksums are appropriate. Consumers must reshape column-major and symmetrize consistently with the exporter's regression.
- Only model/tuning files are pinned against expected hashes; the full source digest is recorded, not compared with an expected digest. Preserve the export job's frozen source archive/commit and production project/dependency provenance alongside the output. Do not describe the two-file check alone as verification of every dependency.

## Root bounds

Let K_i=B_i-cI using the same c for all three anchors, and b_i=||K_i||_2 in the projected target sector. The common shift cancels from G=2E_t-3E_J+E_0 because 2-3+1=0. Weyl's bound gives

    |G(g)-G(m)| <= (2b_t+3b_J+b_0)|g-m|.

Thus `|G(m)| > L_G*h + error_margin` excludes a zero in `[m-h,m+h]`, including at nondifferentiable lowest-level crossings. A Frobenius norm is a safe but looser upper bound if used instead of the spectral norm. Using separate c_i in this first-derivative bound requires restoring their weighted constant slope; the common-c proposal avoids that issue.

For a simple lowest eigenvalue with midpoint gap delta_i=E_i,2-E_i,1, require

    delta_lower_i = delta_i - 2*b_i*h - gap_error_margin > 0.

Then the same eigenvalue stays isolated throughout the interval and

    |E_i''(g)| <= 2*b_i^2/delta_lower_i,
    |G''(g)| <= 4*b_t^2/delta_lower_t
                  + 6*b_J^2/delta_lower_J + 2*b_0^2/delta_lower_0.

The test `|G'(m)| > M_G*h + derivative_error_margin` therefore certifies a fixed derivative sign for the numerically represented problem under these bounds. A signed endpoint bracket plus that test supports one and only one root in the interval. Same-sign endpoints plus monotonicity support no root there.

At an anchor degeneracy, a single arbitrarily selected eigenvector does not give an unambiguous derivative of the lowest branch. Do not use its HF derivative for the isolated-eigenvalue monotonicity test. Keep the Lipschitz procedure, subdivide, or retain the interval as unresolved. If one-sided derivatives are needed, diagonalize the perturbation in the full degenerate eigenspace.

## Mandatory scan accounting

1. G and F have the same relevant roots only where `E_J-E_0>0`. A sufficient interval check is `gap_J(m)-(b_J+b_0)*h-gap_error_margin>0`. Otherwise record the possible gap-closing/undefined region separately. Simultaneously degenerate anchors can give G=0 while F is undefined.
2. Keep the production definition: at each g take the lowest energy in the selected C2 subspace. Overlap tracking is diagnostic and must not silently substitute an excited diabatic branch.
3. Evaluate endpoints g=0 and10 explicitly. Include boundary roots, merge overlapping candidate brackets carefully, and distinguish sign-changing roots, possible tangent/cusp roots and unresolved intervals. A finite resolution or budget stop must never be relabeled as root-free.
4. Record complete interval coverage of [0,10], with every interval either excluded or assigned to a retained candidate/undefined category. Otherwise a list of found roots is not an exhaustive scan.
5. Numerical margins must cover the actual symmetric matrices, C2-projection leakage, eigensolver residuals and rounding. An HF derivative margin is a different quantity from an energy/G margin. Check leakage norms for projected A and B, whose combined effect grows as epsilon_A+|g|epsilon_B. The exporter currently checks one regression-vector H residual; the scanner can calculate the full projection leakage from exported full matrices.
6. The resulting certificate is a numerical bound-based scan of the exported double-precision model, not formally verified interval arithmetic or proof about the exact many-body Hamiltonian.

## Physical scope

The selected E0 is the lowest C2=0 level in `(0,0,L0)`, not a globally certified ground state. Full-C2 inspection of that block checks every representation present in that block, not every L0 representation or every angular-momentum sector. The extra L1 block and other exported full blocks provide useful failure diagnostics but do not close that global gap.

If another exported state lies below the selected E0, retain any mathematical G root but flag its vacuum/physical interpretation as invalid or unestablished. Conversely, absence of a lower state in these four blocks is not a proof of a global vacuum.

Even an exhaustive numerical root count in [0,10] would concern this finite-N matching equation. It would not independently prove stress/current conservation, a thermodynamic critical point, elimination of all CPT scaling fields, or small OPE corrections. These qualifications do not prevent the requested scan from resolving whether the saved root is the only numerically supported root in the authorized interval.

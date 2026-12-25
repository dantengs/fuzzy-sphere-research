# Ground projection r1 ED handoff

CLEAN. Commit 58f44b35f02e865319e8653f6f7ba7d528c1aece under experiments/ising_fuzzified_benchmark.
Exact contract cc9fa5d975f4e5752e035c523010bf84406e5783, SHA-256
3892ff2bd2bfab69a528fe454ce53c37c23b08e656b33590e49b1ec9a5e960a3. Stage ground.jl, model.jl, n5_ground.sbatch
and GROUND_CONTRACT.md. Do not run the previous run.jl.

After independent scientific review, joint freeze and root authorization,
from a private ED working directory on ResearchCluster with SRC the absolute
deployed script directory and OUT a fresh absolute directory

    sbatch "$SRC/n5_ground.sbatch" "$SRC" "$OUT" 58f44b35f02e865319e8653f6f7ba7d528c1aece

normal, epyc9755, one CPU, 4 GiB, 30 minutes. Julia 1.11.7 and FuzzifiED
2.0.1 from /scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified
(runtime/julia-1.11.7/bin/julia, project-r4, depot-r4). No installation.
Deterministic full dense ED. No ED time step, warmup or random seed.

All nine points. GetDenIntTerms applies up/down projectors once with
J=4,3 and the existing fixed-sum pair check. H uses -h times Pauli flip.
GetPolTerms with the same flip divided by 5 measures X/5. No offset.
Confs restricts only Ne=5 among ten modes. Every magnetic and flavor
sector is present. Use only D, the normalized ascending product of plus
spinors. Verify X D / 5 = D. No four-boundary calculation.

E0 is the minimum of the entire fixed-number spectrum. Multiplicity
counts the cluster within 2 eta of E0. eta combines Hermiticity and
full eigensystem Frobenius residuals, orthogonality error and a roundoff
allowance scaled by max(1,max abs energy). Report cluster width and gap
to next level. q is squared norm of the full cluster projection of D.
For a=sqrt(q), estimate uncertainty da by orthogonality error plus
2 eta/(gap-2 eta), capped at one, or one if unresolved. q_low and q_high
square the clipped amplitude endpoints. These are numerical resolution
estimates, not certified bounds. Veto x0 if gap <= 4 eta, a <= da or
eigensystem checks fail. Keep the reason. Otherwise x0 is polarization
in normalized P0 D, including in a degenerate ground space.

ground.csv has one row per point and total beta 0.5,1,2,4. E_beta and
x_beta use W=exp(-beta H/2)D and divide expectations by W dagger W.
The same continuous target serves dt 0.025 and 0.0125. Compare to E0
and x0 separately. Projection residual is relative disagreement with
direct matrix exponentiation, limit 1e-9. Preserve flags and blank missing
values. No state vectors exported. Keep outputs private until lock.

Source-only checks passed. Julia syntax and all numerical checks remain
for the allocated execution team after review. No physical run here.

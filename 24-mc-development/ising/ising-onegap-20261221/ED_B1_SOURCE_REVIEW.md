# B1 independent ED source review

**Continued CLEAN.** No outcome or trend exposure. Static review of the reporting amendment only. No numerical execution or runtime validation. No source blocker for the sealed refresh.

## Comparison interface

Verified codex/ising-onegap-fuzzified at 4b38d211788554bb598158ecfc089fcd439865bc, direct parent 0f02ab686aa56bfeb524eeb5f88b6025b29b9630.
ED_REFERENCE_SCHEMA.md SHA-256 8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6
Original ONEGAP_CONTRACT.md SHA-256 a44f2d47d6242fb23070f7e46e8e5bf1a17552641e7c59b4b43cce2a8c47327a

The complete Git diff changes only experiments/ising_fuzzified_benchmark/onegap.jl (blob 696aa46ccc0ee64b0c881f5dc764a7ea5d7854d4), within projected at new lines 73–84, 92–100 and 103–105. model.jl remains blob cb469420da4e0118da5c50408a595e192c115a26. Pair kernel and coherent trials (model.jl:12–50), assembly, symmetry, eigensystems and support rules (onegap.jl:4–67), both propagators, Z, E and relative discrepancy tests (69–72,85–91), settings, stages and existing tolerances are unchanged. Added uncertainty validity checks only.

## Assessment against B1

- **Common errors** (onegap.jl:73–81, schema:28). In each fixed up-count block the interaction sums k(5−k) opposite-flavor pair operators, each of spectral norm V0 by orthogonal projectors. Taking the maximum across blocks and adding the one-body norm scale gives 6V0+5h even though the field mixes blocks. This motivates the assembly scale. A adds the Frobenius asymmetry defect and a γ allowance on that scale. Symmetric assembly errors rely on the assumed normwise accuracy. γ = 10 n eps(Float64) and the final 4γM for Rayleigh arithmetic are first-order safety allowances, with no proof of those constants.
- **Absolute estimate** (onegap.jl:77–99, schema:30–36). M is the Frobenius norm and dominates the spectral norm. Expanding the two normalized quadratic forms gives disagreement at most 2MΔ in exact arithmetic. The reported r uses unnormalized vectors and remains a diagnostic. The extra A accounts for the operator in the quotient. θA accounts separately for its effect during propagation.
- **Reference path** (onegap.jl:42–49,81–84,92–98). Assuming the Hermitian reference minimum is covered by the global energy margin and the dense exponential has the modeled backward accuracy, b covers the argument perturbation. The Duhamel integral over unit time gives a first-order vector scale bG using the common semigroup growth envelope G. Trial construction and final multiplication add two γG allowances. For direct vector d and exact vector x, the triangle and reverse triangle inequalities give normalized distance ≤ 2‖d−x‖/‖d‖. This yields the implemented A + 2M[Δ + 2G(b+2γ)/‖d‖] + 4γM. β and θ have inverse energy units. b, G, γ, Δ and relative vector errors are dimensionless. A, M, η and u have total energy units. A small direct norm amplifies the estimate. The global margin, stable kernels and normal-range assumptions remain conditional. Shared mistakes can escape both paths. No certification or statistical interpretation follows.
- **Row and propagation** (onegap.jl:99–105,133–150, schema:14–24,40–44). Tuple slicing preserves the original fields and appends three uncertainties. Exact headerless order follows.

    finite,beta,theta,Zeven,Eeven,reven,Zodd,Eodd,rodd,odd_minus_even,u_beta_even,u_beta_odd,u_beta_gap

For each β the gap uncertainty sums both finite estimates. For infinity use global η, odd η and their sum respectively. The comparison role computes p = EDβ − ED∞, u_p = uβ + u∞ and P = |p| + u_p for each observable. Schema screens match B1 including the finite residual, projection and separate fine versus infinity errors. No quadrature or independence assumption. These downstream quantities are outside the CSV.

## Acceptance and next step

onegap.jl:87–105 rejects invalid Z, E or excessive discrepancy and requires finite nonnegative column uncertainties. Their sum is nonnegative and checked for overflow. A zero direct vector would fail the discrepancy or uncertainty checks. Lines 138–156 can write finite before rejecting unsupported states. Keep cluster_only, unresolved and absent_or_unresolved explicit. Require successful job and process plus exactly meta, assembly, global, odd, gap, finite, complete in order with both states supported and all schema:22 checks, including repeated asymptotic consistency. Reject failure, missing, partial, duplicate, malformed, inconsistent or invalid records even without a failure row. Missing, negative or nonfinite uncertainty leaves comparison unresolved. Preserve all attempts and surface failure to the operator. Never backfill or pool prior rows.

Root may refresh the single coupling on allocated epyc9755 using the unchanged offline Julia 1.11.7 / FuzzifiED 2.0.1 runtime from RUNTIME_NOTES.md. Append to that Julia command once per stage

    /absolute/snapshot/experiments/ising_fuzzified_benchmark/onegap.jl NEW_OUT 4b38d211788554bb598158ecfc089fcd439865bc STAGE

Use literal stages 0.5, 1 and 2 in separate fresh attempts with nonexistent output directories under existing private parents and separately sealed streams and artifacts. Verify snapshot and metadata externally since lines 108–116 check hash syntax only. No additional standalone check is needed for this amendment. Each science invocation runs the unchanged built-in checks before projection (119–150,161). One continuous β=2 row serves both step sizes. This authorizes only independent ED preparation. No MC advancement, evidence of passage, escalation or unblinding.

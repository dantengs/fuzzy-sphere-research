# ED reference.csv • B1

Continued CLEAN. Result-free interface for independent comparison.
Source 4b38d211788554bb598158ecfc089fcd439865bc on codex/ising-onegap-fuzzified
Parent 0f02ab686aa56bfeb524eeb5f88b6025b29b9630
ONEGAP_CONTRACT.md SHA-256 A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A
Julia 1.11.7 and FuzzifiED 2.0.1. N=Ne=5, h=3.160, V0=9.5, V1=2.0.
Stages 0.5, 1, 2 designate total beta. Both dt values at beta 2 use one continuous row.

## Headerless CSV

First token is literal. One science file per required stage, exactly these rows in order.

    meta,source,contract_sha256,julia,fuzzified,stage,N,Ne,h,V0,V1,absolute_total,D,sum_Di_over_sqrt5,half_beta
    assembly,odd_dimension,max_sign_error,max_asymmetry,max_commutator
    global,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state
    odd,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state
    gap,odd_minus_global,eta_sum
    finite,beta,theta,Zeven,Eeven,reven,Zodd,Eodd,rodd,odd_minus_even,u_beta_even,u_beta_odd,u_beta_gap
    complete

Final four meta tokens are literals. Match pins to verified staged files, versions and all fixed metadata. Match beta to stage and theta to beta/2. Require successful exit, complete records, consistent repeated asymptotic data and dimensions, positive Z, correct differences and sums, and supported in both state fields. Preserve cluster_only, unresolved and absent_or_unresolved verbatim. Any of these, failure,phase,message anywhere, missing/duplicate/malformed records, inconsistent metadata or invalid fields makes comparison unresolved and stops progression. check,pass is preflight only. Require finite numeric fields except separation may be Inf when no external level exists. All uncertainty fields must be present, finite and nonnegative. Never impute old rows or pool attempts.

E, gaps, widths, separations, eigensystem residuals, eta and u are absolute total energy units. beta and theta are inverse energy. Z is squared norm. r is relative vector discrepancy. Orthogonality defect, weights and estimated weight endpoints are dimensionless. Dimensions and multiplicities are counts. Assembly maxima are raw diagnostics in the frozen numerical convention, mixing energy and dimensionless checks.

## Absolute numerical estimates

These estimates are conditional on correct operators, stable Float64 kernels, normal-range arithmetic and first-order roundoff. They are not certified bounds or statistical standard deviations. For n fixed-number basis states use gamma=10 n eps(Float64), ten length-n accumulation scales as a safety allowance for small dense operations, including coefficient evaluation. M=Frobenius norm of H dominates its spectral norm. Common assembly allowance A=norm(H-H',F)+gamma (5h+6V0) includes measured asymmetry. Five one-body flips and at most max k(5-k)=6 opposite pairs with projector norm V0 set the uncancelled scale. Assume normwise assembly accuracy on this scale. This cannot detect common implementation mistakes.

For each trial let w be spectral and d dense-exponential half evolution. Delta is the Euclidean distance between their individually normalized vectors. The difference of normalized Rayleigh quotients is at most 2M Delta by expanding in the vector difference. This alone measures disagreement only.

Model dense exponential backward error by gamma max(1,theta M) in its argument. Include shared assembly via b=theta A+gamma max(1,theta M). Use G=exp(theta (eta_global-E_global)+b) from Hermitian semigroup growth with global spectral margin and perturbation. Integrating the exponential perturbation along the evolution gives scale b G. Allow gamma G each for trial construction and final matrix-vector multiplication. Normalization at most doubles the vector error divided by norm(d). Thus for each column use

    u_beta = A + 2 M (Delta + 2 G (b + 2 gamma)/norm(d)) + 4 gamma M

The final allowance covers matvec, numerator, denominator and division/normalization rounding. The reference path and spectral path share inputs. No independence is assumed.

## Propagation

Use q = even, odd, gap. Pair even with global and odd with odd. Gap always subtracts even from odd. Use u_beta_gap = u_beta_odd + u_beta_even. Use global eta, odd eta and their sum eta_sum respectively for u_infinity. Propagate additively throughout.

- Report r_beta,q = MC_beta,q − ED_beta,q. Screen abs(r_beta,q) ≤ 4 sigma_MC,q + u_beta,q.
- Report p_beta,q = ED_beta,q − ED_infinity,q separately with u_p,q = u_beta,q + u_infinity,q. Screen abs(p_beta,q) ≤ sigma_fine,q + u_p,q. Report P_q = abs(p_beta,q) + u_p,q for resolution claims.
- Report MC_fine,q − ED_infinity,q with sigma_fine,q and u_infinity,q separately. No quadrature of ED uncertainties.

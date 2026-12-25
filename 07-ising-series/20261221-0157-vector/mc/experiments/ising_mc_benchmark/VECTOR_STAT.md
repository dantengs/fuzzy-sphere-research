# VECTOR_STAT.md — Prospective blind statistical protocol

## 1. Scope and independence

Bind VECTOR_SCOPE.md, VECTOR_CONTRACT.md, ONEGAP_CONTRACT.md and the applicable protections of BOUNDARY_PLAN.md §§7–9, SERIES_STAT.md §§3–5 and ED_REFERENCE_SCHEMA.md. MC base a8d64d40633395c92c1ddf7126e63dffc735c584, independent ED base 4b38d211788554bb598158ecfc089fcd439865bc. Freeze reviewed additions and effective configurations separately before sampling. No execution, transition or release authority.

Only N=Ne=5, h=3.160, V0=9.5, V1=2.0. Add one coherent vector trial in L=1, M=0, exchange parity −1. Preserve all cross terms, absolute normalization, full Hamiltonian insertion and total energy conventions. Require independent signed physical, algebraic, stochastic, arithmetic, reconstruction and comparison prechecks, including trial symmetry, sector closure, support, label averaging where applicable and exact layer composition.

Keep MC, ED and comparison inputs independently sealed. No reference solutions or historical observations enter MC. No MC observations enter ED. Previously sealed scalar measurements enter comparison only as authenticated, matching-stage, read-only estimates, errors, diagnostics and decisions. Require their original provenance, applicable locked PASS and reference evidence. Never remeasure, reconstruct estimates from scalar draws, pool, replace, reselect or revise scalar decisions. Missing matching evidence blocks dependent conclusions.

## 2. Frozen vector sampling

| index | stage | total beta | dt | layers | discard | retain |
|---|---|---:|---:|---:|---:|---:|
| 1 | pilot | 0.5 | .025 | 20 | 64 | 512 |
| 2 | warm | 0.5 | .025 | 20 | 128 | 512 |
| 3 | middle | 1 | .025 | 40 | 128 | 512 |
| 4 | long | 2 | .025 | 80 | 128 | 512 |
| 5 | fine | 2 | .0125 | 160 | 128 | 512 |

One fresh PCG64([20261221,400+index,2]) per stage. Freeze basis, rate, proposal, random call order, paired moments, restoration and raw schema before sampling. Generate discards identically. No extra streams, thinning, pooling, controls, adaptation, replacement or order truncation.

Verify every ordered slot from −discard through 511, seed, metadata, layer counts, half sums, sampled labels where applicable, finite paired reduced moments (D,K), positive D and valid absolute restoration. Retain multiplicities. Reject missing or duplicate slots, arithmetic loss, warnings, exceptions, incomplete or inconsistent summaries. Exclude all discards from inference.

## 3. Vector diagnostics

Independently reconstruct absolute Z and numerator from retained means and the frozen common prefactor. Use E=Kbar/Dbar. Preserve paired sampling throughout. Report signed absolute Z discrepancy against ED descriptively.

Use main and short [0,512), first [0,256), last [256,512). Use contiguous blocks from each left edge, length 32 except short length 16. For E and Dbar separately recompute each paired block deletion x_j. With B blocks and deletion mean m, retain

    SE²=(B−1)/B sum_j (x_j−m)²
    bias=(B−1)(m−x)
    max_delete=max_j |x_j−x|.

Require positive full and deleted denominators, finite statistics and positive energy SE in every window. Only main energy SE s enters physical screens.

For M=512 and main Y_i=K_i−E D_i require

    s_iid²=sum_i Y_i²/[M(M−1)Dbar²] > 0.

Preserve every gate.

- For weights w_i=D_i and separately w_i=Y_i², require (sum w_i)²/sum w_i²≥64 and max w_i/sum w_i≤1/8.
- Dbar>5 SE(Dbar). Main/short energy SE and s/s_iid each in [0.5,2].
- Main energy |bias|≤0.5s and max_delete≤2s.
- First versus last E and Dbar separately within four quadrature SE. Zero-SE contrasts require exact equality.

Report nominal iid count, retained order extrema, Poisson(beta q) probabilities strictly outside each endpoint and M times each probability, and max|Y_i|/(M Dbar). For sampled labels preserve counts, weight shares, squared influence shares and signed influence sums divided by M Dbar using global centering. Descriptive only. No label selection, tail completion, uncertainty floors or repairs.

## 4. Comparison quantities and covariance

At each stage let G,S,V denote matching even, scalar odd and vector energies. At infinity use global ground, lowest scalar odd and lowest specified vector sector energies. Define

    A=S−G, B=V−G, R=B/A.

Preserve original G,S,A screens. Newly monitor V,B,R. Use the identical locked G in both gaps. Treat distinct sectors and stages as independent MC source streams under the frozen sampling design. Shared derived quantities remain correlated.

    s_A²=s_S²+s_G²
    s_B²=s_V²+s_G²
    cov(A,B)=s_G²
    s_R²=[s_V²+R²s_S²+(R−1)²s_G²]/A².

Use first-order propagation for R and no additional gap jackknife. Retain the joint covariance by propagating the diagonal source covariance through these definitions. Independent stage differences add covariance matrices. Reused references and repeated screens supply no independent replication.

Require |A|>4s_A before MC ratio inference. Also report the correlated four-SE Fieller set of real r satisfying

    (B−rA)²≤16[s_V²+r²s_S²+(r−1)²s_G²].

Require a finite bounded interval with valid endpoints for a stable ratio. Otherwise mark UNRESOLVED_RATIO, suppress ratio inference and stop dependent progression. This separation check permits either denominator sign. Physical positivity is assessed separately.

## 5. Independent reference evidence

Apply the locked scalar ED schema and equivalent independently frozen vector requirements. Verify pins, conventions, dimensions, projector completeness, fixed-number and symmetry checks, multiplicities at fixed M, residuals, trial weights and support, positive absolute norms, complete records, matching beta and theta=beta/2. Preserve distinct cluster_only, unresolved and absent_or_unresolved blockers.

Require consistent repeated asymptotic records and identical continuous references at repeated beta. Cross-check shared scalar reference quantities and all supplied differences and uncertainty sums. Reject inconsistent records. Require independently supplied finite nonnegative absolute numerical uncertainties for each energy at finite beta and target eta at infinity, and the contracted vector normalization uncertainty. Never infer energy uncertainty from vector discrepancy or MC agreement.

Add absolute ED energy uncertainties for gaps. For ED ratio require |A|>u_A. Evaluate (V−G)/(S−G) at all corners of the three energy uncertainty intervals using the same G throughout each corner. Retain extrema and use maximum absolute displacement from the central ratio as u_R. Apply separately at finite beta and infinity. Undefined or unbounded reference ratios block ratio comparisons. Numerical allowances are conditional estimates without independence assumptions.

## 6. Stage decisions

For each applicable x in G,S,V,A,B,R preserve the locked scalar evidence and record independently

    r_b=MC_b−ED_b
    |r_b|≤4s_b+u_b
    p_b=ED_b−ED_inf
    up_b=u_b+u_inf
    P_b=|p_b|+up_b.

Require matching finite compatibility, valid source diagnostics and stable comparisons at every stage. Report MC_b−ED_inf separately with its errors. Projection adequacy and physical positivity do not gate earlier stages.

- Pilot qualifies only the initial setting.
- Warm requires |warm−pilot|≤4 hypot(s_warm,s_pilot) for each quantity. Stream and discard change jointly.
- Report middle−warm and long−middle with quadrature SE. Require no trend or plateau.
- Fine requires d=fine−long, sd=hypot(s_fine,s_long), |d|≤4sd for every quantity. Report |d|+4sd descriptively.

Exact validated Poisson composition gives zero discretization allowance. The step comparison probes grouping and reproducibility. No convergence-order fit.

Each transition requires independently reviewed locked PASS and fresh ROOT authorization. Fine permits separate final assessment only.

## 7. Final qualifications

For every required quantity separately require

    |p_2|≤s_fine+up_2
    |MC_fine−ED_inf|≤4s_fine+u_inf+P_2.

Report projection adequacy and projected agreement separately. Preserve INSUFFICIENT_PROJECTION even after finite agreement.

For each gap X=A,B distinguish supported ED positivity X_inf−u_inf,X>0, valid fine MC positivity X_fine−4s_X>0, and projected lower limit

    L_X=X_fine−4s_X−P_2,X.

Projected gap resolution requires all relevant stages passed, supported ED positivity, adequate projection and projected agreement for both constituent energies and that gap, and L_X>0. Preserve the original scalar verdict. Report UNRESOLVED_NONZERO_GAP for nonpositive limits.

A projected positive ratio requires both resolved positive gaps, stable finite and reference ratios, all ratio gates, adequate ratio projection and projected ratio agreement. Require the projected denominator lower limit L_A>0. Report R_fine, its propagated SE, Fieller interval, projection allowance and asymptotic reference separately. No ratio claim substitutes for individual gap evidence.

Keep sector energy, finite gap, asymptotic gap and ratio qualifications distinct. Missing prerequisites mean insufficient evidence. A blocked ratio cannot establish or overturn a separately supported energy or gap conclusion. No unrestricted excitation ordering, criticality or scaling-dimension claim.

Four-SE screens and linearized errors guarantee neither marginal nor simultaneous coverage. Limited draws cannot exclude unseen influential events. Compatibility establishes no requested relative precision.

Stop at the first required failure or unresolved gate. Preserve every attempt, partial record, signed difference, uncertainty component and blocker. Distinguish NOT_YET_AUTHORIZED from blocked or missing evidence. No retries, expansion, selective omissions or automatic progression. Keep empirical content sealed through independent comparative lock and explicit release permission.

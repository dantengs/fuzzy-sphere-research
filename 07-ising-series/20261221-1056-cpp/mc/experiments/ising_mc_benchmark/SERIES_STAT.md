# SERIES_STAT.md — Independent Poisson projector MC, prospective v1

## 1. Scope and authority

Standalone protocol for SERIES_PROPOSAL.md §5 and SERIES_ANALYTIC_REVIEW.md.
Preserve ONEGAP_CONTRACT.md and every earlier Gaussian AF protocol unchanged.
Base snapshot 38209b06258dd66a9fd498a7298ffaf11b2af478.
N=Ne=5, h=3.160, V0=9.5, V1=2.0 only. Use the contract Hamiltonian,
normalized D and coherent sum_i D_i/sqrt(5), including all cross terms.
Report total even and odd trial energies and odd minus even gap only.
Asymptotic targets are global ground and lowest L=0 exchange-odd energy.

Before sampling independently review and lock sources, effective configuration,
operator conventions, statistical implementation, comparator and ED interface.
Require independent signed assembly, symmetry closure, trial, gauge, insertion,
normalization, layer composition, numerical range and statistical prechecks.
Require clean exit, complete checks, no skips, warnings or failures.
Only ROOT may authorize each separate ResearchCluster epyc9755 allocation.
Inherit original single-thread environment, provenance and isolation rules.
Separate MC, reference and comparison roles, snapshots and sealed directories.
No ED inputs, interacting spectral solution, full basis enumeration, matrix
exponential, deterministic order summation or fitted reference in production.
This document grants no execution or release permission.

## 2. Sampling freeze

Use the reviewed four-state basis with simultaneous complement gauge reversal.
For each parity freeze a=max_i H_ii, G=aI-H, q=max_i sum_j G_ij > 0.
Require G entrywise nonnegative. Set R=G/q. Use the same rule at every stage.
Each draw independently generates beta/dt Poisson(q dt) layer orders in time
order. Sum to n and contract w=R^n t using the normalized contract trial t.
Record D=t^T w and K=t^T H w together. Verify K=aD-qD_(n+1) independently.
Restore exp(beta(q-a)) for absolute normalization. It cancels in Kbar/Dbar.
The midpoint identity follows from commutation. No order truncation or repair.
Preserve every realized order and multiplicity, including zero orders.

| index | stage | beta | dt | discard | retained per parity |
|---|---|---:|---:|---:|---:|
| 1 | pilot | 0.5 | .025 | 64 | 512 |
| 2 | warm | 0.5 | .025 | 128 | 512 |
| 3 | middle | 1 | .025 | 128 | 512 |
| 4 | long | 2 | .025 | 128 | 512 |
| 5 | fine | 2 | .0125 | 128 | 512 |

One fresh PCG64([20261221,200+index,trial]) stream per parity, even=0,
odd=1. Generate discarded draws identically and exclude them from inference.
No initialization dependence or thermalization is assumed. No extra streams,
nested sampling, pooling, thinning, controls, replacement or adaptive proposals.
Require exact ordered accounting from -discard through 511, correct metadata,
nonnegative integer orders, finite real moments, D>=0 and no arithmetic loss.
Reject missing or duplicated slots. Repeated random orders are legitimate.

## 3. Independent reconstruction and trial gates

Windows are main and short [0,512), first [0,256), last [256,512).
Use contiguous blocks from each left edge, length 32 except short length 16.
For every window retain E=Kbar/Dbar. Delete paired blocks and recompute E_i.
With B blocks and m=mean(E_i), use
SE²=(B-1)/B sum_i(E_i-m)², bias=(B-1)(m-E), max_delete=max_i|E_i-E|.
Apply the same jackknife to Dbar. Require positive full and deleted denominators,
finite statistics and strictly positive energy SE in every window.
Main jackknife energy SE s is the sole uncertainty used in physical screens.

For M=512 define Y_i=K_i-E D_i using main E and individual retained draws.
Compute s_iid²=sum_i Y_i²/[M(M-1)Dbar²] and require s_iid>0.
Distinct draws have zero population autocorrelation by construction.
Report nominal iid count M. Use these separate main concentration gates.

- Weight ESS=(sum D_i)²/sum D_i² >=64 and max D_i/sum D_i <=1/8.
- Influence ESS=(sum Y_i²)²/sum Y_i⁴ >=64 and max Y_i²/sum Y_i² <=1/8.
- Require Dbar>5 SE(Dbar), main/short energy SE and s/s_iid each in [0.5,2].
- Require |bias|<=0.5s and max_delete<=2s for main energy.
- Require first versus last E and Dbar separately within 4 quadrature SE.
  Zero-SE contrasts require exact equality. No floors, jitter or substitutions.

The influence ESS measures concentration of estimated variance contributions.
These prospective screens address positive-weight degeneracy, sparse influential
orders and unstable ratio errors. Report observed order extrema and exact
Poisson(beta q) probabilities strictly below and above them, with M times each
probability. Report largest individual absolute centered contribution divided
by M Dbar. Never complete unobserved orders or condition inference on coverage.
R is symmetric substochastic, so D<=1 and |K|<=||H||_infinity in exact arithmetic.
These absolute bounds and empirical screens cannot certify relative precision
or exclude unseen influential orders. Four-SE screens are diagnostic and
carry no guaranteed marginal or simultaneous coverage. No Metropolis,
phase, imaginary-channel or chain autocorrelation statistics exist here.

## 4. Reference and stage gates

Apply ED_REFERENCE_SCHEMA.md in full, including pins, support, completeness,
consistency and finite nonnegative uncertainties. Preserve distinct support
blockers. Never impute a missing uncertainty or substitute vector discrepancy.
For each quantity x combine independent MC trial and stage errors in quadrature.
Use no extra gap jackknife. Add ED uncertainties for gaps and differences.
Retain correlations from shared inputs when interpreting multiple screens.

At every stage require both trial gates and, for all three quantities,
r_b=MC_b-ED_b, |r_b|<=4s_b+u_b at matching total beta.
Report p_b=ED_b-ED_inf, up_b=u_b+u_inf and P_b=|p_b|+up_b separately.
Use target eta for u_inf. Both beta-2 settings share the continuous reference.

Require independently reviewed, locked PASS and new authorization before
each transition. Pilot permits warm only. Warm requires |warm-pilot|<=4
quadrature SE for every quantity, probing changed streams and discard jointly.
Report middle-warm and long-middle with errors without a trend requirement.
Long permits fine only. Fine requires d=fine-long, sd=hypot(s_fine,s_long),
|d|<=4sd for each quantity. Report A=|d|+4sd. Independent layer grouping
tests implementation and reproducibility. The Poisson law has no Trotter bias.
No convergence-order fit. Fine permits separate final assessment only.

## 5. Final decisions and stopping

Report finite compatibility, grouping sensitivity and projection separately.
Require |p_2|<=s_fine+up_2 for each quantity for projection adequacy.
A small statistical error can make this fail even when finite-beta MC agrees
with ED and the absolute projection correction decreases. Record insufficient
projection. Never enlarge s, relax this screen or infer asymptotic resolution
from finite agreement. Projection and positivity do not gate earlier stages.

- ED positivity requires supported targets and gap_inf-u_inf,gap>0.
- Finite MC positivity requires valid fine diagnostics and gap_fine-4s_gap>0.
- Projected MC requires all stages passed, adequate projection, ED positivity,
  and |MC_fine-ED_inf|<=4s_fine+u_inf+P_2 for every quantity.
  Require L=gap_fine-4s_gap-P_2,gap>0. Report all signed differences and terms.
  The exact layer identity gives zero discretization allowance conditional on
  validated implementation. A is diagnostic only. No AF bias scenario applies.

Record UNRESOLVED_NONZERO_GAP for nonpositive limits and insufficient evidence
for missing prerequisites. Stop at any required failure or unresolved gate.
Seal all attempts, partial outputs, exceptions, diagnostics and failure reasons.
Distinguish NOT_YET_AUTHORIZED from missing required evidence. No selective
omissions, reruns, additional samples, expanded stages or automatic retries.
Release only authorized status until independent locks and authorized comparison.

# N=5 single gap | v1, small diagnostic stages only

Freeze ONEGAP_CONTRACT.md, this plan and exact git snapshot before use.
Only ROOT launches, only ResearchCluster epyc9755 compute allocation, one CPU
thread per attempt. Use Python 3.9.25, NumPy 2.0.2 and SciPy 1.13.1. Record
versions, BLAS, job ID, input hashes, environment and attempt ID. No ED
files in MC snapshot. Restrict permissions and seal scheduler streams,
exceptions, logs and outputs. No inspection during execution except job
state. Keep partial files and every attempt. No overwrite, resume, seed
changes, exclusions or automatic retries. Infrastructure reruns require
documented authorization, identical inputs, new directory, no pooling.

## Commands for ROOT

Run inside experiments/ising_mc_benchmark from isolated source. Set A
to a fresh private absolute attempt directory (already created). Apply
this setup separately for each job.

    umask 077
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -B -m unittest test_ground test_onegap >"$A/check.log" 2>&1

First require independent source review. Precheck PASS requires clean
exit, all tests run, no warnings or skipped checks. Includes synthetic
algebra, independent J^2 pair projectors and signed operator assembly,
Gaussian second moment with identity restored, singular odd insertion,
both physical sweep directions and H insertion against direct minors
(atol=rtol=2e-9 for new checks). No full basis in sampler. PASS permits
only pilot. Separate job, after approval, for exactly one stage S.

    S=pilot
    python -B onegap.py "$S" "$A/mc" >"$A/run.log" 2>&1

| S in order | stream | total beta | dt | discard | keep per trial |
|---|---|---|---|---|---|
| pilot | 1 | 0.5 | .025 | 64 | 512 |
| warm | 2 | 0.5 | .025 | 128 | 512 |
| middle | 3 | 1 | .025 | 128 | 512 |
| long | 4 | 2 | .025 | 128 | 512 |
| fine | 5 | 2 | .0125 | 128 | 512 |

One independent PCG64([20261221,stream,trial]) chain each for even=0
and odd=1. Standard normal initial fields (layers,2,25), random sweep
direction, one visit per layer, Gaussian reversible proposal .6 old +
.8 noise, accept min(1,abs(new overlap/old overlap)). Integrated scalar
common to paths cancels. Restore full QR determinant coefficients before
summing odd pairs. SVD cofactors for unnormalized odd H. Measure once
after each retained sweep at midpoint of final path.

## Sealed schema and evaluation

even.jsonl and odd.jsonl have [sweep,accepted_fraction] for negative
warmup indices, then [sweep,accepted_fraction,Re z,Im z,Re n,Im n,log|D|]
from zero, D coherent overlap without common scalar, z=D/|D|, n=H
insertion/|D|. summary.json records stage and runtime metadata, each
trial main, short, first and last summaries plus gap and gap_se.
Energy = mean Re n / mean Re z.

## B4. Trial diagnostics

The CLEAN comparison role reconstructs statistics independently from
sealed records. ROOT only executes and supplies external completion,
exit, skip and warning status. Require correct stage and trial metadata,
complete ordered sweeps -discard through 511, finite fields and valid
acceptance fractions in [0,1] for every sweep. Require each trial's
retained mean acceptance in [.05,.995].

Use retained intervals [0,512) for main and short, [0,256) for first,
[256,512) for last. Delete paired contiguous blocks from Re n and Re z
together, starting at each window's left edge. Use 32 sweeps per block
except 16 for short. Recompute the ratio after each deletion. For B
blocks, estimate t and delete estimates t_i with mean m, use
SE^2=(B-1)/B sum_i(t_i-m)^2, bias=(B-1)(m-t), max_delete=max_i|t_i-t|.
Keep the full ratio. Apply the same jackknife to mean Re z (phase).
All four windows require positive full and deleted real denominators,
finite estimates and strictly positive energy SE.

* Main ESS >=64 for each of log|D|, Re z and Re n - E Re z, using
  ground.summary's biased autocorrelation, quarter-length cutoff and
  initial positive pairs. Zero variance or unresolved tail gives zero
  ESS and fails. No structural exceptions, floors or replacement blocks.
* Main phase >5 phase SE. Require main/short energy SE in [0.5,2],
  absolute main energy bias <=0.5 main SE and max_delete <=2 main SE.
* First versus last energy and phase each require absolute difference
  <=4 quadrature SE. This within-chain check is diagnostic only.
  For Im z and Im n separately require absolute kept mean <=4 SE,
  using sample SD of 16 contiguous 32-sweep block means divided by sqrt(16).
* For any zero-SE diagnostic contrast require exact zero difference,
  without tolerance or division. This never overrides energy SE or ESS.

## B1. Reference interface

For each q (even energy, odd energy, odd minus even gap), use main MC
estimates and SE s. Combine independent trial errors for the gap and
independent stage errors for differences in quadrature. No extra gap
jackknife. Comparisons sharing streams or references are correlated.

Map the independently frozen ED schema by contract metadata, target
and total beta. Require complete matching records, supported targets,
no failures and documented finite nonnegative absolute energy
uncertainties u_b per trial at each required beta b and u_inf (target
eta) at infinity. Preserve cluster-only, absent and unresolved support
as distinct blockers. Missing or invalid inputs leave comparisons
unresolved. Never substitute zero, vector discrepancy or asymptotic eta
for missing finite uncertainty. Sum trial uncertainties for each ED gap.

Report signed r_b=MC_b-ED_b at each setting and require
|r_b| <= 4 s_b + u_b. Separately report p_b=ED_b-ED_inf with
up_b=u_b+u_inf and P_b=|p_b|+up_b. At beta 2 require |p_2| <=
s_fine+up_2 for all three q for projection adequacy. Report
MC_fine-ED_inf with s_fine and u_inf separately.

## Stage permissions

Freeze exact sources and obtain independent reviews including ED schema
and comparator before use. Require clean MC precheck and independent ED
assembly and trial checks for pilot. Each transition requires locked
PASS and separate authorization. Every sampling stage requires both
trial diagnostics and all three equal-beta screens. Pilot permits warm
only. Warm also requires agreement with pilot within 4 combined SE for
each q (discard sensitivity). Middle follows warm, long follows middle.
Report middle minus warm and long minus middle without a trend gate.
Long permits fine only. Fine also requires B3 compatibility for each q
and permits final assessment only. No positivity, projection adequacy
or residual step bound required for stage progression.

After independent locks expose only authorized status until release.
Stop on missing required evidence, incomplete checks, unexpected warnings,
exceptions, nonfinite data or failed gates. Preserve every slot, signed
estimate, SE, diagnostic, threshold, difference and failure reason.
Distinguish NOT_YET_AUTHORIZED from missing required data. Pilot remains
diagnostic. One chain per trial cannot establish convergence.

## B3. Step sensitivity at beta 2

For each q report d=MC_fine-MC_long, sd=hypot(s_fine,s_long) and
A=|d|+4 sd. Compatibility requires |d| <= 4 sd. A measures sensitivity.
Two steps establish neither convergence order nor a residual error bound.

For a separate conditional scenario only, assume for each q, including
the gap itself, that halving dt from .025 to .0125 at beta 2 at least
halves the absolute discretization bias. This would hold for a single
power with exponent >=1 over this interval. By the reverse triangle
inequality the fine bias magnitude would then be at most the magnitude
of the expected step difference. Use S=A only for this scenario. The
assumption is unverified. No extrapolation or fitted factor.

## B2. Separate final decisions

Report finite compatibility, projection adequacy and step sensitivity
separately from each of the following positivity screens.

* ED requires complete supported targets and gap_inf-u_inf,gap > 0.
* Finite-setting MC requires valid fine diagnostics and
  gap_fine-4 s_fine,gap > 0. This concerns only the simulated setting.
* Conditional projected MC requires all stages and diagnostics passed,
  adequate projection, ED positivity and, for every q,
  |MC_fine-ED_inf| <= 4 s_fine + u_inf + P_2 + S.
  Require L=gap_fine-4 s_fine,gap-P_2,gap-S_gap > 0. Report L and all
  components. Nonpositive limits give UNRESOLVED_NONZERO_GAP for the
  corresponding screen. Record failed projection as insufficient.

Without the scenario, S is unavailable. Report
INSUFFICIENT_SYSTEMATIC_CONTROL for unconditional projected MC resolution.
Four-SE screens carry no simultaneous coverage guarantee. Report available
benchmark results and limitations even if unresolved. Stop without
expanding sampling, adding steps, production or a second gap.

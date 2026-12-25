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
Energy = mean Re n / mean Re z. Independent odd minus even gap with
quadrature SE. Delete contiguous 32-sweep blocks, recompute ratios,
jackknife SE, bias diagnostic only. Short uses 16. First and last use
fixed halves. ESS via ground.summary initial positive pairs for log
modulus, real phase and linearized energy numerator in that order.

A separate CLEAN statistics/comparison role implements the frozen gates
and independently confirms them before execution. ROOT only runs them.
After both sides lock, release gate status only until authorized report.
Missing data, nonfinite values, unresolved support, numerical exception,
unexpected warning or failed check stops progression. Require each trial
full kept mean acceptance in [.05,.995], main min ESS >=64, real phase
>5 SE, positive delete denominators, positive energy SE, main/short SE
in [0.5,2], abs(bias)<=0.5 SE, max_delete<=2 SE. Require first vs last
energy and phase within 4 quadrature SE. Check zero imaginary means for
z and n within 4 SE using the same 32-sweep block means. Treat these as
diagnostic screens, no formal simultaneous coverage claim.

For each energy and gap require agreement with continuous equal-beta
ED within 4 MC SE plus ED absolute uncertainty. Report signed differences
even on failure. Pilot PASS permits warm only. Warm also requires
agreement with pilot within 4 independent combined SE for energies and
gap. PASS permits middle, then middle PASS permits long. Long PASS
permits fine only. Fine also requires same-beta coarse/fine differences
within 4 combined SE. No extrapolation. Report warm to middle to long
projection changes separately, ED finite-beta minus asymptotic bias at
each beta, and fine minus asymptotic differences. Require both final
ED projection biases (one per energy) and gap bias within respective
fine MC SE plus ED uncertainty before interpreting fine as projected.
Otherwise record insufficient projection. Statistical compatibility
alone cannot bound step bias. Report all errors, failures and limits
before any new scope. No production, second gap or automatic expansion.

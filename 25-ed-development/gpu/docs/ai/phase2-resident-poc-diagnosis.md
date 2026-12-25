# Phase 2 resident half-CSC PoC diagnosis

Date: 2026-09-09

## Verdict

The bounded resident FP64 lower-half-CSC CUDA matvec implementation passes its
synthetic correctness and fail-closed development gates. An independent review
of the implementation, contract v2, receipt schema, and focused tests returned
**pass** with no P0/P1 finding and high confidence.

This is a development checkpoint. It is not a formal Phase 2 receipt, an O(5)
N=4/N=6 result, a production backend, or a performance claim.

## Implemented surface

- `scripts/Phase2HalfCSC.jl` defines the strict lower-half representation,
  canonical conversion/reconstruction, CPU and upstream full-CSC references,
  the resident CUDA atomic-scatter backend, deterministic fixtures/vectors,
  fail-closed future selectors, timings, identities, and semantic receipt
  validation.
- `test/phase2_runtests.jl` independently checks exact fixture arrays and dense
  oracles, deterministic vectors, distinct backend identities, malformed and
  overflow inputs, diagonal/off-diagonal semantic mutations, FP64-only rules,
  prohibited fallback attestations, stage/backend coverage, and adversarial
  receipt mutations.
- `scripts/validate_phase2_half_csc_fixtures.jl` compares both CUDA candidates
  against the CPU reference on the five frozen fixtures and eight frozen vector
  kinds, with bilinear Hermiticity and three-repeat checks.

## Reproduced evidence

Focused command:

```powershell
$env:JULIA_DEPOT_PATH=(Resolve-Path '.julia-depot').Path
& 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' -g0 --project=. test\phase2_runtests.jl
```

Result: 152/152 assertions pass. Julia may emit the already-known nonblocking
`AbstractFFTsTestExt` pidfile/pipe warning under the non-ASCII workspace path;
the focused process exits zero and all Phase 2 assertions complete.

Bounded CUDA fixture smoke result:

| Quantity | Observed | Gate |
|---|---:|---:|
| CUDA comparisons | 80 | exact 5 fixtures × 8 vectors × 2 candidates |
| Maximum matvec relative error | `0.0` | `<= 1e-12` |
| Maximum bilinear Hermiticity defect | `1.4490376169036472e-16` | `<= 1e-12` |
| Maximum three-repeat relative spread | `0.0` | `<= 1e-12` |

The CUDA smoke used a temporary ASCII `R:` path mapping solely to avoid CUDA
12.9 `ptxas` debug-path handling of the multiplication sign in the workspace
name. The mapping was removed after the run. Computation remained FP64 and the
test command used Julia `-g0` as required by the existing project policy.

## Review repairs

Adversarial review tightened successful stage/backend pairing, required
positive measured setup/compute/total timings and CUDA transfer timings,
aligned compute-capability and UInt64-bound validation with the JSON schema,
required nonempty string failures, and finally required every
`provenance.git_status` item to be a string. Every reported P0/P1 issue has a
corresponding implementation repair and focused negative test.

## Remaining acceptance path

1. Commit this reviewed code so evidence can bind a clean immutable HEAD.
2. Generate contract-valid `P2-F0` and `P2-F1` receipts with content-addressed
   stdout/stderr/artifacts and external PID-bound GPU telemetry.
3. Independently replay those receipts without rewriting raw evidence.
4. Only then expand the same matvec gates to all seven frozen O(5) N=4 sectors.

No streamed tiling, N=10-like endurance, eigensolve, production cache, or
multi-GPU work is authorized by this checkpoint.

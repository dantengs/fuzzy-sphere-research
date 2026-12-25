# N5 single-boundary ground projection | source review

CLEAN throughout. **ready_for_physics = true** at the pins below, conditional on the required cluster preflight. No source blockers. No numerical tests, physical calculations, submissions or output access by reviewer.

**Before production** freeze the reviewed bytes and run `python -B test_ground.py` on ResearchCluster normal, epyc9755, one CPU, pinned Python stack and thread settings in PLAN_GROUND.md:57–65. Require all three tests to pass. Keep ED separate with n5_ground.sbatch:3–16.

## Core audit

- physics.py:7–19,38–60 and ground.py:18–33,168 implement the ordered two-flavor projectors and filled plus trial. Gaussian cross covariance gives the negative interaction and zero same-flavor quadratic terms before scalar integration. At fixed Ne=N the commuting imaginary identity averages to exp(−beta lambda0 N/4). Its log enters logmod and cancels in ratios. Symmetric field steps preserve the intended sign. Noncommuting HS channels allow first-order global step bias. No fitted shift.
- ground.py:63–108. The target is the Gaussian prior times the modulus of one physical determinant. Layer pCN preserves the prior. Old and new cuts have identical external QR factors so their log-modulus difference gives the Metropolis ratio. Popping removes the current layer from the untouched suffix. The prefix advances with the accepted replacement or retained original. The reverse pass visits adjoints in reverse order, preserving modulus. Equal direction mixing pairs each ordered sweep with its adjoint. Step .8 is fixed throughout.
- ground.py:36–60,97–114,164–182. The saved prefix cannot be changed by later slice updates. Rebuilding the other half and swapping back on reverse restores physical orientation. QR log volumes add, the left phase is conjugated and the overlap phase retained. The solve yields R(L†R)⁻¹L†. Direct minus exchange, −hX and X/N match the contract. Ratios use real means after complex phase multiplication. Singular or ill-conditioned cuts fail the task without regularization. Nonfinite measurements fail with earlier rows preserved. Phase cancellation and rare near-node tails remain statistical risks.
- test_ground.py:8–65 replays both directions with direct determinant products and compares final paths, complex amplitude and midpoint density. It checks interaction insertion independently with antisymmetric pair amplitudes and checks the phase ratio and delete-block SE. Replay tests decisions rather than each log ratio individually.

## Convergence and reference

- ground.py:117–176, estimates.py:8–17 and PLAN_GROUND.md:67–130 cover 288 independent streams across nine points, four depths, two steps and crossed cold/hot starts with 512/2048 warmups. Each retains 8192 sweeps. The two 4096 halves check drift, with full statistics and 128/256 block comparison. Joint deletion retains phase covariance. Positive-pair autocorrelation monitors log modulus, real phase and ratio influences. Undefined or untruncated series fail. The plan requires mixing, precision, deletion stability, chain contrasts and spread, step checks, continuous references at every depth and separate beta 2/4 stability and ground checks. Depth sufficiency is empirical. No pooling, projection theorem or sector/G/K authorization.
- model.jl:12–49 and ground.jl:7–60,72–92 use the ordered interaction, field and analytic D. Only particle number is restricted. The basis dimension check and dense diagonalization cover all magnetic and symmetry partners. Ground multiplicity is a numerical cluster with a separation check. Support uses the full projected norm and its lower bound. Polarization uses normalized P0 D. Finite-time expectations use independent continuous propagation with a direct exponential cross-check. No actual ground support is inferred from source.
- **For the later comparator** PLAN_GROUND.md:124–128 requires target uncertainties as well as residuals. ground.jl:26–45,52–58,73 supplies diagnostics, not direct error bars for every observable. For example, propagate its amplitude uncertainty da to an x0 uncertainty estimate 2 da/sqrt(q) for supported trials using ||X/N|| ≤ 1. For relative state discrepancy r, the corresponding normalized observable discrepancy is bounded by 2 ||O|| r, with ||H|| ≤ N h + floor(N²/4) V0. These are numerical diagnostics, not certified exact errors. Apply the existing limit, retain failures and require all expected slots. Statistics are in ground.py. Post-lock table and comparison code were outside the available source.

## Pins

MC a528f5d6868f24850786f77f04aa8ca3aa39139f  
ED 58f44b35f02e865319e8653f6f7ba7d528c1aece  
Contract cc9fa5d975f4e5752e035c523010bf84406e5783

```
3892ff2bd2bfab69a528fe454ce53c37c23b08e656b33590e49b1ec9a5e960a3  ising_mc_benchmark/GROUND_CONTRACT.md
f930809b0d3f69505b757cf2d415f713727d99f5bd4d5393b97a89889d460886  ising_mc_benchmark/PLAN_GROUND.md
b44944cce9a7081d1341d1e1ff0e1e3f6d0309319a7529f37c00ab3b2534ebc0  ising_mc_benchmark/ground.py
b28771f868a71b30c1584c2bfd6a25ed6574de4f71d2757d5f58ff3805c25b32  ising_mc_benchmark/test_ground.py
bade183fde6cf369e3d826115b549787470a40a417dc44a55e7a32691097002f  ising_mc_benchmark/physics.py
80da7ffeabec775bf084cd3c4dd1ed1028359fc821a0c2721829c849ecc526fd  ising_mc_benchmark/estimates.py
3892ff2bd2bfab69a528fe454ce53c37c23b08e656b33590e49b1ec9a5e960a3  ising_fuzzified_benchmark/GROUND_CONTRACT.md
90c7fc353480a27a677518f0db986ed4650579c3929b6bfde42cdea673f06f4b  ising_fuzzified_benchmark/model.jl
1f733b397ef260af0bbf2e18235c209bca8bc0e46886b789866c09350cc3a26d  ising_fuzzified_benchmark/ground.jl
a425e96f68bb9c12085255cfdbd9c868c5d7f8c935b527a84c211822dadfb4f9  ising_fuzzified_benchmark/n5_ground.sbatch
```
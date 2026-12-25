# Independent source review | N5 finite projection

CLEAN at entry and throughout. No results, physical computations, cluster work or edits to campaigns, verdicts or code. **ready_for_physics = true** for the pinned N5 finite-time screen only. No source blockers. PLAN_PQMC.md:3–7,43–70,74–112 fixes isolation, starts, sample counts, diagnostic thresholds and all-entry comparisons. The separate post-lock comparison remains unexecuted and outside this source review.

## Findings

1. pqmc.py:127–130 and pqmc_table.py:22–23. metric_min takes only the minimum diagonal. Singular-value conditioning cannot establish positive definiteness. A synthetic series centered on identity with symmetric off-diagonal pair 2 produced a negative eigenvalue and no issues. PLAN_PQMC.md:88–90 explicitly requires positive diagonals only. This matches the four separate ratios. Do not infer a positive definite full metric or use it for a generalized eigenproblem. No gate change is needed.
2. pqmc_table.py:10,35–44,79–101. Count compares disjoint halves at equal length, with separate full-length precision checks. This tests drift but cannot independently demonstrate sample-size convergence. Adjacent halves can be correlated, so quadrature is approximate. Start, count and step contrasts cover energies and signed gaps only. Require all applicable chain flags as well as contrasts for a pass, since an ok contrast can involve flagged inputs. PLAN_PQMC.md:96–109 addresses this by requiring all checks, every full chain and both normalized matrices against continuous ED after lock. Beta contrasts are descriptive.
3. pqmc_table.py:59–78. Ordinary missing files and recorded failures retain rows. A truncated ZIP can raise zipfile.BadZipFile outside the catch and a missing NPZ member can abort collection later. Catch BadZipFile and KeyError while reading required fields before assigning data[t]. run.jl:71–103,121–127 prepopulates missing points but interruption during overwrite can still leave partial files. Count those as missing. run.jl:38–63,74–80,89–98 retains finite values even for failed checks. Honor ed_failure and time_failure, including trace dependencies for normalized matrices. A partial trace cannot serve as T.

## Source checks

- benchmark.py:24–25, physics.py:7–60 and pqmc.py:16–57,135–150 implement all nine ordered points, two flavors, ordered opposite-spin projectors, negative transverse field and normalized ordered trials. The 216 slots cover every beta, step and four chains. No determinant square.
- pqmc.py:47–57,148 and physics.py:38–60. Independent bra and ket each get beta/2 with symmetric field factors. Complex Gaussian second moments cancel same-flavor squares and give the negative cross interaction. The imaginary identity couples to fixed particle number and integrates to exp(-beta scalar N/4) across both halves. Noncommuting channels generally leave O(dt²) local and O(dt) fixed-beta global HS error despite symmetric field splitting. Two steps screen bias without proving its absence.
- convergence.py:47–65 restores each complex QR determinant with conjugated left phase and both log volumes before trial mixing. Every scheduled half ends on a QR boundary. physics.py:82–102 restores the SVD phase, uses complementary products for one- and two-body minors and antisymmetrized pair amplitudes without overlap inversion.
- pqmc.py:30–34,61–76,137–151. With Gaussian prior μ the target is μ times w = ||G||F + ||K||F/scale. Fixed-step pCN is reversible under μ by exchangeable joint Gaussians, leaving w'/w in Metropolis. Rejections repeat the current state. Zero and independent Gaussian starts alternate with distinct seeds. Adaptation ends before retained samples. There is no separate fixed-step settling period. Warmup adequacy remains empirical.
- pqmc.py:94–130 and estimates.py:8–25. Averaging complex (G,K)/w gives both integrals divided by the same unknown normalizer. Real symmetrization uses the real symmetric target. Both matrices divide by the same mean real G trace. Ratios use diagonal means and phase uses real mean G divided by mean absolute G per label. Joint delete-block recomputation retains G/K, trace and gap covariance. Raw complex means are diagnostic only. pqmc.py:79–91,103–125,153–156 and pqmc_table.py:13–32 use positive-pair autocorrelation estimates, influence series, 128-sample blocks, 16 per half and 32 overall, with g limited to 32. These are feasibility diagnostics.
- ED against contract only. model.jl:7–29 checks ordered kernel and selects up/down density and transverse terms. Lines 31–66 implement ordered spinor signs, sector projection, normalization and L² checks. Lines 68–109 restrict dense minima to L² subspaces and independently cross-check unshifted half-time propagation against full-time exponentiation. run.jl:9–19,71–103,105–127 covers all points, signed differences, residuals, symmetry blocks and one four-column trace per beta. n5.sbatch:3–16 selects the requested resources and separate Julia environment. Library internals and runtime conventions were outside this source-only audit. The kernel check alone does not test the assembled library operator.

Three test_pqmc.py synthetic tests passed. Independent nonphysical complex QR comparison against determinant column replacements and explicit two-body minors passed including singular overlap. No physical agreement inferred. Finite-time passage establishes neither projection convergence, a full spectrum nor CFT dimensions and grants no enlargement.

## Reviewed snapshot

MC 10239e1b6725f15158a75beafc50f62f5274be70 includes the reviewed working bytes and final plan over base ff279e51f684afb010766e77d1fbfb53988f17f6. ED 391fabf42864a9ccbd32f00177e7c0b97cfab908. Contract 11c82bc73189923d4bcd8be34fda565703ae9065. Hashes identify working bytes. Only relevant imported portions of legacy modules were inspected.

```
f6fb2925e7c057f6e75a4fef0c71471fa36e5170f35256973e553f1127f22afc  ising_mc_benchmark/PLAN_PQMC.md
06691957e7462df7a2507429701ff885b4003f3613f6221cc982731118fe5f11  ising_mc_benchmark/PQMC_CONTRACT.md
c020b70ed8e035d919ef585af2d39bf5bbb8033d2be5e70327b06fcf9e27a7b5  ising_mc_benchmark/pqmc.py
bade183fde6cf369e3d826115b549787470a40a417dc44a55e7a32691097002f  ising_mc_benchmark/physics.py
525764ff096795a9cd52a83eeaf44d3d3b4baa72676ab37230dfcb768ac59708  ising_mc_benchmark/convergence.py
80da7ffeabec775bf084cd3c4dd1ed1028359fc821a0c2721829c849ecc526fd  ising_mc_benchmark/estimates.py
e591ad68dc1b05f80cbbfee3a2916761cee4f111649fd66e7ab1764f2b0c55c6  ising_mc_benchmark/benchmark.py
716e128df9ca71ec2aa21b5881a2fc057bcd88217524c0f836c886b3c696cc1f  ising_mc_benchmark/pqmc_table.py
77a61c5cef5a2f690aa2b90a6e642208a7ba626ff5b46047a41eafc5a07f9817  ising_mc_benchmark/test_pqmc.py
06691957e7462df7a2507429701ff885b4003f3613f6221cc982731118fe5f11  ising_fuzzified_benchmark/PQMC_CONTRACT.md
90c7fc353480a27a677518f0db986ed4650579c3929b6bfde42cdea673f06f4b  ising_fuzzified_benchmark/model.jl
a2215fd5ff4d0019886b519bd4b041b1cfb1239710905a09d17bead1368ba609  ising_fuzzified_benchmark/run.jl
d4dcbf7d9a34127a73fac79a7acfa10ea6e0c0f726fc5a566aa435a880382bb1  ising_fuzzified_benchmark/n5.sbatch
d322a85d8bbec12cb87a431b9cf2eeda676be593c62f587fa30db149bfdc0f11  ising-pqmc-20261220/USER_SCOPE.md
bbe003b12bd9bd950713c280759bb620a882f7f75f7013a06686b4f410ade763  ising-pqmc-20261220/CONTRACT_READY.json
```
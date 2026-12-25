# Ising N=5 physics benchmark code and results

MC branch: `codex/ising-mc-benchmark`. Frozen calculation commit: `1e6bd982402fdf9d95c269e3924c095bbb377666`.

Independent ED branch: `codex/ising-fuzzified-benchmark`. Frozen calculation commit: `ec4f070c0cfadd6fc986064eb0a03fbf35aa8343`.

The post-lock comparison script is commit `3ebd9bf8e393edbb71a662c63f060d768e5f3ea6`; it does not change either calculation. Historical v1/v2 branches, files and verdicts remain unchanged. No merge or push was performed.

```text
DQCP_PQMC/
├─ .worktrees/
│  ├─ ising-mc-benchmark/experiments/ising_mc_benchmark/
│  │  ├─ BENCHMARK_CONTRACT.md  # common Hamiltonian and trial states
│  │  ├─ PLAN.md                # frozen sampling and acceptance criteria
│  │  ├─ physics.py             # Gaussian fields, Slater propagation, G/K
│  │  ├─ estimates.py           # joint block jackknife and covariance
│  │  ├─ benchmark.py           # nine-point run and final table collection
│  │  ├─ test_synthetic.py      # nonphysical algebra checks
│  │  └─ compare.py             # post-lock comparison under fixed criteria
│  └─ ising-fuzzified-benchmark/experiments/ising_fuzzified_benchmark/
│     ├─ BENCHMARK_CONTRACT.md
│     ├─ README.md              # conventions, outputs, completeness limits
│     ├─ model.jl               # FuzzifiED Hamiltonian/basis and dense N5
│     ├─ large.jl               # conditional sparse N10/N15 path; untested
│     ├─ run.jl                 # nine-point final tables and G/K
│     └─ n5.sbatch              # ordinary Julia batch job
└─ .coordination/ising-physics-benchmark-20261220/
   ├─ USER_SCOPE.md             # user-directed minimal workflow
   ├─ RUN_N5.json               # source/settings/runtime freeze
   ├─ PHYSICS_REVIEW.md         # independent pre-run physics review
   ├─ N5_RESULT_REVIEW.md       # independent post-lock numerical assessment
   ├─ mc_n5.sbatch
   ├─ mc-execution-status.json
   ├─ ed-execution-status.json
   ├─ plot_n5.py
   ├─ CODE_TREE.md
   └─ results/n5-r1/
      ├─ mc/results/            # 144 rows, nine compact aggregate NPZ files
      ├─ ed/results/            # 72 rows, absolute G/K at both beta values
      ├─ comparison/            # complete paired tables and fixed verdict
      └─ figures/               # nine-coupling energy bias PNG/PDF
```

N5 MC job32045 (nine tasks) and FuzzifiED job32054 ran on `example-node-384-1`, in the `normal` partition with the `epyc9755` hardware constraint. Each requested one CPU; Slurm allocated two logical CPUs per task. Numerical libraries used one thread. Final MC/ED aggregates were fixed before reveal. No auxiliary-field trajectories, eigenvectors or per-step checkpoints were written. The original result payload is about 1.85 MB.

This prototype covers one trial column and one lowest target in each of L0+, L0-, L1-, L2-. It does not provide a complete spectrum, the even scalar excitation, or the even L2 stress-tensor candidate. N10/N15 source availability is not numerical validation.

# N5 projection convergence code tree

MC branch `codex/ising-mc-convergence`; calculation pin `61c2b296d4c4a631b4af28261b36e17a09b44dac`. Comparison pin `f2e9564d340b25cc0aec9ff177800cb28fb2e7f7`.
ED branch `codex/ising-fuzzified-convergence`; pin `87211b6d01a104cd9167f80947003a07f92a430b`.

```text
.worktrees/
├─ ising-mc-convergence/experiments/ising_mc_benchmark/
│  ├─ physics.py                 reused pair tensors, trials and G/K contractions
│  ├─ estimates.py               reused joint jackknife/covariance
│  ├─ convergence.py             independent long-time paths, QR factors, summaries
│  ├─ convergence_table.py       all repeats/halves and independent differences
│  ├─ convergence_compare.py     frozen finite-time/depth/reference decisions
│  ├─ test_convergence.py        QR/cofactor/concentration algebra and initialization
│  ├─ CONVERGENCE_CONTRACT.md    five beta values, two steps, unchanged model
│  └─ PLAN_CONVERGENCE.md        sampling/statistics/convergence criteria
└─ ising-fuzzified-convergence/experiments/ising_fuzzified_benchmark/
   ├─ model.jl                  FuzzifiED H and symmetry construction; relative checks
   ├─ run.jl                    N5 continuous targets at every contracted beta
   ├─ n5.sbatch                 ordinary Julia batch job
   ├─ CONVERGENCE_CONTRACT.md
   ├─ README.md
   └─ large.jl                  inherited larger-size path; not validated for this scan

.coordination/ising-projection-convergence-20261220/
├─ USER_SCOPE.md
├─ RUN_N5.json
├─ PHYSICS_REVIEW.md
├─ N5_CONVERGENCE_REVIEW.md
├─ N5_REPORT_ZH.md
├─ CODE_TREE.md
├─ plot_convergence.py
└─ results/n5-r1/
   ├─ mc/results/               270 final JSON/NPZ pairs plus levels/changes
   ├─ ed/results/               nine final CSV/JSON pairs plus settings
   ├─ comparison/               all rows, matrix elements, changes and gate failures
   └─ figures/                  overview PNG/PDF and nine-page coupling PDF
```

Both worktrees are separate from the earlier short-time benchmark. No prior result or verdict was overwritten, and no branch was merged or pushed. The spin-generator initialization error was fixed and reviewed before any physical run. New checks target numerical physics; no checkpoint/custodian framework was added. N10/N15 have not run and are not validated by source availability.

# cluster-example N=9 exact-L repeat: submission checkpoint

Status date: 2026-09-14

Slurm job `2257` is the single complete cluster-example repeat of the new N=9
compact exact-L RBM/EC workflow. Continuous monitoring was stopped at the
user's request after successful submission and an early healthy running
checkpoint.

## Allocation and execution

- Partition: `normal`
- Compute node at the checkpoint: `example-node-256-0`
- Requested resources: one task, 8 physical cores, 64 GiB, 4 hours
- Effective numerical threads: Julia / BLAS / OMP = `1 / 1 / 1`
- Slurm reports `CPUs/Task=8` and reserves both SMT siblings under
  `--hint=nomultithread`; the backend itself remains serial.
- Last observed state before monitoring stopped: `RUNNING`, with empty stderr.

## Complete workflow contained in job 2257

1. Build the N=9 additive-q00, exact `L=0` four-tower BlockLazy backend.
2. Build the `C+ W+++` orbit isometry and 14,238-dimensional compact action.
3. Check the affine `Hden - 0.915 Hpair` action against the native compact
   operator.
4. Solve four four-state snapshot eigensystems at
   `[-0.920, -0.9175, -0.9125, -0.910]`.
5. Construct the rank-4 ground RBM and rank-16 four-state EC models.
6. Solve five exact states at the independent query `-0.915` and evaluate
   energies, direct normalized residuals, fidelities, orthogonality, and the
   fourth/fifth-state boundary gap.
7. Write timing, Linux process CPU, `Sys.maxrss`, environment, Slurm, source
   hashes, result CSV/TOML, and output checksums.

Thus no additional N=9 Slurm job is required for the requested new-method
repeat. The N=9 oracle and compact-invariance programs are validation tests,
not separate production calculations in the old/new timing comparison.

## Remote paths

- Deployment:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/dqcp_exactl_rbm_ec_n9_20260914_cluster_v1`
- Result target:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_exactl_rbm_ec_n9_20260914_cluster_v1`
- Stdout:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp-exactl-n9_2257.out`
- Stderr:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp-exactl-n9_2257.err`

## Deployment evidence

- Source base commit: `bd5bcc56447aecb2a81685bbec8d00a5e15af88c`
- Submitted runner SHA-256:
  `efe764f7b5310a5e761418d5403f790eccf11bb4ff78b90574d1471c82f1a4a8`
- Submitted wrapper SHA-256:
  `7b7223630b3f41860a940c0c3764371c1ee9d42c694d059f4de04cf3cde0caf6`
- `FourTowerDQCP.jl` SHA-256:
  `ea7236c002cd46ef136e128ee9bc27d6ef4ae1e6912b62a4be946b4725ac03b7`
- `FourTowerCD8.jl` SHA-256:
  `fbf3f31b2d5afedc543d3997d5faa6771fb3a07ad2764030070b708e3a495f54`
- Linux process-clock smoke test: finite and monotonic.
- Remote Bash syntax, fixed project/depot paths, and create-only output
  preflight: PASS.


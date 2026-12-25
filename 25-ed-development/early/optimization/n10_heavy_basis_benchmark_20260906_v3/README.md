# DQCP N=10 heavy basis benchmark v3

This independent diagnostic has exactly two entrypoints: a 1 CPU/1 GiB real
`srun` probe and task-3 `single48/basis`.  It is not a production calculation.
It has no cache, 128-core, 256-core, dual-process, operator-matrix, or
eigensolver route.  The worker builds FuzzifiED configuration/basis trees only,
streams a stable active-coordinate SHA-256, then rebuilds it in a second Julia
process.

`preflight_submit_20260906_v3.sh` is test-only unless given its exact printed
acknowledgement; it uses `sbatch --export=NONE`.  It never touches job 518.

Run local structural checks with `python3 tests/test_package_20260906_v3.py`.
Actual construction requires the fixed cluster-example deployment.

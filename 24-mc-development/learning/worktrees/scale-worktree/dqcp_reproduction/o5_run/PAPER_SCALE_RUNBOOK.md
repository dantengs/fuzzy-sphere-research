# O(5) paper-scale runbook

## Isolation

- Git branch: `codex/o5-paper-scale`
- Local worktree: `C:/Users/researcher\Documents\ChatGPT\fuzzy sphere技术学习\.scale-worktree`
- The Fitzpatrick-improvement branch is independent and must remain running.

## Shared remote root

All remote code, runtimes, depots, logs, and results are rooted at:

`/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829`

Layout:

- `dqcp_reproduction/`: project and run scripts
- `runtime/julia-1.10.12/`: pinned Julia runtime
- `depot/`: pinned Julia packages and artifacts
- `logs/`: Slurm standard output and error
- `results/nm10/`: N_orb=10 output

## N_orb=8 baseline

The streaming exact-diagonalization run completed locally at `U1=0.197`,
`h1=-0.0985`, with 14 requested states per sector, `tol=1e-9`, and `ncv=36`.

- Q: `0.05706472694241659`
- alpha: `20.709028868554324`
- Delta_phi: `0.5200660976370343`
- Delta_s: `1.5761675448936292`
- Delta_T2: `1.2035837390166393`
- Delta_J: `2.070015053730826`
- Delta_stress: `2.9596491285774014`
- Delta_T4: `3.014793789488834`

Results are in `o5_run/results_paper_scale/`.

## N_orb=10 node1 job

- Slurm job: `9006`
- Partition: `node1long`
- Required node: `node1`
- Resources: 48 CPUs, 400 GiB RAM, 7 days
- State at submission: pending for resources
- Script: `o5_run/slurm_n10_node1.sh`
- Standard output: `logs/o5_n10_9006.out`
- Standard error: `logs/o5_n10_9006.err`
- Results: `results/nm10/`

The stock exact-diagonalization representation uses a 64-bit Fock-state
bitstring. With six fermion flavors, `N_orb=10` is the largest directly
representable size. `N_orb>=11` requires a different representation or a
DMRG/MPS route and must not be submitted with this exact-diagonalization
script.

# Independent N=5 ED source handoff

CLEAN. Commit 87211b6d01a104cd9167f80947003a07f92a430b under experiments/ising_fuzzified_benchmark.
Exact agreement with r1 at 7f72bca7ec883d2f5b57dea2a05726d81decce63,
SHA-256 389d462945edba65a65553db66f07db5ac7d802c9d7d976deab813c568bd4d09.
Review the local README.md for analytical normalization and residuals.
This is a prospective follow-up with hidden new finite-time outputs.
Prior minima were already disclosed to the coordinator.

All nine points, four ordered targets, beta 0.04, 0.08, 0.16, 0.32, 0.64.
One unscaled continuous reference per beta for dt 0.0025 and 0.00125.
The 1e-9 finite check uses pairwise metric and energy scales. Absolute
sector minima, signed gaps, finite energies, energy and gap biases,
residuals and failure reasons are in point0.csv through point8.csv.
Matching JSON holds G,K. No ED random stream or eigenvector output.

After independent review, joint settings/source freeze and root launch
authorization only, from a private ResearchCluster ED working directory with
SRC the deployed absolute script directory and OUT a fresh absolute path

    sbatch "$SRC/n5.sbatch" "$SRC" "$OUT" "87211b6d01a104cd9167f80947003a07f92a430b"

normal partition, epyc9755, one CPU, 4 GiB, 30 minutes. Julia 1.11.7
and FuzzifiED 2.0.1. Bash syntax and contract checks passed. No Julia
execution or physics by the author. Report only status and paths before
lock. No larger-size launch under this handoff.

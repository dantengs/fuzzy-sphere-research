# N5 finite-projection PQMC screen r1

CLEAN. Source 391fabf42864a9ccbd32f00177e7c0b97cfab908 in experiments/ising_fuzzified_benchmark.
Contract SHA-256 06691957e7462df7a2507429701ff885b4003f3613f6221cc982731118fe5f11. Reused the full ED solver unchanged.
Only the beta grid, normalization output and settings text changed.
One continuous target per beta serves both dt and all repetitions.
Each point JSON retains G,K and adds T,G_over_T,K_over_T. Missing
boundary trace means null normalized fields with a reason. CSV keeps
absolute energies, signed gaps, projection offsets and failure columns.
No ground-state convergence claim. No Julia run by the author.

After independent review and joint freeze, from the private ED directory
with SRC the deployed absolute source directory and OUT a fresh path

    sbatch --partition=normal --constraint=epyc9755 "$SRC/n5.sbatch" "$SRC" "$OUT" 391fabf42864a9ccbd32f00177e7c0b97cfab908

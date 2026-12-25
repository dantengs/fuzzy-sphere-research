# Independent FuzzifiED benchmark

CLEAN. Source ec4f070c0cfadd6fc986064eb0a03fbf35aa8343, directory experiments/ising_fuzzified_benchmark.
Exact r1 agreement with 4cf505c75a68e8df489eadfcd289346ccb511c14,
SHA-256 66c1f6e8a572bca8371772bfa889eefc44b5105347cfd6be6e5770c25a0ccb34. No physical execution.

Review README.md and model.jl. Julia 1.11.7, FuzzifiED 2.0.1.
GetDenIntTerms with up/down projectors once, no shift or half factor.
M=0, X and y rotation resolve the four contracted columns. N=5 first,
all nine points, both times, one lowest absolute energy per target,
signed gaps and separate Ritz bias. Output point0 through point8
CSV and JSON plus settings.txt in a new private directory.

After review and joint authorization only, from private Slurm working
directory on epyc9755, SRC is the deployed absolute script directory,
OUT a new child directory. Use

    sbatch "$SRC/n5.sbatch" "$SRC" "$OUT" ec4f070c0cfadd6fc986064eb0a03fbf35aa8343

Shell syntax passed. Julia parse and physical execution untested here.
No larger-size submission until acceptance. Sparse search is capped at
12 per discrete symmetry block, with missing minima flagged. Report
only process status and paths before both roles lock.

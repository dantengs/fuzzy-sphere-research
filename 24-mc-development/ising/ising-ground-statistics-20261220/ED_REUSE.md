# Independent ED reference reuse for ground statistics r2

This is a byte-for-byte reuse of the independent FuzzifiED reference produced by job **32746** (COMPLETED, exit code 0:0). It is **not a new ED run**. No numerical recalculation, new test or MC-output inspection was performed.

The Hamiltonian, trial state, beta grid, dt comparison grid and all nine coupling targets remain unchanged from ground r1. Only MC sample counts and random streams are revised for r2. The fixed ED source pin remains `58f44b35f02e865319e8653f6f7ba7d528c1aece`, under `experiments/ising_fuzzified_benchmark`.

Reference identity:

- Remote original: `/scratch/researcher/ising_ground_n5_20261220_r1/ed/results/ground.csv`
- Remote reused copy: `/scratch/researcher/ising_ground_n5_20261220_r2/ed/results/ground.csv`
- Local original: `.coordination/ising-ground-pqmc-20261220/results/n5-r1/ed/ground.csv`
- Local reused copy: `.coordination/ising-ground-statistics-20261220/results/n5-r2/ed/ground.csv`
- SHA-256 of all four files: `b23abe1528e931523f8ee0b4ac729bba73e5cdcc2a1a824a3185286a45f91bf2`
- Physical line count: **37**, including the header.

Both copies match their originals and each other exactly. Prior source and result files remain unchanged. No physical values or diagnostic flags were inspected; this note establishes reference identity and reuse only.

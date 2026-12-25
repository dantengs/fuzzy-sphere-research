# N=10 K-dagger-K threshold robustness scan

This package performs the minimal follow-up calculation for the nine N=10 channels
marked `threshold_sensitive=true` by the validated full-spectrum production run. It
does **not** recompute eigenstates: all nine channels are already
`eigensolver_cutoff_sensitive=false`, `cutoff_closed=true`, and nested-50 stable.

The package pins the two merged input SHA-256 hashes, the exact nine-channel scope,
and the production counting rule `K2 <= threshold + 1e-12`. Each Slurm array item
scans one channel on a pre-registered 23-point threshold grid and measures the exact
K2 plateau containing the baseline threshold 0.25. A channel is locally robust only
when its nearest breakpoint is at least 0.05 away and counts at 0.20, 0.25, and 0.30
are identical. Other numerically valid channels are retained as `WARN` rather than
misreported as failed eigensolver calculations.

The nine array items use one CPU and 256 MiB each on the `small` partition. The merge
job must be submitted with an `afterok` dependency and independently recomputes all
counts. Each JSON receipt records elapsed/CPU/process peak-RSS plus cgroup-v2 peak
memory, swap, and OOM evidence without relying on node-specific external commands.

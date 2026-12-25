# N3 dummy capacity protocol r1, fixed before measurement

Only infrastructure may launch after review. Verify ready-file hashes,
allocated epyc9755 identity, clean flat copy of bench.py and checks.py,
pinned runtime inventory and library origins. Use one Slurm task bound
to one logical CPU (no SMT sibling), 8 GiB, three-minute allocation,
private fresh output and both private scheduler streams. Set all six
THREADS variables named in bench.py to 1 before import. Use umask 077.
Record scheduler accounting, UTC start/end, host, image, runtime and
source digests externally. No credentials or unrelated environment dump.

Use /nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime/bin/python -B -E -s
(Linux Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1) first with checks.py,
then with bench.py EXPECTED_SLURMD_NODENAME NEW_PRIVATE_JSON. Verify
hostname independently. Alarm 120 s after imports. Any mismatch, exception,
nonfinite timer, missing report or timeout invalidates measurement.
Keep all attempts. No automatic retries or scientific launch.

PCG64 63009411. Unrelated dense random arrays only. One excluded depth-1
warmup then two cycles of depths 2,4,4,8. Each step records seconds for
dummy draw/assembly and batched exponential/products separately. Each
block separately records boundary application, polynomial tensor kernel
and checks/means. Per timed cycle 18 steps of 1024 complex 6x6 exponentials,
three batched products per step, four blocks of 512 pairs of 8 boundaries,
6x3 arrays, nine channels per side and six spectator components. Total
36,864 exponentials and 262,144 boundary-pair kernels excluding warmup.
Each overlap buffer 4.5 MiB, each spectator buffer 3.375 MiB, output
1 MiB. Report individual bytes and Linux peak RSS including libraries.
Preserve all rows and measured wall including setup. Do not save arrays.

Sum component seconds per cycle, report both cycle totals and range,
exponentials per propagation second and pairs per contraction second.
Multiply each cycle time by 512 for a dummy kernel-only workload estimate.
Compare slower estimate and peak RSS with proposed 24 h and 8 GiB caps.
If either exceeds budget or headroom is unclear, flag for resource review.
No inference about physical end-to-end speed. Matrix norms affect expm
cost. Encryption, filesystem sync, statistical analysis, scheduling and
physical construction are excluded from the projection. No scientific
setting may be changed from this check.

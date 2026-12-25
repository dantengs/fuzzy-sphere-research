# Restartable Zhou SO(5) spectrum runner

`run_so5_resume.jl` preserves the upstream Hamiltonian expressions and computes
all six `(sA,sB)` combinations and `L=0,1,2` by default. It runs with the
FuzzifiED package supplied by Julia's active `--project`. The actual loaded
package source tree, runner, optional row-cache helper, Julia version, pinned
upstream source archive, `N`, `g`, requested `nev`, `Lmax`, and tolerance are
fingerprinted in checkpoints. A mismatch stops the run before any reuse.

```bash
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
julia --project=/path/to/FuzzifiED.jl --threads=96 \
  scripts/run_so5_resume.jl 10 0.9437 10 /path/to/new/checkpoint-directory 2 1e-8
```

Optional controls:

- `ZHOU_BLOCKS=s0_s0_L2` computes a diagnostic block. Omit it on resume to
  complete the remaining blocks in the same checkpoint directory.
- `ZHOU_STOP_AFTER_BLOCKS=1` ends after one newly completed block, for testing.
- `ZHOU_CHECK_H_RESIDUAL=1` also measures `||Hψ-Eψ||`. It writes separate
  `result_h.ckpt`, `raw_spectrum_h.tsv`, and `coverage_h.txt` files, reusing
  existing eigensystem checkpoints. The default only measures C2 residual.
- `SO5_SEG_CACHE_MIB=0` selects the original segment-operator path. If the
  tested `segment_operator_row_cache.jl` helper is beside the runner, the
  default is 256 MiB of bounded row reuse. Cache statistics appear in coverage.

Each nonempty block first atomically publishes `eig.ckpt` containing every
returned energy and its full `D × k` eigenvector matrix. Only after that does
it measure C2 and atomically publish `result.ckpt`. A restart with only
`eig.ckpt` rebuilds the relevant C2 operator and finishes postprocessing,
without another eigensolve. The segment spaces have their own checkpoint.
Each checkpoint is a same-directory atomically renamed directory containing
the serialized payload and SHA-256 digest. Eigensystems also have a small
checksummed index for summary validation without deserializing all vectors.
Corrupt or mismatched checkpoints cause an error; the runner never silently
overwrites them.

`stages.tsv` is appended and closed immediately at each stage boundary.
Every stage has a `begin` row followed by `done` or `error`, so an interrupted
job leaves its last active stage visible. Columns include wall seconds,
`VmRSS`/`VmHWM` in KiB from `/proc/self/status`, and the current `N,sA,sB,L`.
It times model setup, segment build/load, each pair's H/C2 segment operators,
composite space, H/C2 assembly, eigensolve, C2/H postprocessing, checkpoint
writes and summary. This log is diagnostic and not part of the checkpoint
validity key.

The runner always writes raw `(energy,L,sA,sB,C2 expectation,C2 residual)`
results for available blocks before checking whether the original example's
`L=2, abs(C2)<eps(Float32)` filter matches. A match is labeled only as an
**original filter match**, not as a verified SO(5) representation. If none
matches, `coverage.txt` reports that fact and lists the nearest L=2 values;
the raw spectrum and block checkpoints remain available.

Use a single writer per checkpoint directory. The production Slurm launcher
should use `flock -n` on a lock file outside the checkpoint directory while
running Julia; the kernel releases this lock if Slurm kills the process.
Never run two Slurm jobs against the same root simultaneously. Temporary
`.pending-*` directories from an interrupted write are ignored; keep them
until the finished checkpoints have been audited.

Small-N validation: Job 2843 used four physical cores and produced N=4
18/18 blocks, then resumed without additional eigensolves. It rejected a
wrong `g` and a corrupted run checkpoint. N=6 `(sA,sB,L)=(0,0,2)` returned
four states. Job 2847 passed eig-only recovery on a copy of the N=4 tree.
The original example's C2 filter was empty for these small-N windows, and
several `rC` values were large. Investigate the C2 construction before using
its expectation value to identify an SO(5) representation or submitting N=10.

Those jobs exercised the checkpoint runner before the optional row-cache
helper was integrated. The combined cached runner and stage-timing revision
has not yet passed a remote smoke test; keep the cache at 0 MiB for a control
run and compare against the 256 MiB default before a production submission.

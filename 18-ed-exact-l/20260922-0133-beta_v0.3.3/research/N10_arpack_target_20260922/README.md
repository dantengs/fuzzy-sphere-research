# N10 target-space DQCP construction and old ARPACK solver

This implementation uses the saved N10 local highest-weight coefficients,
signed C/X coordinates and remaining-root factors. It extracts independent
columns from the validated finite-Casimir projector. The four production
sectors are scalar (L0 C+ singlet, rank8270), stress (L2 C+ singlet, rank38579),
descendant (L1 C- singlet, rank23138), and vector (L0 q11 C- X-, rank22242).
Their N10 coupling is -0.9437. Scalar was implemented and submitted first;
the other sectors use the same full-rank and physical validation gates.

The source character dimension is 41,359 and the independent character
multiplicity is 8,270. A complete W contains 342,038,930 doubles; the two
dense target H components together contain 136,785,800 doubles. These payload
sizes exclude workspaces, the original factor construction and process RSS.

`pipeline.jl DATA OUTPUT 32` runs a bounded independent-basis pilot. It saves
32 orthonormal singlet columns and per-batch root/projector residuals. It does
not assemble H or solve a truncated pilot Hamiltonian. The partial rank is
explicitly marked incomplete.

`pipeline.jl DATA OUTPUT --full` enables full range extraction and, only when
all 8,270 independent columns pass the root and orthogonality checks, proceeds
to physical factor compression, assembled Hd/Hp, and ARPACK on that target
matrix. ARPACK never invokes large-space contractions. This mode must be
scheduled only after the pilot's measured cost has been reviewed; the supplied
Slurm test script does not select it.

The optional fourth argument selects `scalar`, `stress`, `descendant`, or
`vector`. The vector path uses the independently checked positive weighted
root Gram identity K=R'WR/2=C2-2. Its zero eigenspace is the full vector
highest-weight target; the scalar polynomial cannot be reused unchanged.

`test_four_sectors.jl OUTPUT 6` exercises all four sectors at N6 using one
frozen single-flavour Tower. Job2715 passed all four full ordered-spectrum
oracles (largest energy error 9.42e-13) and exhaustive original-space C2,
Hd/Hp, and solved-state H witnesses. The target ranks were 18,43,19,26.
The completed textual reports are retained under `job2715`.

`source_coordinates.jls` contains the original exact-L geometry and compact
U built from this frozen Tower. `lift_payload.jls` contains local Q and the
structured character basis. `reduced.jls` contains W,Hd,Hp and validated
component metadata. A target vector z is mapped into the saved original
coordinates by raw_lift!(raw,geometry,Q,b,W*z), then into the saved compact
gauge by U'raw. Arrays from a separately generated production Tower cannot be
identified by their dimensions alone. The frozen Tower file hash is part of
the fixture and production provenance.

Physical checks include target invariance of each assembled component,
original exact-L Hd/Hp agreement, unit norm of lifted eigenvectors, and
original exact-L H eigenvector residuals. The original-space component witness
is exhaustive for N4/N6 and uses two deterministic probes for N10. Full basis
rank is distinct from complete spectrum: ARPACK returns low states and retains
its explicit `complete=false` evidence.

`test_small.jl OUTPUT` exercises N4/N6, compares the complete ordered singlet
spectrum with the earlier independent dense-Casimir reduction and adapter,
and verifies every Hd/Hp target column in original exact-L coordinates.
`run_tests.sbatch DEPLOY` runs these checks before the N10 pilot, with a
30-minute, 16-GB, 32-core bound. Original production files/jobs are read-only.

The first test (job 2709) passed N4 and N6 complete-spectrum checks, with maximum
ordered energy errors 2.13e-14 and 4.33e-13. It constructed 32 independent N10
singlet columns in 9.39 seconds. That source archive is retained as
`code_2709.tar.gz`; this is still a partial N10 basis, not an N10 Hamiltonian.

The next version removes redundant per-column projector reapplications while
retaining the physical remaining-root check on every column, two-pass block
orthogonalization, and full Gram check. Idempotency is sampled once per batch.
It checkpoints each group of 256 accepted columns into a separate immutable
file. Dense Gram products use 8 BLAS threads; root contractions use 32 Julia
workers with one BLAS thread. This scheduling choice is not a measured speedup.

`run_full.sbatch DEPLOY` uses a separate `target_code_v2` source snapshot and
new output directory, repeats small-N and 32-column pilot checks, then starts
the complete scalar construction. It has a two-hour Slurm cap, 128 GiB memory
limit and 90-minute extraction cap. The memory request is a conservative
resource limit, not measured usage. Preflight records original exact-L source
and local-factor construction costs before extraction. Root checks and the
theoretical rank gate must pass before H assembly; incomplete extraction is a
failure with partial checkpoints retained. Runtime reports determine whether
the complete N10 Hamiltonian and ARPACK solve have actually passed.

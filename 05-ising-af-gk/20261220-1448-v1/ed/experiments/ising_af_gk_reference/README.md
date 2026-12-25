# Independent Ising reference

The only model input is the standalone REFERENCE.md from developer commit
`1d5ef50ecbd89c97af5996119270b82070c89b1d`, Git blob
`87df4c51e3d9a195cf54a2f509e3a72b3728c9a9`, SHA-256
`5a3029dca51c2b41a3cd97a07109a4aa26f50048316790a6d79c97607a0e646f`.
Parameters are fixed in reference.py. The contract digest is provenance.
Before freeze the custodian verifies the separate immutable input snapshot,
source commit and SHA256SUMS (LF bytes), environment and launcher. The
worker reads no external model, vectors, trial data or MC files.

## Invocation after independent review and joint freeze

Use the isolated Linux Python 3.9.25 runtime with NumPy and cryptography
36.0.1 and a private ED account, tree and output parent. Invoke
`/nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s /absolute/path/sealed.py authorized-ed NEW_ABSOLUTE_ATTEMPT_DIR`.
Pass exactly one ED Fernet key as 44 bytes on inherited fd 3 followed by EOF.
Use a clean import path and capture process streams from interpreter startup.
Only the process JSON line is public. Exit 0 means sealed regardless of
scientific failures. Exit 1 means failed. Preserve the whole attempt,
including partial files and encrypted failure.box when available. Invalid
keys or unavailable fresh directories can prevent encrypted error storage.
Lock artifact hashes, source, input, environment and attempt manifest
independently. Only the custodian decrypts after both locks and review.

## Failure custody

The supervisor must provide a distinct private stderr pipe, verify its
reader and protect its records from launch onward. The worker checks FIFO
type and separation from stdout. These checks cannot authenticate the
reader. It duplicates the pipe before suppressing uncontrolled writes.
Only stage identifiers, built-in exception categories and traceback line
numbers go to that descriptor. No messages, source, arguments or locals
are logged. The original chain is emitted before trying failure storage.
A secondary storage exception produces another private record. Without
a usable key and a newly created private directory, only the supervisor
record is available. Invalid supervisor wiring fails closed.

On execution failure, failure.box has eligible=false, failed, unattempted,
completed, checks, sealed and exception. The completed mapping holds
finite JSON snapshots of finished sections, including each time's matrices
before its pencil solve. Checks reflect the last completed checkpoint.
The sealed list identifies completed normal writes. An incomplete attempt
is always ineligible even if some normal boxes exist. Check exit status
and the entire attempt manifest. Python exceptions permit best-effort
preservation. Abrupt process loss can destroy in-memory snapshots.

Run test_sealed.py with -B -E -s for synthetic unit tests. The tests
substitute both the ED module and cipher and mock output storage.
They do not validate Linux supervisor wiring or physical calculations.

## Construction and checks

In ascending modes 2*i+flavor (up first), restrict distinguishable particles
to the exterior square. Use orbital exchange symmetric and antisymmetric
projectors once per unlike pair and simultaneous flavor exchange. Check H
against coupled-orbital coefficients and sorted fermion insertion/removal.
Use L^2 = L_- L_+ + M(M+1) and polynomial projectors for M, L^2 and X.
Resolve every magnetic block via projector eigenvalues above the midpoint
between zero and one. Verify projector identities, ranks, partner spectra,
full resolution and the unsplit eigensystem.

Independently form the ordered spinor determinants and their specified
sums and differences. Check each span against its M=0 projector. Compare
H0 block roots with full sector roots. At both prescribed beta values use
sector propagation at half time and independent unsplit propagation at full
time. Keep all cross blocks and absolute normalization. Whiten each metric
strictly above max(1e-12, 1e-9 times its largest eigenvalue). Check both
whitened and original generalized equations. Compare sorted ordinal energies
within label, retaining repetitions and treating adjacent gaps at most 1e-10
as unresolved. Rank loss or count mismatch invalidates the sector match.
No ED vectors leave the worker. The independent audit owns MC comparison.

## Encrypted UTF-8 JSON

* spectra.box contains ascending absolute M=0 energies by sector.
* matrices.box contains H0, projected sector spectra and ordered finite
  entries with beta, G, K, metric and roots. Matrices use nested real rows.
  Keep all metric eigenvalues and all computable retained roots.
* diagnostics.box contains dimension, multiplicities including partners,
  residuals and failures. The nine contract maxima use absolute Frobenius
  norms except for maximum absolute sorted spectral differences. Tolerance
  is 1e-10. Check imaginary components before extracting real matrices.
  Unmatched counts and rank failures remain sealed with the other failures.
  These deterministic residuals do not estimate sampling uncertainty.

No numerical execution or independent review is claimed in this revision.

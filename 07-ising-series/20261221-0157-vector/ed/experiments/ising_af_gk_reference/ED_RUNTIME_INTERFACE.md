# ED v3 runtime interface

Target N=2 only. Formal backend FuzzifiED.jl 2.0.1, registered package
tree c2b1d1622d0b8d9d652a19cf19b341de4e673385. No Python ED fallback.
Common contract revision 1 at 23887756a62fa926eaf693953bb0ad3891b01d1e,
SHA-256 62585602a637daeec346c02c49b21888b6c85c6760a08b30a76eec0e18afbf0d.
Package UUID b45b6d2d-92f2-400f-a7df-d2d897927e5f at upstream commit
877d1403f97a7044645af48df5caa8cd0e211a8a. Runtime verification pending.

## Dependencies and tests

FuzzifiED 2.0.1 is the only direct external Julia dependency.
LinearAlgebra is a Julia standard library. The driver emits its own
restricted JSON and needs neither JSON.jl nor JSON3.jl. Preserve the
registered package and its resolved dependencies unchanged. Bind the
exact compatible Julia executable and version from the final verified
inventory. Julia 1.10 is excluded because the package uses the greedy
thread scheduler. No assumed Julia path or compatibility workaround.

From the snapshot directory the synthetic suite is

    python -B -E -s -m unittest test_formal test_sealed test_sector_contract

No Julia process, package import or physical fixture is part of this
suite. The allocated-node syntax and import checks belong to runtime
infrastructure only.

## Assets and launch

Stage an immutable experiments/ising_af_gk_reference snapshot with
sealed.py, formal.py, formal.jl, sector_contract.py, CONTRACT.md,
README.md, MAPPING.md, ED_RUNTIME_INTERFACE.md, SHA256SUMS and test_formal.py,
test_sealed.py and test_sector_contract.py.
Include reference.py for checksum verification. It is auxiliary only and must never be imported by the worker.
Separate immutable Julia project directory
contains Project.toml and Manifest.toml. Provide Julia and its private
offline depot with packages, artifacts and verified compilation caches.
Do not use excerpt files as package source. No unpinned project resolution.

    /abs/python -B -E -s /abs/ed/sealed.py authorized-ed /abs/new-attempt

The supervisor constructs a fixed allowlist from verified, hash-bound
ED backend metadata. Populate the Julia executable, project, depot and
all Julia and thread variables below from this binding. Do not inherit
ambient shell exports. The paths below are placeholders.

Supervisor supplies ED-only fresh Fernet key via fd 3 (44 ASCII bytes
then EOF), ED_JULIA=/abs/julia, ED_PROJECT=/abs/project,
JULIA_DEPOT_PATH=/abs/depot, JULIA_LOAD_PATH=@:@stdlib,
JULIA_PKG_OFFLINE=true, JULIA_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1,
OMP_NUM_THREADS=1, MKL_NUM_THREADS=1. No startup customization, shared
cache writes, network, user site, inherited preload or other role inputs.
Child command, without shell, after closing key fd

    /abs/julia --startup-file=no --history-file=no --compiled-modules=no --threads=1 --project=/abs/project /abs/ed/formal.jl

Julia has no key. First stdout line is ED-v3-FuzzifiED-2.0.1 after
imports and package/thread checks. It completes reference_import. Next
come nine newline-delimited UTF-8 JSON objects in science stage order,
each with stage, data, residuals and failures, bounded at 1 MiB per line.
Each validated frame completes that stage only. Require EOF and exit 0
before assemble completes. Julia stderr can contain raw diagnostics and
must remain private, including on startup failure. Child stdin closed, stdout private pipe for structured
stage records, stderr private supervisor capture. No raw stream is public.
Capture interpreter startup, validate a separate monitored stderr pipe,
and manage the entire process group on timeout. Worker stdout exposes
only the agreed process JSON. Protocol errors, failed import, wrong
identity, abnormal exit, missing stage or trailing output fail closed.

## Receiver history and private conflict evidence

Every frame carries cumulative residual maxima and an append-only list
of failures. A decrease, deletion, replacement or reordering invalidates
the current frame before its checkpoint. Every increase strictly above
1e-10 needs new failure evidence. Category/check labels must agree with
the corresponding maximum. An opaque unqualified failure label covers
at most one increase and always prevents certification. Dimension and
all multiplicity tokens in spectra and diagnostics must be nonnegative
JSON integers. No boolean or float substitution is accepted.

On a rejected input record the worker attempts to preserve its exact
bytes on the monitored private stderr pipe. Keep this channel private,
drained and bound to the attempt. Records carry rejected_sha256, length,
offset and base64 for chunks of up to 2048 raw bytes. Reassemble by
byte offset and verify the whole-record digest. Retention is bounded
by the first rejected line or 1 MiB, whichever comes first. A broken
pipe, kill or short capture can lose evidence. No evidence is inferred
from missing bytes. Retain all original private records. These records
never enter scientific payloads or the public channel. A contradiction
preserves the last valid prefix in failure.box when storage succeeds.
No additional files or fields in the common wire contract.

## Binding and gates

Custodian pins source commit and LF hashes, standalone contract bytes,
fresh v3 campaign, role, key identity, exclusive output path, attempt,
interpreter hashes and versions, Julia project and manifest hashes,
registry revision, FuzzifiED UUID/version/tree and installed tree check,
dependency/artifact hashes and origins, system libraries, BLAS backend,
thread settings, environment, scheduler allocation and actual hostname.
Verify before launch and lock evidence privately afterwards. Verify the
same actual allocated epyc9755 host for all frozen campaign steps including
replay/audit. No requirement to reuse a previous campaign node.
Shared researcher UID means procedural separation with distinct snapshots,
paths and keys. Never import data or code from another role.

Only infrastructure on the allocated node may import or compile Julia
packages after static exclusion of physical precompile workloads.
Nonphysical checks include source integrity, interpreter identity,
offline dependency paths, threads, synthetic transport/fault injection,
fd isolation and directory sync support. Do not invoke formal.jl, build
model operators or evaluate physics in preflight. Independent review,
new contract, fresh identities, verified deployment and joint freeze
are prerequisites to execution.

## Failure boundary

Preserve baseline normal spectra.box, matrices.box and diagnostics.box.
Use completed stages only for N=2 as required by revision 1.
A caught failure attempts encrypted failure.box with eligible=false,
failed stage, ordered unattempted suffix, sealed prefix, completed science
prefix, checks and private exception. No unfinished labels are promoted.
Sync attempt parent after creation and attempt directory after every
flushed, file-synced and closed exclusive box. A failed sync fails the
attempt. In-memory records are volatile. Hard termination can lose all
unsealed work. Preserve every attempt, including incomplete files and
private failure records. No retries, replacements or eligibility recovery.

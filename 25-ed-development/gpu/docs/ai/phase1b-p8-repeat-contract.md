# Phase 1b p=8 clean repeat contract

This route is limited to N=6 `00p`, block size 8, and the two frozen modes.
It runs three separate Julia processes per mode.  The repeat launcher refuses
a dirty worktree for an acceptance attempt; dirty execution is diagnostic-only.

Each child independently rebuilds the exact model, writes non-cache O5P8EV2
published CPU/GPU payloads plus O5P8OS2 oversolve energies for an independent
48/49 boundary check, and records direct convergence, raw/refined Gram,
residual, boundary, eigenvalue and labelled-projector gates.  The aggregate
rebuilds H/L2/C2, validates every binary header/length/hash/finite payload,
then compares labelled projectors and unordered energies across all repeats
and modes.  It must see a closed 48/49 boundary, repeat energy spread at most
`1e-10`, and repeat labelled-projector sine at most `1e-7`.

Passing this route is still `computed_unvalidated` until independent review.
Every child and the aggregate must receive and verify the SHA-256 of this
contract.  The route additionally pins the reviewed FuzzifiED CUDA extension,
KrylovKit dispatch/block/factorization/default sources, and Project/Manifest/
LocalPreferences hashes in the JSON contract.  A dirty diagnostic run always
emits `failed`; it is not promotable evidence.

The launcher requires `PHASE1B_JULIA_EXE` (or `-JuliaExe`) to name the
confirmed Julia executable.  The runtime path is deliberately not hard-coded
in the UTF-8 script, so Windows PowerShell 5.1 cannot corrupt a non-ASCII path
before the fail-closed runtime check.

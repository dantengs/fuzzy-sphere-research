# Independent source clearance

**CLEAN · READY** for the authorized small trial's nonphysical preflight under the shared-account scope below. No outstanding source blocker. This is a source verdict only.

- MC codex/ising-af-gk at 1f211a6aad347f185139c47fbc4b975ece8b99f1, experiments/ising_af_gk
- ED codex/ising-af-gk-ed at 7d2aec4ec5b12ee0922cb7548e6af9d299587bce, experiments/ising_af_gk_reference

Before tools I reconfirmed no exposure to physics outputs. Worktree branches and HEAD matched. Compared committed MC blobs against b1d9da029d34e5648ad7a1e7832049a1fe15a1fc and inspected pinned sources via git show. Only PLAN.md, audit.py and test_synthetic.py changed. The b835836 change affects PLAN.md alone. ED is unchanged. Verified the ED SHA256SUMS entries and the shared contract SHA256 5a3029dca51c2b41a3cd97a07109a4aa26f50048316790a6d79c97607a0e646f. No change to scientific inputs, model, estimators or numerical thresholds. No science entrypoint, physical evaluation or scientific output access. 尚未进行真实数据核验。

## Failure handoff cleared

ED sealed.py 9–15, 79–90, 111–121 and reference.py 227–289 agree with MC audit.py 191–297 on stage order and the nested completed mapping. evidence.py 28–76 checks each registered ciphertext before decryption. audit.py 299–318 calls ingestion only after trust checks and collection. The original envelope remains under ed_coverage.failed.failure. The adapter extracts the nested spectrum, preserves its metadata, separates completed diagnostics from intermediate checks and assembles deterministic and time-dependent sections.

The adapter flags prefix, suffix, eligibility and sealed-inventory discrepancies. It ignores unexpected stages and rejects wrong-time snapshots. It selects each time once, preferring the full checkpoint, records inconsistent shared fields and marks matrix-only fallback provenance. Matrix-only records cannot supply roots. Normal authenticated sections take precedence, with conflicts and alternate sources recorded. A malformed failure can still yield individually usable descriptive evidence. It cannot qualify for acceptance.

MC audit.py 74–173 retains independent root and matrix differences, target-specific reasons and MC changes. Lines 176–188 veto a decoded failure before certification regardless of scheduler status. evidence.py 142–144 independently disqualifies incomplete or quarantined evidence. The earlier failure-wire-format blocker is resolved.

## Independent synthetic verification

Local Windows Python 3.14 with -B -E -s, immutable Git source bytes and disposable files. All 15 MC synthetic tests and 7 ED wrapper tests passed. The suites covered conflicts, duplicate times, normal-source preference, quarantine, missing roles, provenance and failure veto. All scoped Python files parsed under the Python 3.9 grammar setting. This is a syntax check only.

I additionally ran the pinned ED _worker and actual _seal with a dummy reference module, disposable Fernet keys and mocked descriptor and destination setup. MC model and spectrum were stubbed. I independently registered the generated ciphertext digests and passed them through the pinned collection, recovery and audit routines. Injected failures at finite_1, seal_matrices and seal_diagnostics all yielded the expected authenticated envelope, available matrix differences, precisely supported root differences and source selection. No conflict appeared on these well-formed records. Each attempt remained inconclusive even with synthetic scheduler success and never reached ED certification. No real ED kernel was imported.

## Binding custody clarification for these pins

PLAN.md 156–164 accurately describes the shared Unix account. Two earlier instructions remain literally present in the frozen files. REFERENCE.md 4 requests a separate account and ED README.md 14–16 requests a private ED account. Neither is a factual certification. For this trial the user's shared-account clarification and PLAN.md 156–164 supersede those account clauses only. Preserve the original contract bytes. Carry the following scope in the joint freeze and both role deployment records so the standalone ED instructions are unambiguous.

> Both jobs run under Unix account researcher. Independent clean authors use distinct immutable role snapshots, separate data directories and distinct keys. Neither role reads the other's source or data. The coordinator accesses no numerical output before both locks and independent audit. The independent flag attests to verified procedural separation only. No separate Unix accounts or protection against a malicious same-UID owner are claimed.

This review certifies no account isolation. The attestation in PLAN.md 206–209 and audit.py 304–306 depends on external evidence of those procedures. No inference of independence follows from separate filenames or keys alone.

## Remaining external gates

Deployment review, registration of this scope, runtime and origin verification, isolated packaging, private startup streams and receipts, scheduler binding and compute-node nonphysical preflight on the exact pins remain required. The synthetic tests do not establish those deployment facts. Standing authorization covers the small trial after these checks. No additional user permission or enlargement is implied by source clearance. Previous reviews are preserved.

# Independent preflight review of the updated controls

**Verdict — HOLD fs2 pending one independent verification fix.** The input snapshot and synthetic evidence passed integrity review.

### Blocking finding

control_replay.py:76–79 (`control_replay.py#L76`) normalizes the original seeds and checks their span and rank, but does not independently check their symmetry defects against the strict \(10^{-10}\) Frobenius threshold required by plan.md:31 (`plan.md#L31`).

The producer checks normalized seeds, initial SVD columns and every subsequent retained block. Independent replay checks every retained block, including the initial SVD block. Its normalized-seed check currently relies on calling the producer’s `krylov` implementation.

Add a separate `c.actions(seed)` check for all three labels before accepting the initial frame. Refresh the frozen snapshot and synthetic evidence afterward.

### Verified evidence

| Check | Result |
|---|---|
| Frozen source and configuration hashes | 22/22 matched |
| Synthetic source hashes | 6/6 matched |
| Reconstructed synthetic stdin SHA-256 | Matched |
| Input tar | 13/13 members matched, including 9 objects |
| Independently reconstructed worker freezes | 4/4 matched |
| Trial/reference input separation | Passed |
| Trial/replay node constraint | Correctly wired |
| Ordered-spectrum expansion and release gates | Present |

**Recorded syn2 stdout**
```text
SYNTHETIC JOINT PASS 15 LONG DOUBLE BITS 63
```

Recorded exit code was zero with zero stderr bytes. The synthetic tests cover both polynomial recurrences and artificial label grids. They do not exercise the complete Krylov, replay or ordered-evidence workflow. Runtime authenticity remains independently unconfirmed.

**SHA-256**

- Manifest `38f55a8c159da2ab5d4ca3d9aad2adf29e6a36e6c00ba2821e0c9fb72c10e3cc`
- Input tar `100bf8127e9cb48209d0c98389962037d5f47aa2916d42805ee55a95377a67de`
- syn2 `03dab9676a8551bf5c89a568e8dd6b9f2ecb81035e1a70e60c8cfe87d2363e3a`

I found no reference leakage or outcome-dependent selection in the reviewed sources. Git access was restricted, so I relied on dispatcher verification. All checks were read-only. No scientific execution, physical-data inspection, remote access or writes occurred. No production outcome has been verified.

The fs2 input was retired without physical submission. The checker now uses all three independent generator actions on the normalized input columns, not only the orthonormal frame. New synthetic and freeze identifiers are syn3 and fs3.

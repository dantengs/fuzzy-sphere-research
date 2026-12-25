# Packaging pass and hold before the second smoke

**HOLD — one blocking issue before cluster smoke.**

- **Raw evidence retention.** `smoke_trial.py:35–85` deletes `out.zip` when the temporary directory closes. Only hashes survive, preventing the required independent post-test verification. Preserve the sealed raw ZIP and bind it to the receipt before submission.
- **Packaging passed.** Independently verified both ZIP hashes, member structure, CRCs, manifests and all release3 source bytes against the worktree. The mathematical implementation is byte-identical across releases. The truncation guard, missing-source rejection and scale-ratio documentation are consistent.
- **Technical tests.** All seven recorded exit codes and output digests match independently reconstructed expectations. Raw process transcripts were unavailable, so execution itself remains unverified.

Release3 SHA-256 is `6c3f311e431b409a53fe61052f2461a5677a152b767901ac019aa246fcb1be77`.

No evidence of cheating or reference-data injection was found. Git verification relied on the dispatcher. No scientific code was executed, physical data accessed or files modified.

Addressed before execution by retaining a sealed copy of the raw output. The first test's technical evidence remains separate. Its output digest will also be checked against the new retained copy.

# Additional packaging review before smoke submission

**HOLD — portable2 1.0.1. One remaining submission blocker.**

- **Raw evidence retention.** `smoke_trial.py:52–68` still deletes `out.zip` if sealing raises an exception. Preserve the private working directory in quarantine until encryption and readback verification succeed.
- **Independent verification.** `collect_smoke.py:33–44` verifies the ciphertext digest and permissions. Post-test acceptance still requires an independent authorized verifier to authenticate the retained ZIP and reproduce its recorded digests.
- **Packaging passed.** Independently verified all seven ZIP entries, CRCs, manifest and source bytes against the worktree.

Release SHA-256 matches `6c3f311e431b409a53fe61052f2461a5677a152b767901ac019aa246fcb1be77`.

No evidence of cheating or reference-data injection was found. Git verification relied on the dispatcher. No scientific code was executed, physical data accessed or files modified.

A private directory must survive a failed seal. The next revision uses an explicit success branch for cleanup. No job ran with the rejected collector workflow.

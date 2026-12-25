# Preflight clearance for the quarantined smoke workspace

**CLEARED for portable2 1.0.1 smoke submission.**

- `workspace()` preserves `out.zip` on sealing failure and attempts to mark the private directory `QUARANTINED`. Cleanup occurs only after successful sealing and validation.
- All five packaged Python source hashes match `release3.json`.
- No reference-data injection, cheating, or submission-blocking implementation defect found.

Reviewed `smoke_trial.py` SHA-256 is `6bfe8f4d81a896d4df5d253b9efecca8a49d6562135ff0dfb9d6a59af0b6e409`.

Git verification relied on the dispatcher. Review was static and read-only. No scientific code ran or physical data was accessed. Independent authenticated raw-output verification remains required after submission.

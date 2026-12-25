**BLOCKED — do not start blind testing yet.**

One deterministic compatibility issue remains.

- `experiments/so3_deep/ising2/replay.py:71,73,75,80` uses `int.bit_count()`, introduced in Python 3.10.
- `experiments/so3_mc/n12/engine.py:93` requires Python 3.9.25.
- The mandatory audit will therefore raise `AttributeError` during basis reconstruction, preventing certification and release.

Replace all four calls with a Python 3.9-compatible population-count implementation, then freeze the corrected sources before submission.

**Other remediation checks passed static inspection.** The 15 individual products and single audit, sparse reference contractions, common source pins, mandatory penalty metadata, approval schema, exact seal labels, independent decision recomputation and publication readback are implemented.

One additional hardening recommendation is to recompute the penalty payload digest at release. `proof.py:205` currently validates its hexadecimal format only.

Branch confirmation relied on the dispatcher because local Git access was unavailable. No scientific execution, data access, decryption, network activity or filesystem changes occurred. 尚未进行真实数据核验。

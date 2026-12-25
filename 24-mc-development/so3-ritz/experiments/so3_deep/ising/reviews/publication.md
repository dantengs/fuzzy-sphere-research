**Verdict — No blocking scientific or CSV defect found in the blind source review.**

- **CSV:** All 54 rows, quantity ordering, signed differences, standardized residuals, jackknife statistics, replica comparisons and warning rules match the locked plan.
- **Penalty ED:** The fermionic exchange signs, orbital raising operator, penalty separation bound and sector-root ordering are correct.
- **Independence:** The penalty check independently reconstructs the symmetry operators and solves the spectrum using the trial Hamiltonian. It is a supplemental spectral check, not a third independent Hamiltonian implementation.
- **Release:** `publish.py` writes a plaintext archive before the separate `verify_table.py` readback. Its `SEALED` message is misleading. Treat successful readback as the publication check.
- **Claims:** `primary` denotes the designated trial depth. ε and T remain finite-size candidates. The benchmark establishes neither statistical coverage nor computational speedup.

Static review only. No scientific data, technical records, execution or decryption were involved. Branch confirmation relied on the dispatcher.


## Release status

The dispatcher changed only the final status wording to identify the plaintext candidate archive. Its SHA-256 must be independently authenticated against the Git receipt, and both passes of verify_table.py must pass before any human inspects values. The sealed computational originals remain encrypted separately.

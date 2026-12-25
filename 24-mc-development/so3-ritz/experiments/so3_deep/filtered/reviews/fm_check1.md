# Blinded independent review of fm_check1

**FM technical review — CLEAR TO PROCEED** to the next blinded group, subject to the existing approval and live-replay gates. This clearance does not authorize unblinding or certify physical conclusions.

### Independently verified

- All 22 frozen source hashes match the working files.
- All four tar archives match their recorded SHA-256 digests. Exact archive membership, headers, permissions, payload hashes and receipt bindings passed.
- All five jobs have distinct identifiers, matching freezes, ciphertext receipts and completion records. The verifier started after every producer finished.
- Trial and reference inputs are separate. The verifier binds all four producer receipts.
- Reviewed the projector mathematics, independent Hamiltonian and symmetry implementations, Krylov reconstruction, residual checks, cluster handling and ordered-spectrum comparison.

No evidence of substituted inputs, reference leakage or manipulated archive membership was found.

### Findings and limitations

- **Nonblocking edge case.** `assess.py:115–123` and `control_audit.py:243–252` use different energy boundaries for optional dipole label validation and replica coverage. An unusually wide transitive cluster could leave some labels unchecked. This is a source-level risk, with no determination of whether it occurred.
- Replay shares the production coefficient generator. Its independent operator construction and polynomial evaluation provide additional checks, while coefficient generation remains a shared dependency.
- Slurm reports two allocated CPUs and one CPU per task. Detailed thread evidence remains encrypted.
- Git access was unavailable. I relied on the dispatcher’s branch verification. I independently verified ciphertext and technical evidence without decrypting outputs, reproducing remote checks or executing scientific code.

### Evidence SHA-256

| Evidence | Digest |
|---|---|
| FM sealed archive | `5dc7b32e6bcf869c8879c8b64922a864918ce0999bacfe52b0f9e683e0ac08df` |
| Verifier sealed archive | `47043f1ef45de7cf23f084f0178d55b43db01eb7ab4fa563bf0e097bc01a4c4c` |
| Verification proof | `51bc8a2f6414561cf82416e968b4f77a478e157a3aa6e9e3ac3d6b3b523751fc` |
| Ordered replay receipt | `c95a2411b58fa9c116813f5cbdd4eb4ce0c6f2bebf050b68fd360c6754b4fa96` |

Blindness preserved throughout. No files were modified.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 c95a2411b58fa9c116813f5cbdd4eb4ce0c6f2bebf050b68fd360c6754b4fa96 binds the recorded checks and the source of the supplemental reader.

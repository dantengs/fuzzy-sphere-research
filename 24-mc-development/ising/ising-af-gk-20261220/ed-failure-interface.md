# ED failure wire format at 7d2aec4ec5b12ee0922cb7548e6af9d299587bce

This is a source-derived interface description, not numerical evidence. It contains no ED algorithm or numerical outputs. Use with the independent final-source-review.md requirements.

The authenticated failure.box JSON has keys eligible (false), failed (stage string), unattempted (remaining stage list), completed (mapping below), checks (latest residuals and failures), exception (sanitized private diagnostic), and sealed (normal output names already sealed).

Stage order: key_read, crypto_import, key_init, destination, reference_import, spectra, unsplit, H0, projected, finite_0_matrices, finite_0, finite_1_matrices, finite_1, diagnostics, assemble, seal_spectra, seal_matrices, seal_diagnostics.

Only stages with payloads appear in completed. Each is a strict-JSON snapshot at successful stage completion:

- spectra: {spectra: mapping of sector label to energy list, dimension: integer, multiplicities: mapping}.
- unsplit: {residuals: mapping, failures: list}.
- H0: matrix as nested lists.
- projected: mapping of sector label to energy list.
- finite_0_matrices and finite_1_matrices: {beta: number, G: matrix, K: matrix}.
- finite_0 and finite_1: {beta: number, G: matrix, K: matrix, metric: mapping of sector label to list, roots: mapping of sector label to list}.
- diagnostics: {dimension: integer, multiplicities: mapping, residuals: mapping, failures: list}.

The finite indices correspond in order to the standalone REFERENCE.md beta list. A complete finite snapshot and its earlier matrix-only snapshot describe the same time. The writer's normal matrices.box is {H0: matrix, projected: mapping, finite: list of complete finite snapshots}. Its normal spectra.box is the inner completed.spectra.spectra mapping. The normal diagnostics.box equals completed.diagnostics. Normal output names are spectra, matrices, diagnostics. No completed.matrices aggregate is created. The checks field is partial validation progress, never a complete diagnostics certificate.

Independent review requires retaining original envelope/provenance and conflicts, preferring normal sections, assembling available partial sections without duplicate times or invented roots, stage/beta consistency validation, source labels, unconditional failure veto, and integration tests through authenticated collection for late pencil failure and output write failure.

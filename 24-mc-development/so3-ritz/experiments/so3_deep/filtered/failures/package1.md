# Unreleased packaging attempt

The first package_trial.py invocation wrote the source archive but failed the final HEAD stability assertion at line 79. The Git revision changed from a211fc7 to 93a4471 during this attempt. The only changed file was experiments/so3_deep/scales/records/ul_matrix1.json. No worker was launched by package_trial.py. The original archive remains in scratch/so3_filtered/release1 and has no acceptance receipt.

The second invocation at revision 12f2d07 passed all checks. Its seven-member ZIP has the same SHA-256 as the retained first archive, 4224ff6071bc5c884b7d983f51162d88546667f70017330590b6e01c561a486c. Only the second release has a verified package record (`release2.json`). This archive is a separate validation utility and does not change the main 2.0.0 solver.

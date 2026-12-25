# Ordinary O(5) affine reduced-basis pilot

Result: **physics_pass_performance_fail**. Physics validation: **True**; performance validation: **False**.

This is a real N_orb=4 calculation in the production six-flavour O(5) singlet-even sector (basis dimension 78), not a toy matrix. The tested grid has 441 points, 25 exact snapshots, retained rank 5, and 12 off-snapshot exact holdouts.

## Accuracy

- Maximum affine-action relative mismatch: 3.3212317563457034e-16.
- Ritz-minus-exact energy range on holdouts: [-2.220446049250313e-16, 1.3877787807814457e-16].
- Maximum direct Ritz residual: 1.7297266665237864e-16.
- Maximum direct-vs-256-bit-offline-Gram residual difference: 4.474674817121113e-17.
- Maximum independent direct-vs-RB energy difference over all 441 grid points: 3.33066907387547E-16.
- Maximum leakage of the retained subspace under an individual affine component: 1.457569183258767e-12.
- Maximum RB-analytic vs exact Hellmann-Feynman slope absolute error: 3.552713678800501e-15.
- Maximum exact Hellmann-Feynman vs stable finite-difference slope absolute error: 1.410871419693649e-12.

## Performance

- Cold direct wall: 17.81453 s; cold complete RB wall: 19.23792 s; speedup: 0.926x.
- Direct internal workflow: 0.8433727 s; RB internal workflow: 2.2626891 s; speedup: 0.3727x.
- Peak RSS direct/RB: 583.41 / 590.68 MiB; ratio 1.0125.

The cold comparison uses two fresh one-thread Julia processes and includes runtime/package load, workspace and operator construction, all solves, RB snapshot/projection work, exact holdout/slope validation, and output. Protected dimensions and the production tuning cost are unmeasured because they require multiplets from sectors deliberately excluded from this shortest ground-sector pilot.

See benchmark_summary.json, gate_summary.csv, holdouts.csv, slopes.csv, affine_checks.csv, direct_grid.csv, rb_grid.csv, and the raw stdout/stderr logs in this directory.

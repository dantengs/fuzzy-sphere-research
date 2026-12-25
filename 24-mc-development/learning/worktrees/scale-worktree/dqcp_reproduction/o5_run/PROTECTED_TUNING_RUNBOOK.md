# O(5) protected-only paper-scale tuning

This workflow selects couplings without using Monte Carlo values for the
unprotected primaries `phi`, `S`, or `T2`.

The protected score fits one common scale to

```text
(stress, current, dphi-phi, dS-S, dT2-T2, ddphi-phi)
targets = (3, 2, 1, 1, 1, 2)
```

and reports the equal-relative-error RMS as `cost_protected`.  A point missing
any required descendant has `protected_valid=false` and is never selected in
`--selection-cost=protected` mode.  Legacy `cost_full` and its dimensions are
preserved for regression only.

## Stage 1: extend the old protected-cost boundary

The old `N_orb=4...7` scans all point toward lower `U1` and higher `h1`, with
their protected minima at the old corner `(0.187,-0.096)`.  The first new
overlapping patch is therefore

```text
U1 = 0.177,0.182,0.187
h1 = -0.096,-0.0935,-0.091
```

Submit the isolated, resumable scan array with `N_orb` as its array index:

```bash
export O5_PROJECT_DIR=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/dqcp_reproduction_protected_<commit>
export O5_SCAN_LABEL=coarse_edge_3x3
sbatch --array=4-7%1 "$O5_PROJECT_DIR/o5_run/slurm_protected_scan_node1.sh"
```

Coarse scans use `--boundary-policy=warn`.  If the minimum remains on the new
outer boundary, extend only the active direction before any fine scan.

## Stage 2: per-size fine scan

After an interior coarse minimum `(Uc,hc)` is found for each size, scan

```text
U1 = Uc + (-3:3)*0.001
h1 = hc + (-3:3)*0.0005
```

and require `--boundary-policy=error`.  Use `N_orb=4...7` protected minima to
fit the running couplings.  Predict the `N_orb=8` center and use a `5x5` fine
grid; use a `3x3` `N_orb=9` grid first and expand to `5x5` only after it is
interior.

## Production recheck

Grid scans use `states=14`, `eig_tol=1e-9`, and `ncv=36`.  Recompute each final
best point with `states=18`, `eig_tol=1e-10`, and `ncv=48`, then repeat the
continuum extrapolation using protected-scale dimensions.  `N_orb=9` may use
same-size coupling warm starts, but must not use the uncertified `N=7 -> 9`
mapping.

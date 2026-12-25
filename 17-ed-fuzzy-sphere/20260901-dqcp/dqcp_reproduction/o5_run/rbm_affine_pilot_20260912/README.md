# O(5) affine reduced-basis pilot

This directory is an isolated N_orb=4 benchmark. It includes the production
`../o5_vector_scan.jl` read-only and tests the singlet-even ground-state sector
of

`H(U1,h1) = H_density - U1 H_gradient + h1 H_field`.

Run from PowerShell:

```powershell
.\run_pilot.ps1
```

The harness uses the locked workspace-local Julia 1.10.12 runtime and depot,
starts fresh one-thread processes for the direct and reduced workflows, polls
peak working set, and writes timestamped raw and summarized results under
`runs/`. It does not instantiate packages or modify the production source,
project, manifest, depot, or runtime.

The result is deliberately labeled `conditional_ground_sector_validation`.
This is a dense, single-symmetry-block pilot, not a proxy for the production
multi-sector iterative eigensolver. The report separates complete cold
end-to-end timing from an explicitly labeled online-grid-only timing that
excludes startup, setup, snapshots, projection, validation, and output
aggregation.

Each completed run includes `provenance_receipt.json`, which records the Git
branch and HEAD, SHA-256 hashes of the production source, pilot, harness,
Project.toml, and Manifest.toml, plus Julia/FuzzifiED versions and CPU, BLAS,
and thread settings.

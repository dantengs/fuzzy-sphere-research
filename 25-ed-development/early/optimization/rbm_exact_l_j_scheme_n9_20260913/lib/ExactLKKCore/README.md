# ExactLKKCore

Model-independent exact-angular infrastructure with only Julia standard-library
linear algebra and sparse-array dependencies.

The public API covers adapter capabilities, checked blocks and target-by-source
transitions, complete-dense multiplicity-certified spectra, energy-lowering
small-mode projections with explicit component factors, and phase-fixed scaled
real constraint fits. Unsupported adapter features throw instead of returning
empty matrices.

Run the tests from the parent environment:

```powershell
julia --project=dqcp_reproduction \
  dqcp_reproduction/lib/ExactLKKCore/test/runtests.jl
```

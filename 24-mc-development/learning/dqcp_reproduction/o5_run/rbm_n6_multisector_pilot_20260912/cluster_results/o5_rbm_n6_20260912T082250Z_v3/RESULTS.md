# O(5) N=6 reduced-basis cluster result

## Traceability

- Slurm job ID: `1308`
- Slurm job name: `o5_rbm_n6_ar2609_11675_v3`
- Run ID: `o5_rbm_n6_20260912T082250Z_v3`
- Node: `epyc7j13-256-0`
- Runtime: Julia `1.11.7`, FuzzifiED `1.3.0`
- Model: `H_density - U1 H_gradient + h1 H_field`
- Scope: N=6, ten highest-weight sectors, five snapshots, 25 timing
  queries, 12 exact holdouts
- Result root:
  `/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results/o5_rbm_n6_20260912T082250Z_v3`

Job `1305` (`v2`) is retained separately as a pre-computation failure: it
exited before physics work because `/usr/bin/time` was unavailable. The
non-physics dependency was removed in `v3`; no result path was reused.

## Performance result

- Matched direct queries: `36.5978 s`
- Matched RB online queries: `1.5011 s`
- Online speedup: `24.3811x`
- RB offline snapshots/SVD/projection: `9.0328 s`
- Common setup: `5.2646 s`
- Direct 25-query workflow (`setup + direct`): `41.8623 s`
- RB 25-query workflow (`setup + offline + online`): `15.7985 s`
- Matched 25-query workflow speedup: `2.6498x`
- Amortized break-even: `6.4343 queries`

Thus the reduced basis gives a material repeated-query speed improvement at
N=6, including its offline construction cost for this 25-query workload.

## Physics result

The affine Hamiltonian and target physical outputs pass:

- maximum affine-action relative error: `6.39e-16`
- raw component Hermiticity error: `0`
- all 12 holdouts have finite full CFT data
- all six protected dimensions are present in direct and RB results
- maximum protected-dimension difference: `1.16e-10` on holdouts and
  `1.66e-10` on the 25 timing points
- maximum tuning-cost difference: `1.45e-11` on holdouts and `2.55e-11` on
  the 25 timing points
- ground-state slope check: pass
- selected publication boundaries do not cut a snapshot/holdout multiplet

The raw state-by-state validation does not pass:

- maximum ordered state-energy difference: `2.6367e-2`
- maximum RB full-space residual: `3.2939e-3`
- maximum L2 residual: `3.0889e-3`
- maximum C2 residual: `5.1108e-4`
- maximum reported principal angle: `pi/2`

The dominant ordered-spectrum discrepancy is a multiplicity mismatch in exact
degenerate clusters, not an affine-Hamiltonian mismatch. At holdout 9 in the
55-dimensional sector 10, the dense spectrum has a threefold level at
`E = 0.622051410969563`, while the production-style `GetEigensystem` call with
`nst=16,ncv=32` returns only two members. Increasing `ncv` to 48 restores all
three. The RB spectrum contains the third member, so subsequent index-wise
comparisons are shifted and incorrectly look like violations of the Ritz
upper bound. Similar multiplicity sensitivity appears in sectors 6 and 8.

An independent post-run audit found that all 252 ordered energy differences
larger than `5e-4` have a nearby direct eigenvalue in the same holdout and
sector (worst nearest match `6.44e-5`, median `5.89e-13`). This supports the
degenerate-index-shift diagnosis for most energy discrepancies. However, 48
RB states still have genuine full-H residuals above `1e-4`; the largest is
`3.2939e-3`. These high-excitation states remain outside the validated scope.

## Supported conclusion

For the N=6 O(5) parameter rectangle tested here, the paper's affine
reduced-basis idea materially accelerates repeated calculation of the protected
CFT observables and tuning cost while preserving those outputs to about
`1e-10`. It is already beneficial for 25 queries and breaks even after about
seven queries.

This run does **not** validate replacement of the complete raw eigenbasis or
state-by-state spectrum. A production upgrade must first make degenerate
multiplet extraction symmetry-complete (or compare unique labelled multiplets
rather than raw ARPACK vector indices) and recheck full-space residuals.

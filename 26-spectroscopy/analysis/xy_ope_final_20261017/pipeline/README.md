# Reproducible finite-window OPE merge

Python 3.11+, numpy and pandas. No pickle is read. Run from any directory:

```powershell
python merge_analyze.py --inputs ../inputs --cg ../review_norm/cg_factors.json --out ../tables
python verify_outputs.py ../tables
python test_merge.py
```

Paths are command-line inputs; use absolute paths when launching outside this folder.

`per_N_rows.csv` retains every source measurement with raw matrix row ID, exact
KK row IDs, labels, match candidates, matrix pieces, CG reason and coverage.
`per_N_selected.csv` selects SO4 sectors in the documented order, retaining all
alternatives in the former file. `routes.csv` retains every insertion route and
insufficient-size fit. `final.csv` uses phi, T, S priority. Fits never fall back to
another window; each fit records its actual sizes. Missing alternate routes give
blank route differences and combined errors. Quadratic fit sensitivity and the
unvalidated odd-rank T pairing-sign sensitivity are separate columns.

Unprefixed errors (`err_main`, `route_diff`, `err_with_route`) use lambda_3j units.
Both routes and final tables include `lambda_iso_*` and `lambda_trace_*` error
columns, scaled to the canonical output orientation, including quadratic
sensitivity and per-N coefficients. Unsupported trace normalizations remain
blank. Route differences fit each route on their common N6–11 sizes, requiring
at least four common sizes; common-size intercepts and actual sizes are saved.

`operator_catalog.csv` preserves every threshold-0.25 parity row. Integer state
IDs are the exact `(N,sA,sB,L,C2,mode)` projection labels; direct labels must also
agree in Delta to 1e-7. Half-sector raw states only get energy-neighbour candidate
hypotheses, with ambiguity and cross-sector flags. No three-decimal deduplication
is used. Parity-aware energy ranks across sizes are candidate trajectories, not
wavefunction tracking or primary certification.

`expected_channels.csv` explicitly enumerates nonvacuum source scalar candidates
with Delta<=5, target candidates with L<=4 and Delta<=6.6, and a phi/S/T insertion,
using reviewed CG tensor products. It distinguishes selected-forbidden products,
unresolved tensor multiplicities, unsupported components, missing files and
missing eligible matrix elements. `missing_channels.csv` combines this with the
observed union over sizes. `unresolved_measurements.csv` exposes every unusable
raw component row, including unmapped C2 and multiplicity cases.

The default singlet insertion is explicitly `S_even=(S+PH(S))/2`. Exact integer
KK parity eigenstates give `ME_even=(1+P_X*P_Z)*ME_raw/2`; all raw values and raw
normalized diagnostics survive. Opposite-parity projected values are constructive
zeros of this defined operator and are labelled as such, never as raw numerical
zeros. Unknown or ambiguous parity cannot produce a projected coefficient. The
local 16-state Fock proof is hashed in the summary. `--legacy-singlet` provides the
unprojected operator as a separate diagnostic run. The input
CG `irrep_multiplicity_unresolved` status likewise never produces a scalar lambda.
Odd-rank T retains the historical relative minus sign, validated by the hashed
SO5 cross-sector covariance audit; the alternative plus remains a diagnostic.
Absent a passing audit, an unvalidated sign flag remains. Exact integer phi/T
parity tests use P_X P_O P_Z=+1 without an extra orbital factor. Computed forbidden
residuals are retained; no computed number is rewritten to zero. A numerical
threshold alone only labels `numerical_near_zero`. Bose proofs use the exchange
sign of the internal invariant and identical physical operator keys, not merely
equal representations.

`quality_error_only` uses err_main; `state_flags` and `physical_reliability` are
independent. The final quality suffix prevents a high-mixing state being presented
as unqualified A. All entries remain candidates rather than certified primaries.
`summary.json` records input SHA256s and scope, and `verification.json` independently
replays linear fits with centered-regression formulas rather than the producer's
matrix solver.

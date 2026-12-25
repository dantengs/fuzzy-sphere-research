# Additive preservation of the historical phase-1 results

```powershell
python legacy_merge.py --root ABSOLUTE_FINAL_PROJECT_PATH
python verify_legacy_merge.py ABSOLUTE_FINAL_PROJECT_PATH
```

The add-on writes `combined_tables/` and archives byte-identical original raw and
197-route extrapolation CSVs in `legacy_inputs/`. It verifies that every existing
file in the vetted `tables/` directory remains unchanged.

`combined_tables/final.csv` keeps every current default and appends only historical
physical channel keys absent from that default. All historical routes and sizes
remain visible in `legacy_routes.csv` and `legacy_per_N.csv`, including shared
channels. `routes_by_protocol.csv` retains all current and historical insertion
alternatives. `protocol_comparison.csv` is diagnostic; its differences never enter
the current fits or errors.

Historical coefficients use the trace convention. The exact source decimal
literal and archived file SHA/row ID are retained. Conversion uses the reviewed
canonical `trace_K`: `lambda_3j=lambda_trace*trace_K`, followed by division by
`sqrt(dim C)` for canonical iso. Main/window/quadratic and route errors use the
current definitions, with explicit normalization-specific error columns. The old
reported trace intercept/error remain separate audit fields.

The historical source profile includes a wider saved scalar window and a different
source-tail policy. Cached N10 additions have their own per-point profile and
provenance. The augmented historical fit explicitly records those profiles;
`original_only_*` columns retain the fit before the cached additions. Historical
points never fill a current-protocol fit silently.

N11 mode IDs and dimensions anchor the parity-aware channel names. At every other
size, the original actual dimension, mode, and parity-aware operator key are checked
against the current catalogue. Missing or discrepant mappings remain historical
track hypotheses. Their formal fits survive; physical intercept fields remain
blank. No exact zero or parity projection is inferred from an N11 name.

The combined missing ledger annotates current-protocol gaps with known historical
values and identity certainty. It also exposes every missing historical size as a
profile-specific gap. `not_present_in_original_legacy_series` does not assert that
the finite-size state is physically absent and never supplies a zero.

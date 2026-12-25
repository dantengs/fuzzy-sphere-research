# Independent synthetic audit across both submission snapshots

## Independent review

**All four manufactured receipts pass integrity verification.** I found several publication validation gaps and one concrete failure path in the current small-control publisher. I found no evidence of deliberate numerical manipulation in the reviewed sources.

### 1. Synthetic artifact verification

I independently recomputed SHA-256 from the original file bytes.

| Snapshot | Synthetic folder | Receipt | PDF, PNG, points |
|---|---|---|---|
| `e5cb6785` | `syntheticblock1` | PASS | 3/3 PASS |
| `e5cb6785` | `syntheticcontrol1` | PASS | 3/3 PASS |
| `c613f7ee` | `syntheticblock2` | PASS | 3/3 PASS |
| `c613f7ee` | `syntheticcontrol2` | PASS | 3/3 PASS |

**Block receipt SHA-256**
```text
5c2d4f43104880ba7be4cd99430a68d34cd4d27c1c8725321046c995e0f21572
```

**Control receipt SHA-256**
```text
94731a43029d64d040bc7baeaba561c320ab8f85b5e3519a9072c446703c03f4
```

Corresponding files across both snapshots are byte-identical. All receipt contents agree with `synthetic.json`.

I also independently reconstructed the manufactured plotting data and checked the rendered artifacts.

| Check per snapshot | Block | Control |
|---|---:|---:|
| Series | 10 | 14 |
| Correct plotted coordinates | 81/81 | 55/55 |
| Correct omissions | 29/29 | 15/15 |
| PDF marker positions | 81/81 | 55/55 |
| PNG marker-color locations | 81/81 | 55/55 |

The manufactured plots accurately represent their supplied fixtures.

### 2. Actionable programming defects

**P1 — Missing reference probes can abort the entire publication.**

Current publisher, lines 166–173 (`publish_control.py#L166`) accesses `ref["probes"][k]` whenever a T index exists. However, independent.py, lines 247–255 (`independent.py#L247`) creates probes only when an accepted S state exists.

A flagged reference with an accepted T and no accepted S therefore produces a `KeyError`. The entire publication stops.

**Fix:** Explicitly handle absent reference probes, preserve the flagged row and export missing weights.

**P2 — Drift assessment can discard genuine convergence evidence.**

assess.py, lines 42–56 (`assess.py#L42`) compares only the final two scheduled records. If the final record adds no symmetry-resolved rank, it clears the drift measurement without searching backwards for the last two genuine expansions.

This can incorrectly flag an unclosed calculation or lose a valid diagnostic.

**Fix:** Select the last two genuine expansions with sufficient roots before computing drift.

**P2 — Publication validation accepts inconsistent records.**

publish_control.py, lines 52–111 (`publish_control.py#L52`) has two independently identifiable gaps.

- Changing only `trial_paths["J"][1]["actual"]` can leave the depth-two comparison marked consistent while contradicting `depths.csv`.
- Replacing both `crosscheck["DS_J"]["trial"]` and `reference` with the same unrelated number passes their comparison. The publisher never binds that trial value to the final reported ratio.

Upstream authenticated audit records reduce the practical risk. The publication validator still lacks these consistency checks.

**P3 — Markdown omits closure diagnostics.**

publish_control.py, lines 183–202 (`publish_control.py#L183`) extracts both closure residuals and drops them from the displayed table, although the explanatory text promises closure information. The CSV retains them.

### 3. Synthetic coverage gaps

The current test_publication.py provides useful basic coverage, with important limitations.

| Gap | Consequence |
|---|---|
| Rejection counts `26` and `8` are hardcoded | Receipts cannot independently establish how many rejection tests executed. |
| Every control depth from 2 onward has identical values | Swapping Final, 8, 4 and 2 would escape detection. |
| Control CSV contents are never independently decoded | Incorrect column assignments can pass. |
| Synthetic controls omit real reference structures and quadrupole fields | The new `quadrupoles.csv` publisher receives no synthetic coverage. |
| Markdown tests only check length | Incorrect values, omitted diagnostics and misleading descriptions can pass. |
| No manufactured archive-publication test | Source binding, archive assembly and authenticated release remain untested by these four receipts. |

The most valuable additions would be distinct depth-dependent values, sector-specific termination depths, missing-reference fixtures, and independent cell-by-cell verification of all five control CSVs.

### 4. Cheating risks and provenance

artifacts.py (`artifacts.py#L52`) contains meaningful safeguards. It checks source bytes against the current Git version, refuses existing destinations, hashes individual files, and verifies archive contents against the original bytes.

Three limitations remain.

- **Snapshot attribution.** Manufactured receipts contain neither source hashes nor commit identifiers. The association with the two snapshots exists in `synthetic.json`. Identical files could be copied between folders without changing any receipt.
- **Semantic integrity.** Plot-coordinate checks establish agreement with supplied plotting data. Incorrect upstream series selection can still produce internally consistent figures.
- **Release independence.** Hashes establish integrity relative to the trusted records. They cannot independently establish reviewer independence or exclude coordinated replacement of all trust records.

I found no explicit hardcoded physical answers, target-directed root selection, reference-root substitution or suppression of flagged rows in the reviewed publication logic.

### 5. Current quadrupole implementation

The working branch changed during review. I rechecked the relevant sources at clean current commit `08eeace2d532`.

The earlier pairing-only T probe issue has been addressed in the current sources. They now distinguish the full energy quadrupole, pairing quadrupole and density contribution. All three control-stage check lists agree with the current audit code.

The new quadrupole publication path still requires synthetic coverage.

### Conclusion

**Accept the four manufactured artifacts as internally consistent. Require additional validation before treating these tests as comprehensive quantitative-publication certification.**

I used no Git history, read no real numerical outputs, and made no edits. Python execution was unavailable because the sandbox provisioning service failed, so source-level mutation cases were established by static inspection. Hash verification, manufactured-coordinate reconstruction and rendered-marker checks were independently executed in memory.

These two series are manufactured tests only. A separate post-fix suite covers the improved-vacuum quadrupoles, distinct-depth drift and inconsistent summaries. The schedules and the immutable previous test evidence are retained.

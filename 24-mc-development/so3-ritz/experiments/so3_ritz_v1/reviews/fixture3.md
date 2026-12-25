# Independent checks of chart tests and preliminary dimension interface

**1. Synthetic publication tests — PASS.**

- All three source SHA-256 hashes and six PNG/PDF hashes match `fixture3.json`.
- Independently reconstructed all 210 marker positions across the three fixtures. PNG deviations were below 1.4 pixels, and PDF deviations below \(2\times10^{-7}\) points.
- Flat legend placement is clear. Coincident circles and hollow squares remain distinguishable. Missing positions have the correct crosses and no spurious measurements.
- All three manufactured tamper cases would be rejected.

One improvement remains. `verify_s.py:197–204` checks PDF structure only. Add independent vector-coordinate verification to the permanent audit.

**2. Dimension postprocessing — mathematical PASS, conditional prelaunch approval.**

The same-depth vacuum subtraction, three dimension estimators, both scale ratios, strict rank cutoff, rationalized quadratic roots, 80-digit arithmetic and acceptance tolerance agree with `dimensions.md`. I found no target injection, fitted corrections, cross-size substitution or outcome-dependent selection.

Three items require attention before publication.

| Priority | Finding | Action |
|---|---|---|
| High | `dimensions.py:105–108` recomputes solver data and never invokes the independent verifier. | Use authenticated full-channel documents for the frozen campaign and require `check_dimensions` before release. |
| Medium | `verify_dimensions.py:26–51` accepts internally consistent but unauthenticated moments, including fabricated null seeds. | Bind verification to authenticated raw inputs and upstream audit evidence. |
| Medium | The CSV lacks explicit units and the required scalar-bound interpretation. | Document energy columns in \(V_0\), dimensionless columns, and the implications of \(S_2\ge2\sigma_H(A)\). |

The standalone CLI supports distinct integer orbital counts \(N\ge2\), subject to computational resources. The independent verifier deliberately restricts acceptance to the 19 preregistered sizes. Arbitrary-size CLI output therefore lacks equivalent independent certification.

**Scope:** Read-only review. I relied on dispatcher-verified branch provenance because Git access was restricted. No project code, solver, physical tests or network operations were executed. No physical data were inspected. Real-data verification remains outstanding.

## Changes after review

The presentation code now reads authenticated full documents. Verification includes all three seed norms, a fixed campaign mode, and a separate arbitrary-size check for fresh standalone output. Units and the scalar variance limitation are part of the user documentation. The original three manufactured charts remain unchanged.

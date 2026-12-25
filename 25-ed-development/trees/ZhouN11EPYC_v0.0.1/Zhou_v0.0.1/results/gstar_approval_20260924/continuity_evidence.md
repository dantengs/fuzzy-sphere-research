# N=11 SO(5) tuned-coupling continuity decision

Frozen source: `Zhou_v0.0.3-freeze`, commit
`541543104f00677adcaebbd1adfd61806df92130`. The validated affine scan
source SHA-256 is `502f3144ae48f393e72f7afdf48a29a26433b03ebed0f6e83de26cb6e7f0f6eb`.
Both points below used one `prepare_scan` instance in cluster-example Job 2944,
with a fresh per-point cache. No vectors were transferred across the
direct-runner and affine-scan bases: Job 2943 detected that basis mismatch
and stopped before evaluating a new point.

Seed scan: `/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/g-seed-n11.toml`,
SHA-256 `17e37c3d5dd9b697829377a2906f37da477410649544a9d7307e7febc417a19a`.
The original measured signs bracketed the root:
`F(0.9437)=+0.007810499672650462` and
`F(0.98)=-0.0011090337895547364`. Ground, current, and stress target
overlaps in the seed scan exceeded 0.99988 at each successive g step.

Same-process continuity scan:
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/g-overlap-n11.toml`,
SHA-256 `ad15d084392f8de53fbdc3a6e707fc18d0242dc59e850e43b726e1d47f59d97f`.
Its format version 3 source fingerprint is
`4c6f2185c330c7b2034cdec410dec257c8bbca86260f68f132ed300382ac0f20`,
matching its `g_overlap_points` manifest. Job 2944 completed with exit 0,
zero restored and two new points.

| g | F(g) | E0 | EJ | ET | returned k (ground,J,T) | minimum terminal gap | maximum target rH | maximum target rC | maximum all-window rC | minimum previous overlap |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|
| 0.98 | -0.001109033789557401 | 13.767983138996254 | 16.967141628277719 | 18.564946885487071 | 16,18,17 | 0.0599192224 | 4.47587118e-15 | 8.77685796e-14 | 5.55560415e-10 | reference |
| 0.9753477137817606 | +0.0000024146759107779303 | 13.907015245143048 | 17.094447525264336 | 18.688167513632951 | 16,18,17 | 0.0604330683 | 5.25247593e-15 | 1.61072364e-13 | 3.09087368e-10 | 0.999998938 |

The independently recomputed `g=0.98` F differs from the seed scan by
`2.66e-15`; its anchor energies agree to about `1e-14`. Every returned
window has actual k at least the requested 16 states and a terminal gap
above its numerical closure threshold. All selected target Casimir values
are within `1e-5` of `(0,3,0)`, target H/C2 residuals are below `1e-6`,
and the maximum terminal H residual at the new point was
`3.89212049e-11`. The three target overlaps were all at least
`0.999998938` with the immediately preceding reference point; no low
overlap warning or target-label switch occurred.

**Decision:** the evaluated `g*=0.9753477137817606` passes the paper
stress condition with `|F|=2.4146759107779303e-6 < 1e-4` and passes
the same-affine-basis target continuity check. It is approved for a
checkpointed N=11 18-block EPYC calculation. The three-anchor scan alone
does not prove global ground-state ordering or physical completeness of
other SO(5) channels. The full-spectrum run must check all 18 block
dimensions, actual returned states, Casimir/H residuals, energy windows,
and the global minimum before making those claims.

Point cache SHA-256 receipts:

- `g=0.98`: `df90618fbcbb22d2ae5238ecc6c3f3d66ee3bbee78abf715adfe37fd8db8de28`
- `g*`: `5a78ee7aca080e24dd1d0c839e118d016522ad67e0b29d4a0a9e0af4826d3d94`

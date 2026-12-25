# DQCP finite-window full-spectrum KK batch v1

State version: `dqcp-full-spectrum-kk-20260905-v1`.

This batch uses “full spectrum” only for the complete saved, symmetry-resolved
window `Delta <= 5.5`.  It is not a claim about the infinite spectrum.  Every
source channel with exact SO(5) representation, particle-hole parity `+` or
`-`, and spin 0--4 is covered; rank-one K targets include spin 5 for spin-4
sources.  Saved spin above 4 remains in the disposition ledger as
`no_lambda19_root_spin_gt4`.  Bootstrap comparison is a later `P=+` filter and
does not select labels or the production plan.  No six-flavour O(5) or
Lambda23 input is admitted.

## Locally established plan sizes

| N | saved spin 0--4 levels | channels | reused channels | new channels | pair shards |
|---|---:|---:|---:|---:|---:|
| 6 | 127 | 60 | 38 | 22 | 10 |
| 7 | 108 | 58 | 34 | 24 | 10 |
| 8 | 111 | 59 | 33 | 26 | 10 |
| 9 | 157 | 62 | 0 | 62 | 10 |
| 10 | 151 | 61 | 0 | 61 | 10 |

The N6--8 reuse snapshot contains the canonical 171 classified rows and the
validated 105 channel outputs.  New production therefore covers exactly the
72 missing channels, not those 105 channels again.  Every selected channel
uses the strict intersection of the full raw membership of all of its physical
multiplets; each multiplet has exactly one row in the chosen source sector.
N9 has 691 physical
multiplets over its full normalized table.  The N10 lossless table has 703
physical multiplets under the fixed same-parity `|dE|<2e-7`,
`|dL2|,|dC2|<8e-4` rule; 151 lie in the production spin/window scope.
The bundled N9 validation/manifest snapshot traces to remote manifest SHA-256
`43bc969f6e53deef31eec2643d11fc29815c360e87c8429ed317aa01fa49d09d`;
the N10 validated source manifest was
`5ce72d61d73cf608dd48e3f140c7a328eac38f0b4019efd5c0a42114c9b8ee92`.
The lossless N10 CSV itself is independently pinned as
`da0e11b45879a4a1ec679c495fc6ee69abbae9fdbd6be7c73eab249bad1ad6de`.

N5 is not in the first submission because no comprehensive normalized
full-spectrum snapshot is available. Its local Slurm sketch is explicitly
excluded from the deployment allowlist; only the synthetic contract smoke is
active. A real N5 plan must first pass the same input and coverage contracts.
The first production submission has 48 AMD array tasks (N6--9 ten
pair shards each and eight N10 light pairs) plus two sequential Intel tasks for
N10 pairs `(5,6)` and `(15,16)`, for 50 compute tasks total.

## Resource and failure policy

N6, N7, and N8 use respectively 16, 48, and 192 GiB with 64 physical CPUs and
without exclusive-node allocation, allowing safe co-location while retaining
48 FuzzifiED/OpenMP threads. N9 uses 320 GiB/256 CPUs: pair `(1,2)` is a serial
pilot and the remaining nine pairs are `afterok` gated on it. N10 light pairs
use 360 GiB/256 CPUs. All AMD work runs on the four eligible nodes with SMT
disabled and node `example-node-384-4` excluded; Julia and BLAS use one thread.
The two largest N10 pairs are `(5,6)=43,565,189` and
`(15,16)=43,549,313` combined basis states.  They use one 96-physical-core Intel
node, 450 GiB, and run sequentially, with `(5,6)` as the pilot.  All templates
use the `7day` partition because `normal` has a one-day maximum.

Every run has a unique root below
`/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v1`.
Inputs, generators, plans, caches, and sources are hash-bound. The cache index
is built before the N10 plan. A validated cache is reused only when it contains
at least 72 states and closes the requested energy window; the currently known
50-state zero caches are therefore audited as insufficient, not silently used.
An immutable 72-state extension is generated in the new shard root. Each new
channel reports separate threshold sensitivity and same-cache nested 50/72
eigensolver-window sensitivity, while the canonical N6/N7 s48-sensitive records
`n6_level_0111` and `n7_level_0091` are preserved exactly. Signed/complex KK
transformation coefficients and their unitary Gram check are durable outputs.
Missing/duplicate plan
members, open energy closure, non-Hermitian or negative K2, bad threshold
counts, state residual/norm failure, or any hash mismatch aborts publication.
Merge, independent merge validation, and postprocessing are `afterok` gated.
Postprocessing joins Lambda19 only by exact `(representation, spin)`, never
assigns an identity, preserves multi-root/unavailable outcomes, and publishes
both the filtered 43 roots and all 57 raw roots including the 14 exclusions.

## Deployment and submission

From the local `dqcp_reproduction` directory, deploy the files named by the
manifest builder into the existing remote `project` tree.  Then, on ResearchCluster:

```bash
cd /scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project
python3 dqcp_analysis/build_dqcp_full_kk_deployment_manifest_20260905_v1.py \
  --project-dir="$PWD" \
  --out=dqcp_analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v1.sha256
bash dqcp_analysis/prepare_dqcp_full_kk_plans_20260905_v1.sh
bash dqcp_analysis/clusterseu_20260905_submit_dqcp_full_kk_v1.sh --mode=test-only
bash dqcp_analysis/clusterseu_20260905_submit_dqcp_full_kk_v1.sh \
  --mode=submit-all --ack=I_APPROVE_DQCP_FULL_SPECTRUM_KK_20260905_V1
```

The submitter is the only script containing `sbatch`; neither preparation nor
test-only mode submits work.  Existing scalar job93/job120 roots and every
historical result/cache remain unchanged.

# Independent review — N12 mainchain blind spectrum, 2026-10-28

Status: **PASS_WITH_SCOPE_LIMITATIONS**. 54/54 checks passed.

The reviewed result is an integer **spectrum-only** analysis. It must not be described as completed mainchain blind OPE. The independent checker did not import pipeline functions or read unblind/published numerical tables.

## Independent findings

- Frozen core matches 20 earlier source files byte for byte; adapter prefix differs only in frozen input roots. Seven shadow spectrum/normalization CSV files match accepted old outputs byte for byte.
- Both manifests were checked against actual config, code, every input and every output SHA. Only run_id and the two intended raw-threshold fields differ between configurations.
- Kappa pool remains N6–10; histogram and threshold 0.04216965034285822 are identical to the accepted shadow regression.
- New mainchain has 12 source blocks and 30 edges; 1072 parity rows in 24 windows and 411 production parity-KK rows. Energy/C2/X/order and source/target column identities passed the checks recorded in JSON.
- Normalization: E0=14.2499228934344, alpha=0.636311490407791; current Delta=2, stress Delta=2.99999599694. Singlet descendant spacing is 1.06629588485, retaining finite-N deviation rather than forcing it to one.
- Every raw row was reclassified from weights, guard and block membership independently. Every physical-copy aggregate and selected representative was checked. Zero unguarded rows were promoted to primary.

### Raw threshold 0.9

N12: 264 copy rows / 264 physical rows; physical classes: `{"descendant": 160, "primary": 55, "mixed_primary_descendant": 40, "nonprimary_partial_family_coverage": 6, "nonprimary_no_family_coverage": 3}`.

Unknown physical rows: 0; copy-inconsistent physical rows: 0. Descendant rows with total-span weight passing but strongest single parent below the gate: 62.

### Raw threshold 0.85

N12: 264 copy rows / 264 physical rows; physical classes: `{"descendant": 167, "primary": 59, "mixed_primary_descendant": 31, "nonprimary_partial_family_coverage": 4, "nonprimary_no_family_coverage": 3}`.

Unknown physical rows: 0; copy-inconsistent physical rows: 0. Descendant rows with total-span weight passing but strongest single parent below the gate: 55.

There are 11 N12 physical-class changes between the two gates. The old count of 18 unknowns was not reused. The (0,0), L3, C2=14 source indices [37, 44] have zero guarded membership and remain excluded from primary certification.

## Scope and interpretation limits

- No new-mainchain fullQ, blind OPE remains unavailable.
- Source windows cover only three integer subgroup blocks at L0-3; L4 is target-only.
- All three L4 guard targets have no rows in parity.csv; they are only K/P-norm targets, not classification source windows. No L4 primary/parity classification is certified.
- Parity binding checks metadata, energies, C2, X, order and mainchain receipts; parity table has no independent eigenvector-column hash, so this is not an eigenvector-level fresh parity recomputation.
- Some reused target checkpoint-container hashes differ from block eig checkpoint hashes; identical ordered column hashes, energies and C2 support their gauge equivalence.
- Total descendant weight certifies membership of the aggregate descendant span; the strongest single parent may be below the raw gate.
- Physical-copy class aggregation retains a priority-selected complete row and explicit class inconsistencies; it does not mean all copies independently agree.
- Production KK projected-state count 411 uses producer criterion and is not the blind-primary mode count.
- No remote writes, new cluster jobs or raw eigenvector reads performed in this review.

## Pending fullQ job — static review only

3 integer sectors, scalar sources Delta<=5, target ranks 0..3 Delta<=6.6, production KK threshold 0.25, complete coefficients without tail clipping.

- No obvious wrong run/parity/output identity in static inspection; frozen script matches accepted old driver byte for byte.
- Full Q contraction will read existing large eigenvector windows and do new operator contractions; it is not the small read-only streaming exporter.
- 350G allocation is above the supplied old-shadow 97GiB measured peak, but this review does not guarantee new peak or runtime.
- Wrapper locks its own launch path and refuses an existing N12 output directory; it does not detect arbitrary writers bypassing that lock.
- COMMIT value is checked; source tree digest is recorded by the driver. No independent expected source-tree digest is enforced by this wrapper.
- After authorization, confirm no same-output live task before launch, verify exact source-tree/input identities, then audit output manifest and projection/parity/Q basis hashes before connecting blind OPE.

The machine-readable detail is `independent_review.json`; the self-contained checker is `independent_review.py`.

# Ising finite-time G/K benchmark · post-lock release

**Frozen decision — INCONCLUSIVE. No enlargement.** The jobs and one audit invocation completed successfully. The audit saved all descriptive comparisons before its certification step rejected the multiplicity schema. No scientific rerun, second audit, patched verdict or threshold adjustment occurred.

## Why the decision stopped

ED reference.py 153–167 initializes multiplicities for every angular momentum and parity, including the empty L1+ sector. ED returned L0+ = 2, L0− = 1, L1+ = 0, L1− = 3. These account for the declared six states. The frozen audit's evidence.py 159 demands exact serialized equality to a mapping with only the three nonempty labels. It raised ValueError in check_ed. The ED worker reported no internal failures. This is a producer/validator mismatch missed in independent review. The complete exception is in audit.json under error. Empty L1+ contributes no additional root.

The residual-name, nonnegativity, tolerance and empty failure-list checks preceded the exception. Subsequent dimension, H0, matrix-exponential and sector rechecks in evidence.py 160–180 and final aggregate gates in audit.py 179–188 were not completed. No substitute acceptance is assigned. The engineering criterion for expansion remains unmet.

## All measured roots

Absolute Hamiltonian units. Ordinals and grid indices are zero-based within the frozen order. Delta is MC minus full ED. MC is uncorrected. SE is the joint block jackknife marginal standard error. Bias is the jackknife estimate, and stream SE is the spread of independent stream estimates divided by the square root of stream count. Neither is an extra additive error. The primary grid is 3.

| Grid | β | Δτ | Sector | Ord. | MC | SE | Full ED | Delta | Bias | Stream SE |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.02 | 0.005 | L0+ | 0 | -5.397358986 | 0.001160219 | -5.398624852 | +0.001265866 | -3.548e-07 | 0.000846172 |
| 0 | 0.02 | 0.005 | L0+ | 1 | 7.398009518 | 0.000999598 | 7.398624852 | -0.000615334 | +3.167e-07 | 0.000905936 |
| 0 | 0.02 | 0.005 | L0- | 0 | -0.000086555 | 0.000121330 | 0.000000000 | -0.000086555 | +3.294e-08 | 8.01785e-05 |
| 0 | 0.02 | 0.005 | L1- | 0 | 9.499249788 | 0.000662264 | 9.500000000 | -0.000750212 | +6.216e-08 | 0.000732727 |
| 1 | 0.02 | 0.0025 | L0+ | 0 | -5.400475953 | 0.001181368 | -5.398624852 | -0.001851101 | -3.727e-07 | 0.00134458 |
| 1 | 0.02 | 0.0025 | L0+ | 1 | 7.398510032 | 0.001066532 | 7.398624852 | -0.000114821 | +3.331e-07 | 0.00158509 |
| 1 | 0.02 | 0.0025 | L0- | 0 | -0.000016387 | 0.000133033 | 0.000000000 | -0.000016387 | +3.735e-08 | 0.000179343 |
| 1 | 0.02 | 0.0025 | L1- | 0 | 9.501335459 | 0.000663270 | 9.500000000 | +0.001335459 | +4.273e-08 | 0.000756736 |
| 2 | 0.04 | 0.005 | L0+ | 0 | -5.397901165 | 0.002179850 | -5.398624852 | +0.000723687 | -1.371e-06 | 0.00153517 |
| 2 | 0.04 | 0.005 | L0+ | 1 | 7.399204073 | 0.002396802 | 7.398624852 | +0.000579221 | +1.514e-06 | 0.00185248 |
| 2 | 0.04 | 0.005 | L0- | 0 | 0.000156032 | 0.000538573 | 0.000000000 | +0.000156032 | +2.768e-07 | 0.000464439 |
| 2 | 0.04 | 0.005 | L1- | 0 | 9.499810739 | 0.001680659 | 9.500000000 | -0.000189261 | +2.942e-07 | 0.00134268 |
| 3 | 0.04 | 0.0025 | L0+ | 0 | -5.398942582 | 0.002354351 | -5.398624852 | -0.000317730 | -1.540e-06 | 0.00252479 |
| 3 | 0.04 | 0.0025 | L0+ | 1 | 7.400425226 | 0.002450350 | 7.398624852 | +0.001800373 | +1.736e-06 | 0.00241216 |
| 3 | 0.04 | 0.0025 | L0- | 0 | 0.000432604 | 0.000545792 | 0.000000000 | +0.000432604 | +3.404e-07 | 0.000458031 |
| 3 | 0.04 | 0.0025 | L1- | 0 | 9.499961845 | 0.001675788 | 9.500000000 | -0.000038155 | +2.349e-07 | 0.00142153 |

Each grid has four direct M=0 roots. In each grid the L1− M=0 estimate also supplies the M=−1 and M=+1 energies by rotational symmetry. They share that estimate and its uncertainty exactly. They were never sampled separately. The remaining three states have L=0. No missing, extra, reduced, unstable or unresolved direct root was recorded. ED checked magnetic partners internally and exported one energy representative per multiplet.

All 16 local root records have precision and passed set true. All 12 prescribed differences passed, including both step halvings and the fine-step beta change. The largest absolute full-ED deviation is 0.00185110114 on grid 1, L0+ ordinal 0. The primary maximum is 0.00180037326 on L0+ ordinal 1. These are descriptive comparisons. The reported errors are statistical, without a simultaneous coverage guarantee. The fixed absolute discrepancy allowance is not a bound on step bias.

## Propagation and phase

| Grid | Matrix | Max absolute delta | Max SE | Anti-Hermitian difference norm | Imaginary norm |
|---:|:---|---:|---:|---:|---:|
| 0 | G | 0.0014896206 | 0.00083789108 | 0.0049435284 | 0.0024715998 |
| 0 | K | 0.0069457645 | 0.003350631 | 0.031984347 | 0.015963239 |
| 1 | G | 0.00081482909 | 0.00085301111 | 0.0036278583 | 0.0018131479 |
| 1 | K | 0.0051152913 | 0.0034657568 | 0.015506045 | 0.0067391479 |
| 2 | G | 0.00074067272 | 0.0013359061 | 0.0061773521 | 0.0030922965 |
| 2 | K | 0.0051840875 | 0.0061344455 | 0.045539604 | 0.019314544 |
| 3 | G | 0.0012703905 | 0.001387924 | 0.0051279971 | 0.0025698767 |
| 3 | K | 0.0037209963 | 0.0066162642 | 0.028827144 | 0.017799409 |

All eight recorded matrix checks passed across 128 entries, including cross-sector entries. Each compares real symmetrized MC means to absolutely normalized continuous ED boundary matrices. Ordered columns are the two equal X-spinor determinants followed by the normalized mixed sum and difference. Anti-Hermitian difference means the Frobenius norm of the raw mean minus its adjoint, before symmetrization.

The four diagonal phase ratios by grid and boundary are

- Grid 0 — 0.85807747, 0.85807661, 0.85804722, 0.85809564
- Grid 1 — 0.85825042, 0.85824617, 0.85821791, 0.85827960
- Grid 2 — 0.73759586, 0.73755853, 0.73740487, 0.73741503
- Grid 3 — 0.73718485, 0.73714283, 0.73704947, 0.73716168

All reported denominators are positive and ratios exceed the planned floor. These ratios diagnose phase cancellation and do not prove configuration positivity. The largest central MC pencil residual is about 3.21e−15. ED's largest recorded residual is the exponential check, about 8.89e−15. The generalized eigenvalues in complete invariant sectors can be unchanged under an invertible change of propagated columns. Matrix agreement tests the finite-time amplitudes more directly, within the frozen tolerances. Neither this check nor the level differences establish the convergence order or control a larger truncated subspace. These absolute finite-system energies do not establish criticality, a CFT spectrum or scaling dimensions.

## Attempts, resources and custody

- Preflight 32016 completed. ED 32017 ran for 1 s and MC 32018 for 16 min 7 s. Audit 32025 ran for 5 s. All three production/analysis jobs completed with exit 0:0, no requeue or restart, on epyc7j13-256-0. Each requested one CPU per task. Slurm allocated two CPU units per node. Memory requests were 2 GiB ED, 4 GiB MC and 2 GiB audit. Limits were 1 h, 12 h and 1 h respectively. Audit process wall time was 4.515 s, CPU 2.329 s and peak RSS 95,880 KiB. The accounting query returned no rows. Worker CPU and RSS are not exposed in the reviewed key-free validation summaries. No estimate replaces them.
- Each grid used eight streams of 64 blocks with 512 independent half-pairs per block. Every grid replayed identically against its locked prediction with 512 verified blocks. No absent, invalid, quarantined, unexpected, receipt-only or failed items appeared in either role inventory. Each role had three receipt events with no validation issues. All central and replicate spectra remain in audit.json.
- ED live capture failed after Slurm purged the record. The separately registered archived scheduler observation was used by capture v2. Its two copies are the same observation. MC used live capture v1. The failed capture is retained and did not rerun ED. Both role archives and the encrypted audit remain in protected custody. The release includes the original lossless plaintext audit and registration evidence, without keys.
- CUSTODY_SCOPE.md governs the shared researcher account. Clean authors, distinct role snapshots, paths and keys, and no cross-reading provide procedural blinding only. The coordinator supplied that infrastructure clarification. No same-UID owner protection is claimed. Both locks and an independent audit preceded unblinding. Release is restricted to the requesting user and workspace.

## Evidence index

- Original audit (`audit.json`) retains the full attestation, diagnostics, failures, coverage, locked and replayed predictions, every deletion and stream result and all comparisons. Export receipt (`export.json`) binds its digest to the encrypted audit and release record.
- Levels (`levels.csv`) gives every direct root with all three references and signed differences. States (`states.csv`) expands the magnetic multiplicity with explicit provenance. Changes (`changes.csv`) reports the first grid minus the second.
- Matrix errors (`matrix-errors.csv`) gives every entry and SE. Diagnostics (`diagnostics.json`) includes the full deterministic H0, projected and finite targets, ED residuals, metric spectra, condition numbers, phase denominators and joint covariances. Root covariance uses the supplied axes. Matrix covariance uses G then K in row-major order. Raw complex blocks remain sealed in the archived inputs and are not in the exported audit.
- Custody records include the frozen plan, contract, pins, scheduler records, review basis, validation outcomes and failed capture record. SHA256SUMS covers every other release file.

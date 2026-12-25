# N3 ED failure.box.partial confirmation

Producer ea88ad40d3b5fd9d39731e47d50eb6eb7afe2877.
No contract revision or discrepancy identified. The producer emits
partial as an object. The entry partial[failed] is optional. It can
occur only for spectra, projected, finite_0 or finite_1. In particular
partial[finite_i] takes beta only from completed[finite_i_matrices].beta
of the same attempt and index.

## Failure evidence for this producer

This describes the existing partial field in failure.box. The common
contract and normal boxes are unchanged. Every failure is ineligible,
including failure after all scientific stages. Never resume, replace,
merge attempts or promote recovered data to a successful result.

Authenticate with the unique ED attempt key and verify the independent
lock binding attempt path, source pin, contract digest, environment,
supervisor status and artifact hashes. These identities are external to
the arrays. Without that binding, quarantine the evidence. Reject duplicate
JSON keys, nonfinite numbers, booleans used as numbers and invalid shapes.
Require eligible=false, a known failed stage, its exact unattempted suffix,
the completed science prefix strictly before failed, and sealed equal to
the successful write prefix in contract order. Check shared fields against
completed sections and authenticated normal boxes where present. A file
may exist without a successful seal. Preserve discrepancies privately.

The partial object is empty or contains only the failed stage. Its value
is the last successfully serialized snapshot for that stage. No partial
stage may also be completed. Use label order L0+, L1+, L2+, L0-, L1-, L2-
with representative widths 2,1,1,2,1,1. Prefixes below refer to sets of
keys in that order, independent of JSON member order.

* spectra contains exactly blocks and multiplicities. Visit each label
  in order and within it M=0,-1,1,-2,2 in order. Keys such as L0+/M0
  and L1-/M-1 form a nonempty prefix of these 30 blocks. Values are
  ascending absolute energy arrays. Expect the label width for |M|<=L
  and an empty array otherwise. Multiplicities are nonnegative integers
  for exactly the visited labels, each the sum of its visited array
  lengths. The last count can be incomplete. Only /M0 supplies a full
  representative target. Never substitute a magnetic partner or infer
  an absent block from a count.
* projected maps a nonempty label prefix to sorted H0 sector energies.
  Its source is completed.H0 in this attempt. Validate the completed
  full spectrum and H0 before comparing corresponding labels.
* finite_0 and finite_1 correspond respectively to beta 0.02 and 0.04.
  Each contains exactly metric and roots maps. Require the matching
  completed finite_i_matrices with exactly beta,G,K at that time and
  both real 8 by 8 matrices. No beta is inferred from a different time.
  Metric labels form a nonempty prefix. Root labels cover the same
  prefix or omit only its final label. Each metric array contains all
  sorted eigenvalues. Each present roots array contains sorted retained
  energies. Absence means no snapshot of roots for that label. An empty
  array records zero retained roots. Neither permits an energy match.

For descriptive use, validate each available label independently under
the contract. Record missing and extra counts, rank loss, unresolved
groups and failed checks. Keep defective arrays as evidence. Compare
only matching complete labels by sorted ordinal with the corresponding
target and time, requiring full rank for finite roots. Never pad or
borrow values. Snapshot checks may precede the comparisons for the
latest label. Missing checks convey no assurance.

## Durability boundary

Completed and partial snapshots are volatile Python objects. At most one
unfinished cumulative snapshot and the nine science sections are held
for exception reporting. There are no restart files. A caught exception
triggers best-effort encrypted failure storage. Hard termination can
lose every unsealed section, including the latest in-memory snapshot.
There is no recovery guarantee for a write in progress.

After exclusive attempt creation the worker syncs the parent directory.
Every exclusive box write, including failure.box, flushes and fsyncs
the file, closes it and fsyncs the attempt directory before returning.
Only then can a normal seal advance. A sync error fails the attempt.
Parent sync failure leaves the new path available for best-effort error
storage but its directory entry remains uncertain. A secondary failure
is reported to the private supervisor. Retain all files as found.

These are requested Linux filesystem barriers. Actual persistence depends
on the mount and storage service. Verify directory fsync support on the
allocated filesystem in preflight. Local synthetic tests mock system
calls and do not establish crash recovery or remote durability.

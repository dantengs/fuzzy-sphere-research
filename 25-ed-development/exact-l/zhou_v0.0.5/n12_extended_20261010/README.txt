N12 extended scalar OPE and primary evidence follow-up (2026-10-10)

Submitted: OPE Job3243 and Primary Job3244. Submission acknowledgements were
PENDING/Priority and PENDING/afterok:3243 respectively. No subsequent chat
polling is performed. The actual submission receipts are under receipts/.

Model: N=12, g=1.0092383457693275, U=1, source Job3101.
Remote root: /nfs/work/researcher/Zhou005_N12Extended_20261010
All old spectra/results remain read-only; no new eigensolver is planned.

The OPE job reuses the complete saved integer spectra and existing operator
matrix blocks. It computes missing L0/L1 generator columns, extends the scalar
density matrix, and measures the rank2 phi-to-singlet amplitudes. Available
raw nonvacuum targets are four scalar singlets, seven scalar SO(5) 14-plets,
and five spin2 singlets. These 16 normalized ratios include descendants and
unresolved states: they are not 16 independently certified primary OPEs.
The four scalar singlet indices are 5,12,14,20 in the original L0 payload.
Original indices, payload SHA, full target-frontier guards, projection Q,
normalization, signed conjugacy, and raw/projected distinctions are retained.

The dependent primary job reads old and new small matrices, reconstructs
lowering norms and descendant links, tests energy-step Ward relations,
reports energy mixing and generator/threshold sensitivity, and joins scalar
OPE rows by exact payload/index. The original 40-source analysis and the
full 177-state integer inventory remain distinguishable. Physical parity
and exact CFT certification remain outside the computed evidence.

Resources:
  OPE: example-node-1536-0, exclusive,96 physical CPUs,1450GiB,7 days.
  Primary: example-node-384-2,1 physical CPU,8GiB,4 hours,afterok OPE.
The primary implementation uses small matrices, so the suggested350GB is
unnecessary. It does not load large checkpoint vectors. OPE uses the same
validated comp-operator optimization and separate build/action policies.

Both jobs have process-tree CPU/RSS sampling every5s and Slurm sstat every30s.
The sstat option incompatibility from Job3101 is fixed and tested on the
actual cluster. RSS guards are1350GiB and7GiB respectively. Monitoring is
job-local only; there is no recurring chat monitor or resource-holding wait.

Required execution gates: real N6 extension and independent replay first;
N12 extension and replay next; primary consumes only verified hashed exports.
Numerical formula/subspace/export checks are separate from finite-N physical
identity confidence. Raw descendant amplitudes and numerical zeros are kept.

Submission IDs and acknowledgements are saved under receipts/ after submission.

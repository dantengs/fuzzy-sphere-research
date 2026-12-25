# Independent N=2 ED reference v3

This source candidate implements CONTRACT.md revision 1 from
23887756a62fa926eaf693953bb0ad3891b01d1e, experiments/ising_af_gk/CONTRACT.md,
SHA-256 62585602a637daeec346c02c49b21888b6c85c6760a08b30a76eec0e18afbf0d.
See MAPPING.md for the independent operator derivation and screened API
evidence. ED_RUNTIME_INTERFACE.md specifies deployment, key and process
isolation, external provenance, actual node binding and preflight gates.
The source base is aab9fc9d17fa743fa10d328251aacb8aa9907bd3.

Only formal.jl constructs the formal operators, boundary, eigensystems
and continuous projections. It requires registered FuzzifiED.jl 2.0.1.
formal.py checks the contract digest and launch settings, consumes private
Julia frames and verifies structure. sealed.py alone owns the key and
ciphertexts. The unchanged reference.py is the legacy auxiliary Python
calculation with its original baseline digest. Neither worker imports it.
Missing Julia or incomplete provenance vetoes certification.

Require independent mapping and source review, verified runtime and
artifact pins, fresh v3 identities and joint freeze. Use the same actual
allocated epyc9755 node across this campaign, including replay and audit.
No host selection is inherited from a previous campaign.

## Failure custody

Python records sanitized stage and exception categories and traceback
positions. The monitored private stderr channel may also contain raw
Julia stderr and bounded rejected-frame evidence as documented in
ED_RUNTIME_INTERFACE.md. Protect it from startup and never forward it publicly.
Only the process JSON goes to public stdout.

On execution failure, failure.box has eligible=false, failed, unattempted,
completed, checks, sealed and exception. The completed mapping holds
finite JSON snapshots of finished sections, including each time's matrices
before its pencil solve. Checks reflect the last completed checkpoint.
The sealed list identifies completed normal writes. An incomplete attempt
is always ineligible even if some normal boxes exist. Check exit status
and the entire attempt manifest. Python exceptions permit best-effort
preservation. Abrupt process loss can destroy in-memory snapshots.

There are no partial-label fields or restart files. Up to nine completed
science sections remain volatile until encrypted storage. Parent sync
after directory creation and directory sync after every file fsync and
close are mandatory. A failed sync leaves the corresponding seal
unconfirmed. Retain every file, including incomplete writes. A hard kill
or storage failure can lose all unsealed data. Verify the actual mount
during preflight. Never retry or replace an attempt. For descriptive
reconciliation prefer authenticated normal sections on conflict, preserve
contradictions, and use only the completed prefix before failed. Matrix
predecessors alone supply G and K, never roots.

## Source-only checks

Run python -B -E -s -m unittest test_sealed test_sector_contract test_formal
in this directory. Synthetic transport, shape and fault tests mock Julia,
storage and directory operations. They do not verify Julia execution,
native libraries, physical calculations or storage durability.

## Sector contract

Fermionic antisymmetry pairs the antisymmetric orbital singlet with
symmetric flavor states (++ and -- even, mixed symmetric odd). The
symmetric orbital triplet requires the antisymmetric mixed flavor state,
which is odd under X. Each representative contributes 2L+1 partners.
Thus dimension is 6 and multiplicities must be exactly
`{"L0+":2,"L0-":1,"L1+":0,"L1-":3}`, including the explicit zero.
All counts and dimension are JSON integers, excluding booleans, and
counts sum to dimension. The worker checks measured ranks without
substituting expected counts. Successful spectra, projected, metric and
roots maps use exactly L0+, L0-, L1- with lengths 2, 1, 1 respectively.
An empty array for L1+ is invalid there. Unexpected sectors and short
arrays remain private failure evidence. A nonempty failures list
precludes certification. Producer maps use unique string keys. The
independent reader must reject duplicate keys before constructing maps,
as well as unknown or missing keys.

## Encrypted UTF-8 JSON

* spectra.box contains ascending absolute M=0 energies by sector.
* matrices.box contains H0, projected sector spectra and ordered finite
  entries with beta, G, K, metric and roots. Matrices use nested real rows.
  Keep all metric eigenvalues and all computable retained roots.
* diagnostics.box contains dimension, multiplicities including partners,
  residuals and failures. The nine contract maxima use absolute Frobenius
  norms except for maximum absolute sorted spectral differences. Tolerance
  is 1e-10. Check imaginary components before extracting real matrices.
  Unmatched counts and rank failures remain sealed with the other failures.
  These deterministic residuals do not estimate sampling uncertainty.

No numerical execution or independent review is claimed in this revision.

# Independent grid ED reference r1

The only shared input is GRID_CONTRACT.md from Git commit
4985c4325bc49f421a7e999bb566cd0f75688eaa at
experiments/ising_af_grid/GRID_CONTRACT.md, SHA-256
2ebd27efe9bb72ece2b3c2335e2c5699fe579adf1942aa0cff6d8c0813bcd9e0.
ED base 28bdeac3158366ff19a42b7023328d6f0b635830 supplies the independent
transport, checks and solver framework. This directory is self-contained.
Any contract revision requires a new explicit digest and review.

## Cell binding and custody

One new attempt per (split,n,point). Before launch the custodian verifies
exact coverage of the 36 distinct tuples, one of each, and freezes the
association with ED source commit, interpreter, environment, separate
role paths, fresh keys and manifest byte hashes. No cell selection or
coupling defaults. Calibration and validation remain separate even at
identical couplings. No MC inputs, outputs or shared solver code.
Shared account researcher provides procedural isolation only.

Execution requires both single-point acceptances, independent grid source
review, joint freeze and resource and preflight checks. Use immutable,
clean Linux snapshots. Verify SHA256SUMS and the Git tree externally
before interpreter startup. Internal hashing detects drift but cannot
authenticate its own interpreter or code. Use a private clean import path.

The ED-local launch interface is

    PYTHON -B -E -s /absolute/ed/sealed.py authorized-ed NEW_ABSOLUTE_ATTEMPT_DIR ABSOLUTE_ED_MANIFEST MANIFEST_SHA256

The last argument is the custodian-pinned lowercase SHA-256 of the raw
manifest bytes. The UTF-8 JSON object has exactly these unique fields.

* role is the literal string ed.
* cell is the exact seven-field contract object with integer tokens for
  all fields except version. Row and column must match the point.
* contract_sha256 is the digest above.
* source_sha256 is the lowercase SHA-256 of this directory's SHA256SUMS.
* attempt_dir is the canonical absolute fresh directory passed on the CLI.

The worker checks the manifest and every listed file during reference_import
before importing the solver. It binds the cell to diagnostics and its
completed checkpoint. The supervisor supplies the cell-specific ED Fernet
key via fd 3 (44 bytes then EOF), separate monitored private stderr pipe
and protected output capture from startup. Only process JSON is public.
Exit 0 means sealed. Scientific eligibility requires independent audit
and empty failures. Exit 1 means execution failure. Retain every attempt,
partial output and private exception record without replacement or retry.
Where possible failure.box holds the contract stage envelope, checks,
exception and partial snapshots separate from completed stages. Before
key or directory availability and on abrupt loss, supervisor records may
be the only evidence. Lock all artifacts independently before comparison.
Only authorized custody may decrypt after review. Never exchange vectors.

## Algebra and checks

Both supported shells have constant adjacent ladder coefficient sqrt(n-1).
Lower the stretched ordered pair and the normalized antisymmetric pair one
step below it. Their chains have dimensions 2n-1 and 2n-3. For n=2 these
are exactly the symmetric and antisymmetric orbital projectors. For n=3
the scalar complement has zero weight. Verify the weighted sum against
the fixed-sum binomial expression. Removing up then down gives D, with
sign (-1)^position at each deletion in the sorted occupation string.
D transpose U D counts each unlike pair once. Use each supplied milli
coupling divided by 1000, with the negative sign on the field only.

Resolve all L,M,X projectors including forbidden magnetic combinations.
X permutes modes with the inversion sign. At M=0 each orbital is occupied
once. For n=2 the symmetric mixed spinor is a scalar, the antisymmetric
one a triplet representative. The triplet has odd X, so L1+ has explicit
zero count and no successful spectral entry. For n=3 the two neighboring
hops each yield twice an edge difference projector on B. The uniform,
end-difference and second-difference columns have L=0,1,2 respectively.
Keep A first, positive parity before negative, and check all spans.

Compare partners, pooled repetitions and unsplit energies. Preserve cross
blocks in H0 and both absolute G and K matrices. Check sector half-time
propagation against unsplit full-time identities. Check original and
whitened equations, strict metric rank, sorted full and projected targets,
and unresolved gaps within energy labels only. Retain unmatched arrays
and discrepancies. Each cell is independent. Trend analysis belongs to
the frozen downstream comparison.

Run python -B -E -s -m unittest test_binding test_sector_contract test_sealed
here for synthetic identity, wire and failure tests. These do not execute
the kernel, physical data, live cryptography or cluster transport.

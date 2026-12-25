# Blinded independent review of cl_check1

## Blind audit verdict — CLEAR TO PROCEED

The `cl1` and `cl_check1` group passes my independent **technical integrity review**. I found no blocking implementation defect, evidence substitution, or prohibited information flow.

### Evidence verified

| Check | Status |
|---|---|
| All 19 frozen source hashes | PASS |
| Both input archives, including exact membership and contents | PASS |
| All three independently reconstructed freeze hashes | PASS |
| Both sealed archives and all 18 members | PASS |
| All three ciphertext-to-receipt bindings | PASS |
| Job IDs, completion, timing and resource metadata | PASS |
| Ordered-replay receipt and source bindings | PASS |

Jobs `29884`, `29885`, and `29893` have consistent records. Both producers completed before the audit started.

### Source review

I independently reviewed the Hamiltonian constructions, symmetry operators, Krylov replay, archived-state residual checks, spectral coverage, quadrupole definitions and acceptance logic.

Two nonblocking limitations remain.

- control_replay.py:190 (`control_replay.py#L190`) compares the independently recomputed Galerkin residual against the declared value without separately enforcing the producer’s strict cutoff. A marginal threshold crossing could escape detection.
- campaign.py:121 (`campaign.py#L121`) marks both producers as reference jobs, disabling one generic import safeguard. The verified source allowlists and separate input snapshots preserve isolation in this group.

### Evidence fingerprints

```text
cl1 sealed
32ea70bc7c779b175bd2b12119bc4e126621c85502347f8a6238671dcf47b661

cl_check1 sealed
5fe38e25f74117ef2069ea04a6b672004c87d3e6f5e9fd72fd30870cf77dd440

Audit proof
a490ff01ba82a34f4a01442e7fd8fb90388c2cd1732947a11b44c171be59c9d9

Ordered-replay proof
e6b52ac082036ef8759c0f15aaa48e0a2b27b24928025905e330f3e25704804e
```

**Verification boundary.** Git access was restricted, so I relied on the dispatcher’s branch verification. I independently verified the sealed evidence and reviewed the raw-state audit implementation. The numerical raw-state checks and live ordered replay remain dispatcher-executed. I did not decrypt data, run scientific code, or inspect physical outcomes.

**Blindness preserved. Technical clearance granted for this group.** No physical certification or unblinding authorization is implied.

The authenticated pre-rotation spectrum replay passed. Its ordered scan, sorted and original post-rotation scans give identical counts and coverage decisions for the main and all reported optional comparisons. Supplement SHA-256 e6b52ac082036ef8759c0f15aaa48e0a2b27b24928025905e330f3e25704804e binds the recorded checks and the source of the supplemental reader.

The original producer, the sealed comparison and the independent publication checker enforce the declared per-row Galerkin cutoff. The independent reconstruction checks proximity but does not by itself certify a separate strict cutoff on its own Galerkin norms. The final H and symmetry residuals are recomputed with strict flagging, independent of that limitation.

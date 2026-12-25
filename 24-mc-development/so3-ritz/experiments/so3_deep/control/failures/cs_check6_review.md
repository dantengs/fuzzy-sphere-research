# Independent audit after cancelling the incomplete quadrupole check

**Audit disposition — preserve the original attempt, withhold scientific acceptance.** The producer evidence passes the independent integrity checks. The cancellation is documented, and the quadrupole defect is confirmed in the frozen implementation. No physical outcomes were accessed.

### Evidence verified

| Check | Finding |
|---|---|
| Producer `cs6` | Jobs 29786–29789 completed with recorded exit code `0:0` |
| Verifier `cs_check6` | Job 29792 cancelled with recorded exit code `0:15` |
| Input archives | All 23 members verified across both TARs |
| Producer archive | All 19 members verified, including four ciphertexts and their receipt chains |
| Freeze reconstruction | All five independently reconstructed hashes matched |
| Cancellation evidence | All seven recorded file hashes matched |
| Producer linkage | All four verifier inputs matched their original producer records |
| Timing | Public ciphertext timestamps and archive metadata agreed with recorded job windows |

I independently recomputed these archive SHA-256 digests.

| Archive | SHA-256 |
|---|---|
| `cs6/input.tar` | `45992ddab28cd32d1cf151a2fa731c7b60fdaa9ba9e3284ebc656c9825b3c950` |
| `cs6/sealed.tar` | `82e7e37f232b09985733e37c1dc330e31ed80bb3fa3ceaa037b1aad2ebb09d05` |
| `cs_check6/input.tar` | `fb26bea1cf711e1c3a9430f748a74fea73902acf50d9654501d7f457beaaf4fd` |

### Confirmed implementation defect

The frozen `neutral.py` lines 205–210 and `independent.py` lines 167–178 both implement the pairing quadrupole for the improved vacuum. The frozen plan requires the complete particle-hole-even energy quadrupole.

Writing the energy channel as \(H_t=2D_t-P_t\), the required operator is

\[
Q_E^+=\mathcal P_{\rm even}\sum_t q_t(2D_t-P_t).
\]

Both implementations omit the density contribution. Their mutual agreement therefore cannot establish the intended operator identity.

The analytic filled-shell seed is a separate case. The density quadrupole annihilates that construction by uniform orbital filling and traceless quadrupole weighting. The pairing seed consequently spans the same direction up to sign. The improved vacuum has no corresponding general guarantee.

The frozen source places the defective diagnostic **after** the trial and reference eigensolves. I found no feedback into their Krylov construction, Hamiltonians, or root selection. However, `control_audit.py` lines 242–278 use the affected weights in acceptance and can consequently suppress the optional diagnostic.

### Further integrity findings

- Both producer snapshots have empty input lists and distinct numerical source sets. I found no injected reference states, known targets, MC inputs, or result-dependent selection.
- The common `reference=True` setting disables the launcher's explicit forbidden-import check for trial workers. The actual frozen allowlists remain appropriately separated.
- The producer and audit use inconsistent near-zero probe thresholds. The replacement should freeze and independently enforce identical eligibility rules.
- An interrupted verifier can leave private staging files because cleanup occurs after sealing. Continued quarantine is necessary. I did not inspect private storage.
- The original `campaign.py` requires historical sources to match the current checkout. A replacement comparison needs a separately pinned historical-snapshot verification route.

### Required proof of solver equality

1. Freeze fresh producer snapshots and independently review the changes before execution. Preserve the original seed implementation.
2. Seal every fresh producer independently before admitting historical inputs to a comparison worker.
3. Require exact equality of all unaffected trial and reference arrays, Krylov basis hashes, frames, Ritz coefficients, histories, termination records, mode assignments, and unaffected diagnostics.
4. Require the separately retained pairing diagnostic to reproduce the original pairing diagnostic. Independently reconstruct the full quadrupole using both Hamiltonian decompositions, comparing unnormalized actions before connected projection and normalization.
5. Bind both generations of receipts, source hashes, array comparisons and probe checks into a new sealed verification record. Any unexplained mismatch must remain unresolved.

### Verification limits

The original top-level `plan.json` was unavailable at its frozen digest. All other 18 producer-manifest source entries were verified, including the frozen text plan and archived numerical implementations. The actual per-job configurations were verified directly. I relied on the dispatcher's branch verification because Git inspection was restricted.

The cancelled verifier has no receipt or sealed archive at the authorized paths. **Independent raw-state verification remains unestablished for this attempt.** Ciphertext integrity and scheduler completion cannot establish numerical correctness.

No decryption, scientific execution, writes, network access, or repository changes occurred.

The corrected verification compares all three unnormalized four-pole vectors on both archived vacua, checks a common strict normalization threshold, reconstructs all original source hashes including the frozen plan from Git objects, and requires unchanged vectors and prior output bytes.

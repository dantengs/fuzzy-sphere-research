# Technical post-test audit of portable3

**GO for subsequent authenticated release and independent reconstruction only.** No evidence of cheating or reference-input injection was found.

- **Release3 integrity passed.** Verified the archive SHA-256, all seven ZIP members, CRCs, manifest and all five Python sources byte-for-byte.
- **Receipt binding passed.** Slurm 30137, launch arguments, source pins, hostname, allocation and canonical status digest agree. Two allocated logical CPUs are consistent with the recorded SMT configuration and single-CPU request.
- **Raw-output agreement passed at receipt level.** Portable1, failed portable2 and portable3 record the identical ZIP SHA-256 `ee4ff79b2259886d51102a2f981741a656b0308e7b3bb758b8aea91592dc7397`.
- **Ciphertext integrity passed.** Independently recomputed the portable3 ciphertext digest and matched its receipt.

**Approval binding** — `portable3.json` SHA-256 is `6a094ef05fa788f93c93b984a1a413e62c2368f1899dca171ed13f81393a6495`.

The collector now restricts filenames and checks scheduling and remote readback. Remote execution remains independently unattested. Git verification relied on the dispatcher.

The whitelisted `study/complete.py` contains embedded interpretive reporting text outside this trial’s scope. Exclude its report function from future blind reviews.

No decryption, scientific execution, remote access or writes occurred. Raw plaintext verification remains outstanding.

The reviewer is not used for further physics decisions. The later reconstruction matches the underlying authenticated trajectory by canonical JSON, including the numerical and quantum-number diagnostics.

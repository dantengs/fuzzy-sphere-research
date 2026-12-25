# Scheduling preflight qc1

**Launch assessment: HOLD qc1.** The preflight evidence is internally consistent, but the working sources changed during review and now specify qc2.

| Independent check | Status |
|---|---|
| Manifest SHA-256 and supplied commit | PASS |
| Three independently reconstructed freeze digests | PASS |
| `tested.json` and `pins.json` byte equality | PASS |
| Native binary, builder and both C++ source hashes | PASS |
| Producer allowlists, empty inputs and resource requests | PASS |
| Current source correspondence | **28/37 match** |

The nine changed files include the plan, campaign, producer, audit, proof and sampling implementations. All three frozen producer jobs are affected.

**Integrity findings**

- The runner checks single-use submission, source hashes, encrypted receipts, job identity, runtime metadata and raw-output hashes. The audit receives separately sealed producer outputs.
- `verify_seals.py` accepts the worker digest from the freeze itself. Independent reconstruction is necessary, and I performed it successfully for all three qc1 jobs.
- The scheduler-test receipt records successful requests without retaining independent scheduler attestations. Same-account encryption and Python audit hooks also provide limited protection against a malicious operator.

**Verified native SHA-256**
`860d48214b7fe4eac8b38a718a2669d106813479b6486fb885eead44a1c33aef`

Preserve qc1 as preflight-only evidence. The revised configuration requires its own freeze, scheduler test and independent review before production.

Git branch verification relied on the dispatcher. No archives, measurements, private files or physical results were accessed. No code was executed from the experiment, and no files were changed. Real-job output verification remains pending.

The scheduler test was retired before submission. Its three requests used source revision 57dcb24. The working changes described here are the response to the separate numerical review. No test at this stage ran the physical method.

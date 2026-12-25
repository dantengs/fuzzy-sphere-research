# N5 comparison source recheck

**ready_for_comparison = true**. CLEAN. All three prior findings closed. No physical output access or comparison.

- compare_pqmc.py:103–104,134–137,191–192 require explicit empty ED failure cells. Missing, null and nonempty flags fail.
- Lines 12,28–37,123–132,191,244 catch BadZipFile, retain the task failure and continue with empty data. A tiny truncated in-memory NPZ test passed.
- Lines 97–118,126–129,175–184,191 check N, point and couplings in ED and MC JSON and CSV, match beta, and verify MC task, dt and chain against the frozen grid.

Well-formed inputs retain the same local, full-chain ED, contrast and spread decisions. No threshold or scope change. This closes the mechanical review only.

- script_sha256 `ee5bb0d6804cddcf9ffdf4620d4e85e18d3cc0c26b6ab09d35aa16276021af3e`
- instructions_sha256 `23c52060b0d04c45c89dfdbca2d3f3353efab01ad1e35fa0bf0fd82f8a825a6c`
- mc_commit `10239e1b6725f15158a75beafc50f62f5274be70`
- ed_commit `391fabf42864a9ccbd32f00177e7c0b97cfab908`
- plan_sha256 `f6fb2925e7c057f6e75a4fef0c71471fa36e5170f35256973e553f1127f22afc`
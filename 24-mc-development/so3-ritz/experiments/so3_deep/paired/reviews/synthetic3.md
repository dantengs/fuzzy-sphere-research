# Review of the full independent jackknife regression

**PASS — previous hold resolved. Ready for the next blind test launch.**

- `check_joint.py:98–118,231–250` requires exact agreement with reconstructed deletion values and independently computes statistics and acceptance. The coordinated artificial-scatter forgery is closed.
- `joint.py:60–61` now rejects consistently insufficient ranks. The jackknife covariance, shared-vacuum propagation, ratio gradient and Fieller algebra are consistent.
- `synthetic.py` exercises the coordinated forgery, Fieller endpoint corruption and rank deficiency. I found no hardcoded success or target-dependent behavior.

**Dispatcher evidence** — exit code 0, with 13 reports, 5 accepted, 6 invalid inputs and 11 rejected mutations. All counts agree with static inspection, including the reordered duplicate.

**Nonblocking caveat** — the final estimate still permits small relative deviations through `match()`. Exact equality with the reconstructed nominal ratio would strengthen archive integrity.

**Verification boundary** — Git access was restricted, so I relied on dispatcher branch verification. I reviewed the four requested files and supplied stdout. Raw synthetic reports were unavailable for independent replay. No execution, writes or physical-data inspection occurred. Real-data verification remains outstanding.

## Actual dispatcher check

~~~text
python -I -B experiments/so3_deep/paired/synthetic.py
0
PASS synthetic 13 reports 5 accepted 6 invalid inputs 11 mutations rejected
~~~

The end-to-end worker separately requires equality between the returned central estimate and the corresponding all-block ratio. These fixtures are not physical measurements.

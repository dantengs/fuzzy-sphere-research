# Post-test review of the first complete synthetic run

**Verdict — hold approval for the independent statistical verifier.** The synthetic counts are consistent with the source. I found one substantive verification bypass and no blocking algebraic defect in the prospective C++ implementation.

### Blocker

`check_joint.py:74–99,140–152,218–229` checks archived ratios against replayed values within tolerance, then calculates uncertainty from the archived ratios themselves.

A coherent mutation can exploit this. In the constant fixture, perturb two deletion ratios in opposite directions within tolerance while leaving energies and gaps unchanged. Updating the dependent statistics and flags can remove `NO_RATIO_SCATTER` and produce an accepted estimate with artificial scatter.

Compute the acceptance decision and statistics independently from reconstructed rows. Add this coordinated mutation to the regression suite.

### Synthetic review

| Dispatcher evidence | Static assessment |
|---|---|
| 12 reports | Consistent |
| 5 accepted | Consistent, including the reordered duplicate |
| 6 invalid inputs | All six rejection paths present |
| 9 mutations rejected | All nine exercised individually |

The shared-vacuum covariance signs, independent-stream jackknife factors, ratio gradient, Fieller quadratic and interval classifications are mathematically consistent. The serializer and eigensolver dtype fixes are present. The mutation suite does not exercise coordinated corruption or direct Fieller endpoint corruption.

### Prospective C++ review

`paired.cpp:23–67,117–175` agrees with the design and `orbit.cpp` on common-pattern encoding, finer doublet matching, interaction signs, trace weights, and full right-image construction before filtering. Both evaluation directions preserve the intended matrix orientation.

**Limitations**

- Both directions reuse the recurrence, fermionic transition and rotation kernels. They cannot independently detect every shared implementation error.
- Full recurrence construction, exact metric evaluation and unrestricted right-image allocation remain substantial runtime and memory costs. No measured performance claim is justified.
- A consistently invalid rank vector can pass both statistical implementations if the callback supplies energies without failure flags.

**Evidence boundary:** I reviewed source and supplied synthetic stdout only. Local Git and checksum commands were unavailable, so I relied on dispatcher branch verification. No raw synthetic reports were available for independent replay. No tests, numerical calculations, physical-data inspection or writes were performed.

## Dispatcher evidence

~~~text
python -I -B experiments/so3_deep/paired/synthetic.py
0
PASS synthetic 12 reports 5 accepted 6 invalid inputs 9 mutations rejected
~~~

The first complete run predates the coordinated mutation. Canonical re-execution now has to match every saved energy, gap and ratio exactly before the verifier computes uncertainty from its reconstructed rows. A second, independent deletion average remains mandatory. The new fixture challenges two mutually compensating deletion edits and all resulting dependent fields. It also checks Fieller endpoint corruption and a consistently deficient callback rank. These additions are fixed before the next fixture run.

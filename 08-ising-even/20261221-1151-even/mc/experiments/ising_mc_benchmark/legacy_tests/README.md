# Legacy Python reference tests

From `experiments/ising_mc_benchmark`, run the following in the authorized
single-thread cluster precheck with both output streams captured privately.
No compiled extension is needed.

```sh
python -I -B -W error -m unittest discover -s legacy_tests -p test_reference.py
```

This directory limits discovery to eight reviewed tests. `test_series.py`
checks signed Fock-space assembly and a short synthetic record sequence.
`test_boundary.py` and `test_vector.py` check the folded models, rates,
grouped moments and injected failures. Their record tests use scripted
pilot draws only. The other rate settings are algebra checks. The vector
restriction applies only to its scripted-record method.

The wrapper selects the Python reference so the original mocks intercept
`moments`. An unmocked call to the sampler's PCG64 constructor fails the
test. Context managers restore the environment, import search path, generator
constructor, warnings and NumPy error settings even on failure. Require a
successful exit and all eight checks. Preserve failures privately. Native
prechecks and paired pilot replays remain separate.

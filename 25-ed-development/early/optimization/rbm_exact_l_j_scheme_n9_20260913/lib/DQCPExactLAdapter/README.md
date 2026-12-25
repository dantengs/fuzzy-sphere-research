# DQCPExactLAdapter

A thin, fail-closed adapter from the generic `ExactLKKCore` protocol to the
existing four-tower DQCP backend. The backend remains at
`../../../exact_l_backend/FourTowerDQCP.jl`; this package includes that source
through one explicit package-relative path and does not copy the physics
implementation.

The advertised protocol scope is deliberately narrow:

- four flavours at half filling (`2N` particles);
- `q1 = q2 = 0`, doubled angular momentum `two_L = 0`;
- the fixed `(1,3)|(2,4)` coupling tree;
- `H = Hden + V0 Hpair`, with finite real `V0`;
- a checked complete-dense `N = 4` Hamiltonian block.

The existing backend also has an `N = 6` dense block of dimension 556, but it
is not advertised by this bounded checkpoint: the core's default certified
`dense_limit` is 512. It may be promoted only with a focused adapter test that
sets `dense_limit >= 556`. Existing `N = 8` packed and `N = 9` block-lazy
matrix-free paths are reported by `noncore_capabilities()` and remain outside
the dense protocol.

Tensor transitions, coordinate lifts, direct K-dagger-K construction, and OPE
features are unsupported and throw through the core protocol. The adapter has
no string sector aliases. `FuzzifiEDNumericsBackend` is neither copied nor
activated because this repository has no clean locked FuzzifiED environment
and the available optimized qualification schema is model-specific.

`ExactLKKCore` is the only non-standard-library dependency. Run the focused
tests with package directories on `LOAD_PATH`:

```powershell
julia --compiled-modules=no lib/DQCPExactLAdapter/test/runtests.jl
```

# Turn 3 implementation status and limits

The v1 source tree remains frozen. `ed.particle_hole_parity` in the initial v2
foundation was corrected: the four-flavor pairing convention requires barred
flavors `(3,2,1,0)` and epsilons `(+,+,-,-)`. The previous valley-only map
commuted with H but assigned the wrong Tcc physical parity to vector/current
states. Tests now check the full labeled channels at N=3,4,5.

`unequal_time_greens_qr` uses interval QR, triangular solves and J duality.
Its production-length error is not yet certified. The separate exact-rational
oracle `certify_unequal_exact` can issue a mathematically strict infinity-norm
error bound against the exact product of supplied binary64 layers, only for a
single chain with matrix dimension <=4 (and at most 3 layers when dim>2).
For dimension 2 it allows up to 32 layers subject to an integer-bit budget.
The bound does not include layer-construction error, sampling, discretization
or finite projection. Other inputs return `UNRESOLVED_EXACT_RESOURCE_BOUND`.

The `singlet_wick` implementation is a deliberately slow 8-fermion reference,
with a resource limit, not a vectorized production kernel. At N=2 a fixed HS
path was compared directly with a full-Fock V0 one- and two-point matrix.
The current full V0/V2/V4 term expansion has 547600 pairs at N=5 and 14807104
at N=8; default resource limits reject both. Fixed-field V2/V4 full-matrix
validation and a fast contraction kernel remain necessary.
An N=3 equal-time V0/V2 2x2 reference matrix took 1.419 seconds for one
configuration on the same single-threaded host. This is not a measurement
of the full N=4 or N=5 production cost.

The pCN implementation proposes a full auxiliary-field path per sweep. It
uses per-chain deterministic streams, warmup-only adaptation, and reports
`UNRESOLVED_LONG_PRODUCT_CERTIFICATE` for physical determinant weights. Raw
B1/B2/B3 accumulators and a multi-anchor bilinear measurement path exist,
but they are not yet an integrated certified singlet production workflow.
GEVP/GLS/fit interfaces are conditional and must not be read as physical
acceptance without covariance, plateau, dt and Theta gates.

On this Windows host (32 logical CPUs; BLAS=1), an exploratory benchmark with
16 chains, 100 slices, dt=0.04, g=1 and three whole-path pCN proposals gave
median seconds per sweep: N=4 0.0686, N=5 0.0920, N=8 0.1753. These timings
exclude measurements, sufficient warmup, autocorrelation and certificates;
they do not demonstrate a high-quality ED comparison in minutes. Re-run with
`python -B -m dqcp_v2.benchmark_sweep`. Statistical PQMC-vs-ED tests have not
been run in this turn.

The conditional GEVP/GLS routines, pilot geometry, fixed-field bilinear
measurement and three-block accumulators are present, but `validate_ed.py`
provides reference/finite-Theta/comparison primitives rather than a fully
integrated sampling-to-report pipeline. The pCN/measurement path cannot
honestly mark N=4/5 long projector trajectories CERTIFIED yet. Turn 4 must
not call the current prototype a validated precision measurement.

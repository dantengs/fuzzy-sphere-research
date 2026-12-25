# Independent review of the synthetic Casimir grid test

**Disposition — static review PASS. Independent rerun unverified.**

- Both grids are mathematically correct. The orbital bound is \(\lfloor N^2/2\rfloor\), and the charge Casimir agrees with the generator normalization and independent Cartan parametrization.
- The forward Chebyshev recurrence and cardinal-polynomial construction are correct. The separate cosine evaluation provides a useful cross-check.
- The reported `SYNTHETIC FILTERS PASS 50` is consistent with ten shell sizes and five distinct target checks per size. The counter advances only after assertions pass. No cheating or hardcoded success detected.
- `np.longdouble` may provide only double precision on Windows. Extended precision is therefore unconfirmed. The synthetic test also does not exercise the complete `Projector` class.

The command runtime blocked Git verification and the authorized rerun, and escalation failed. I relied on dispatcher branch verification and cannot independently certify the raw pass or revision binding to `cbaf6aa`.

Blindness preserved. No physical data accessed, physical calculations performed, or files modified.

The Windows check at cbaf6aa returned SYNTHETIC FILTERS PASS 50. For the separate cluster workers, the filtered ladder rejects platforms without a wider long double. The additional mock uses both implementations on joint artificial labels and a swap involution only.

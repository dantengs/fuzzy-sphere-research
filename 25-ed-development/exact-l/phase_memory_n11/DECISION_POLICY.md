# N11 comparison criteria declared before results

The A/B/C action comparison passes its physics gate only when all three
processes use the same N11 segment checkpoint SHA, `(sA,sB,L)=(1,2,2)`
dimension `8,488,658`, g*, frozen Hamiltonian/C2 expressions, and exact
input-vector SHA. For B/A, C/A, and C/B, the **complete** Hψ and C2ψ arrays
must each have relative L2 difference at most `1e-10` and maximum absolute
difference at most `1e-8`. The streamed comparator's `1e-11` relative
tolerance is stricter; the explicit max-absolute gate is checked from its
receipt. Every binary array must match its own recorded SHA-256 digest.

Memory is reported as process peak RSS from GNU time when available and as
`/proc/self/status` VmHWM, with per-stage VmRSS/VmHWM. Stage wall times are
reported separately from package startup, segment-checkpoint load, and
writeout. The primary build-time ratio is the sum of
`pair_segment_H` and `pair_segment_C2` wall times: B/A and C/B. Composite
assembly and full action wall times are also shown, so a shift in where
the work occurs cannot be mistaken for a faster builder. A C/B segment
build ratio above `1.5` is a serious speed penalty; `≤1.25` is preferred.
We report the measured values without treating either target as an
automatic pass if peak RSS does not improve.

The controlled comparison precedes any N12 use. N12 resource preflight
may use phase-only B if C's speed or memory result is unfavorable.

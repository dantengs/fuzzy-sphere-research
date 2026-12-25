# Bounded SO(5) segment-operator reuse

The original `BuildSegOperators([sgsp[is], sgsp[js]], cpd)` call is repeated for
each of the six `0 <= s_A <= s_B <= 2` pairs. The upstream function already
deduplicates local channels **within one call**. The runner-level cache reuses
the whole segment-operator row when the same segment-space object returns in a
later pair. It does not alter the model, group labels, basis, or `H`/`C₂`
assembly. The six pairs still form all 18 `L=0,1,2` composite blocks.

For a fixed coupling decomposition there are 12 row constructions in the
original six-pair loop (two parts per pair) and at most 6 distinct
`(segment-space, physical-part)` rows. `H` and `C₂` are separate decomposition
objects, so the unbounded ideal is 24 constructions becoming 12, with 12
hits. A finite byte budget may reduce the hit count.

## Integration

Include `scripts/segment_operator_row_cache.jl` after loading FuzzifiED and
create one cache before the pair loop. `nothing` selects the original path:

```julia
include(joinpath(@__DIR__, "segment_operator_row_cache.jl"))
budget_mib = parse(Int, get(ENV, "SO5_SEG_CACHE_MIB", "256"))
cache = budget_mib == 0 ? nothing :
    SegmentOperatorRowCache(budget_mib * 1024^2)

for is = 1:3, js = is:3
    keep_a = js < 3  # first part's last use is (is, 3)
    keep_b = is < js # second part's last use is (js, js)
    sgop_hmt = build_segment_operators_with_optional_cache!(cache,
        sgsp[is], sgsp[js], cpd_hmt; keep_a, keep_b)
    sgop_c2 = build_segment_operators_with_optional_cache!(cache,
        sgsp[is], sgsp[js], cpd_c2; keep_a, keep_b)
    # Build and solve all desired L blocks here.
    if cache !== nothing
        js == 3 && retire_segment_operator_rows!(cache, sgsp[is], 1)
        is == js && retire_segment_operator_rows!(cache, sgsp[js], 2)
        @info "segment operator cache" is js segment_operator_cache_stats(cache)
    end
end
```

The key requires the exact same segment-space and coupling-decomposition
objects (`===`), the same physical part, `full_mat` mode, and Julia thread
count. On a hit the complete local angular-mode, angular-momentum and sector
shift data are compared byte for byte after serialization. This detects local
operator mutation. Channel coefficients are excluded: changing `g` by changing
only `cpd[d].coeff` is safe because `BuildCompOperator` reads those coefficients
anew. The cache deliberately does not merge similar-looking operators across
different decompositions or interchange the two parts.

The default 256 MiB budget limits rows held *between* pair iterations. An
oversize row is built and used without caching. LRU eviction and final-use
retirement release cache references; existing composite operators retain any
references they still need. `max_resident_bytes` measures retained cache rows,
not process RSS or temporary memory during construction. The uncached path is
available by setting the cache to `nothing`.

## Validation

`scripts/test_segment_operator_row_cache.jl` constructs the N=3 or N=4 SO(5)
model (`SO5_TEST_NM=4` selects the latter), visits every `(s_A,s_B)` pair,
and compares every nonempty
`L=0,1,2` block against upstream. It checks the complete `H` and `C₂` dense
matrices, their action on a deterministic vector, and their complete spectra.
At N=3 it expects four cross-pair hits and eight row builds from 12 original
row constructions; at N=4 it expects 12 hits and 12 builds from 24 original
row constructions. The Slurm test uses `submit_segment_operator_cache_test.sbatch`
in an isolated directory.

Measured on the configured cluster with the pinned upstream package:

| Job | Model | Nonempty `H`/`C₂` blocks | Largest dimension | Builds | Hits | Peak retained cache | Result |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 2837 | N=3, no cap | 16 | 6 | 8 | 4 | 28,096 B | Complete matrices, actions, spectra agree |
| 2839 | N=4, no cap | 28 | 21 | 12 | 12 | 85,304 B | Complete matrices, actions, spectra agree |
| 2840 | N=4, 32 KiB cap | 28 | 21 | 21 | 3 | 32,168 B | Same; 10 LRU evictions |

Job 2842 repeated N=3 and also checked that changing only a channel
coefficient retains the cached row, whereas changing a local sector shift
invalidates and rebuilds it.

These small tests establish algebraic equivalence and bounded-cache behavior.
They do not predict N=10 wall time or RSS; those require measurement in the
resumable production runner.

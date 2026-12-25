using Serialization
using FuzzifiED
using FuzzifiED.SO3lver

mutable struct SegmentOperatorRowEntry
    space::Any
    cpd::Any
    part::Int
    full_mat::Bool
    num_th::Int
    signature::Vector{UInt8}
    row::Vector{SegOperator}
    bytes::Int
end

"""
    SegmentOperatorRowCache(max_bytes=256*1024^2)

Bounded, process-local reuse of the `BuildSegOperators` rows in the SO(5)
two-segment calculation. A row is tied to the *same* segment-space object,
coupling-decomposition object, physical part (1 or 2), `full_mat` setting and
requested thread count. The complete local operator data are serialized for
mutation detection; the channel coefficients are omitted because they do not
enter `BuildSegOperator` and may change during a coupling scan.

This deliberately does not identify numerically similar operators from
different coupling decompositions or interchange the two physical parts.
"""
mutable struct SegmentOperatorRowCache
    entries::Vector{SegmentOperatorRowEntry}
    max_bytes::Int
    resident_bytes::Int
    max_resident_bytes::Int
    builds::Int
    hits::Int
    evictions::Int
    retirements::Int
    oversize::Int
    mutations::Int
end

function SegmentOperatorRowCache(max_bytes::Integer = 256 * 1024^2)
    max_bytes >= 0 || throw(ArgumentError("max_bytes must be nonnegative"))
    return SegmentOperatorRowCache(SegmentOperatorRowEntry[], Int(max_bytes), 0,
        0, 0, 0, 0, 0, 0, 0)
end

function _segment_row_signature(cpd::CoupleDecomps, part::Int)
    io = IOBuffer()
    serialize(io, length(cpd))
    for channel in cpd
        # The coefficient is used only by BuildCompOperator, not by the local
        # segment operator. All other local inputs are included, preserving
        # the angular-mode normalization and the A/B direction.
        serialize(io, (channel.amd[part], channel.ch[1, part],
            channel.sec[:, part]))
    end
    return take!(io)
end

function _remove_entry!(cache::SegmentOperatorRowCache, index::Int;
        retired::Bool = false)
    cache.resident_bytes -= cache.entries[index].bytes
    deleteat!(cache.entries, index)
    if retired
        cache.retirements += 1
    else
        cache.evictions += 1
    end
    return nothing
end

"""Return the row for one physical part, building it once per exact cache key."""
function get_segment_operator_row!(cache::SegmentOperatorRowCache, space,
        cpd::CoupleDecomps, part::Int; full_mat::Bool = false,
        num_th::Int = FuzzifiED.NumThreads, keep::Bool = true)
    part in (1, 2) || throw(ArgumentError("SO(5) runner has exactly two parts"))
    signature = _segment_row_signature(cpd, part)
    index = findfirst(cache.entries) do entry
        entry.space === space && entry.cpd === cpd && entry.part == part &&
            entry.full_mat == full_mat && entry.num_th == num_th
    end
    if index !== nothing
        entry = cache.entries[index]
        if entry.signature == signature
            cache.hits += 1
            # Most recently used rows are at the end.
            deleteat!(cache.entries, index)
            push!(cache.entries, entry)
            return entry.row
        end
        cache.mutations += 1
        _remove_entry!(cache, index)
    end

    row = vec(BuildSegOperators([space], [space], cpd;
        p_rng = [part], ident_seg = [1, 2], full_mat, num_th,
        disp_std = false))
    cache.builds += 1
    if keep && cache.max_bytes > 0
        bytes = Base.summarysize(row)
        if bytes <= cache.max_bytes
            while cache.resident_bytes + bytes > cache.max_bytes
                _remove_entry!(cache, 1)
            end
            push!(cache.entries, SegmentOperatorRowEntry(space, cpd, part,
                full_mat, num_th, signature, row, bytes))
            cache.resident_bytes += bytes
            cache.max_resident_bytes = max(cache.max_resident_bytes,
                cache.resident_bytes)
        else
            cache.oversize += 1
        end
    end
    return row
end

"""Assemble a two-part operator from cached rows; the returned matrix owns its references."""
function build_cached_segment_operators!(cache::SegmentOperatorRowCache,
        space_a, space_b, cpd::CoupleDecomps; full_mat::Bool = false,
        num_th::Int = FuzzifiED.NumThreads, keep_a::Bool = true,
        keep_b::Bool = true)
    row_a = get_segment_operator_row!(cache, space_a, cpd, 1;
        full_mat, num_th, keep = keep_a)
    row_b = get_segment_operator_row!(cache, space_b, cpd, 2;
        full_mat, num_th, keep = keep_b)
    result = Matrix{SegOperator}(undef, 2, length(cpd))
    result[1, :] .= row_a
    result[2, :] .= row_b
    return result
end

"""Optional-cache entry point; `nothing` uses the unchanged upstream path."""
function build_segment_operators_with_optional_cache!(cache::Union{Nothing,
        SegmentOperatorRowCache}, space_a, space_b, cpd::CoupleDecomps;
        full_mat::Bool = false, num_th::Int = FuzzifiED.NumThreads,
        keep_a::Bool = true, keep_b::Bool = true)
    if cache === nothing
        return BuildSegOperators([space_a, space_b], cpd;
            full_mat, num_th)
    end
    return build_cached_segment_operators!(cache, space_a, space_b, cpd;
        full_mat, num_th, keep_a, keep_b)
end

"""Drop rows after their final `(s_A,s_B)` use; live composite operators remain valid."""
function retire_segment_operator_rows!(cache::SegmentOperatorRowCache,
        space, part::Int)
    for index in reverse(eachindex(cache.entries))
        entry = cache.entries[index]
        if entry.space === space && entry.part == part
            _remove_entry!(cache, index; retired = true)
        end
    end
    return nothing
end

function segment_operator_cache_stats(cache::SegmentOperatorRowCache)
    return (builds = cache.builds, hits = cache.hits,
        evictions = cache.evictions, retirements = cache.retirements,
        oversize = cache.oversize,
        mutations = cache.mutations, resident_bytes = cache.resident_bytes,
        max_resident_bytes = cache.max_resident_bytes)
end

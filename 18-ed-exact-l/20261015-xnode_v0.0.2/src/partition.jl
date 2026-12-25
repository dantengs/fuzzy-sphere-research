# Full expanded two-part spaces only. No exchange-sector reduction is implicit.
struct ChannelSpec
    isec::Int
    ich::Int
    off::Int
    m1::Int
    m2::Int
end

struct Tile
    channel::Int
    off::Int
    m1::Int
    m2::Int
    rows::UnitRange{Int}
    cols::UnitRange{Int}
    local_offset::Int
    cost::Float64
end

struct RankLayout
    rank::Int
    tiles::Vector{Tile}
    local_length::Int
    global_length::Int
end

struct OwnerPartition
    layouts::Vector{RankLayout}
    costs::Vector{Float64}
    mode::Symbol
end

local_length(layout::RankLayout) = layout.local_length
Base.length(layout::RankLayout) = layout.local_length
Base.length(partition::OwnerPartition) = length(partition.layouts)

function _partdim(cp, isec, ich, p)
    sec = cp.idsec[p, isec]
    il = cp.sgsp[p].l_lookup[sec][cp.chs[isec][ich][1, p]]
    cp.sgsp[p].ptr_st[sec][il+1] - cp.sgsp[p].ptr_st[sec][il]
end

"""Extract channel numbers and offsets, retaining no composite/segment space references."""
function channel_specs(cp)
    cp.np == 2 || throw(ArgumentError("only two-part expanded spaces are supported"))
    channels = ChannelSpec[]
    for s in axes(cp.idsec, 2), c in eachindex(cp.chs[s])
        m1, m2 = _partdim(cp, s, c, 1), _partdim(cp, s, c, 2)
        cp.ptr_st[s][c+1] - cp.ptr_st[s][c] == m1*m2 ||
            throw(ArgumentError("channel is not a full expanded tensor product"))
        push!(channels, ChannelSpec(s, c, cp.ptr_st[s][c], m1, m2))
    end
    channels
end

function _incoming_work(op)
    inc = [Int[] for _ in axes(op.cpspf.idsec, 2)]
    for (iw, (_, d, e)) in enumerate(op.wklist)
        push!(inc[op.rowid[d][e]], iw)
    end
    inc
end

function channel_costs(op, channels=channel_specs(op.cpspf); mode::Symbol=:row1,
                       threshold::Real=sqrt(eps(Float64)))
    mode in (:row1, :row2) || throw(ArgumentError("mode must be :row1 or :row2"))
    inc = _incoming_work(op)
    costs = zeros(Float64, length(channels))
    for (k, ch) in enumerate(channels), iw in inc[ch.isec]
        jsec, d, e = op.wklist[iw]
        for jch in eachindex(op.cpspd.chs[jsec])
            abs(op.mat9j[d][e][ch.ich,jch]) < threshold && continue
            n1 = _partdim(op.cpspd, jsec, jch, 1)
            n2 = _partdim(op.cpspd, jsec, jch, 2)
            # Count scalar multiply-adds for the actual chosen GEMM ordering.
            costs[k] += mode == :row1 ?
                Float64(n2)*n1*ch.m1 + Float64(ch.m2)*n2*ch.m1 :
                Float64(ch.m2)*n2*n1 + Float64(ch.m2)*n1*ch.m1
        end
    end
    costs
end

"""
    partition_channels(channels, costs; ranks, mode=:row1, granularity=4,
                       global_length=...)

Deterministic longest-work-first partition. `:row1` splits the part-1 column
axis, `:row2` splits part-2 rows. Positive-size zero-cost channels are included.
Layouts use one rectangle per tile and never allocate a global index map.
"""
function partition_channels(channels::AbstractVector{ChannelSpec}, costs;
                            ranks::Int, mode::Symbol=:row1, granularity::Int=4,
                            global_length::Int=maximum((c.off+c.m1*c.m2-1 for c in channels); init=0))
    ranks > 0 || throw(ArgumentError("ranks must be positive"))
    granularity > 0 || throw(ArgumentError("granularity must be positive"))
    mode in (:row1, :row2) || throw(ArgumentError("mode must be :row1 or :row2"))
    length(channels) == length(costs) || throw(DimensionMismatch("one cost per channel required"))
    all(c -> isfinite(c) && c >= 0, costs) || throw(ArgumentError("costs must be finite and nonnegative"))
    ordered = sort(collect(channels); by=c->c.off)
    nextoff = 1
    for ch in ordered
        ch.m1 >= 0 && ch.m2 >= 0 || throw(ArgumentError("negative channel dimension"))
        ch.m1*ch.m2 == 0 && continue
        ch.off == nextoff || throw(ArgumentError("channels must cover the expanded vector without gaps or overlap"))
        nextoff += ch.m1*ch.m2
    end
    nextoff-1 == global_length || throw(DimensionMismatch("channel dimensions do not cover global_length"))
    totalcost = sum(costs; init=0.0)
    targetcost = max(totalcost/(ranks*granularity), 1.0)
    targetelems = max(global_length/(ranks*granularity), 1.0)
    raw = Tile[]
    for (k, ch) in enumerate(channels)
        ch.m1*ch.m2 == 0 && continue
        axislen = mode == :row1 ? ch.m1 : ch.m2
        desired = max(costs[k]/targetcost, (ch.m1*ch.m2)/targetelems)
        nsplit = ranks == 1 ? 1 : clamp(ceil(Int, desired), 1, axislen)
        step = cld(axislen, nsplit)
        for a in 1:step:axislen
            rr = a:min(a+step-1, axislen)
            rows, cols = mode == :row1 ? (1:ch.m2, rr) : (rr, 1:ch.m1)
            push!(raw, Tile(k, ch.off, ch.m1, ch.m2, rows, cols, 0,
                            Float64(costs[k])*length(rr)/axislen))
        end
    end
    # Explicit tie-break keys make both layout and ownership reproducible.
    score(t) = t.cost/max(totalcost,1.0) + length(t.rows)*length(t.cols)/max(global_length,1)
    sort!(raw; by=t->(-score(t),t.channel,first(t.cols),first(t.rows)))
    owned = [Tile[] for _ in 1:ranks]
    loads, rankcost = zeros(ranks), zeros(ranks)
    for t in raw
        r = argmin(loads)
        push!(owned[r],t)
        loads[r] += score(t)
        rankcost[r] += t.cost
    end
    layouts = RankLayout[]
    for r in 1:ranks
        sort!(owned[r]; by=t->(t.off, first(t.cols), first(t.rows)))
        offset = 1
        tiles = Tile[]
        for t in owned[r]
            push!(tiles, Tile(t.channel,t.off,t.m1,t.m2,t.rows,t.cols,offset,t.cost))
            offset += length(t.rows)*length(t.cols)
        end
        push!(layouts, RankLayout(r,tiles,offset-1,global_length))
    end
    OwnerPartition(layouts,rankcost,mode)
end

function owner_partition(op; ranks::Int, mode::Symbol=:row1, granularity::Int=4,
                         symmetry_reduced::Bool=false, threshold::Real=sqrt(eps(Float64)))
    symmetry_reduced && throw(ArgumentError("symmetry-reduced spaces are not validated; supply the expanded operator"))
    op.cpspd.dim == op.cpspf.dim || throw(ArgumentError("distributed owner layout currently requires a square operator"))
    chs = channel_specs(op.cpspf)
    partition_channels(chs,channel_costs(op,chs; mode,threshold); ranks,mode,granularity,
                       global_length=Int(op.cpspf.dim))
end

"""Pack owned rectangular tiles from expanded global coordinates into compact local storage."""
function pack_owned!(localvec::AbstractVector, layout::RankLayout, globalvec::AbstractVector)
    length(localvec)==length(layout) || throw(DimensionMismatch("local length"))
    length(globalvec)==layout.global_length || throw(DimensionMismatch("global length"))
    Base.mightalias(localvec,globalvec) && throw(ArgumentError("pack input and output must not alias"))
    for tile in layout.tiles
        p = tile.local_offset
        for j in tile.cols
            q = tile.off + (j-1)*tile.m2 + first(tile.rows)-1
            copyto!(localvec,p,globalvec,q,length(tile.rows))
            p += length(tile.rows)
        end
    end
    localvec
end

"""Unpack owned tiles; other global entries are untouched. Layouts are disjoint."""
function unpack_owned!(globalvec::AbstractVector, layout::RankLayout, localvec::AbstractVector; add::Bool=false)
    length(localvec)==length(layout) || throw(DimensionMismatch("local length"))
    length(globalvec)==layout.global_length || throw(DimensionMismatch("global length"))
    Base.mightalias(localvec,globalvec) && throw(ArgumentError("unpack input and output must not alias"))
    for tile in layout.tiles
        p = tile.local_offset
        for j in tile.cols
            q = tile.off + (j-1)*tile.m2 + first(tile.rows)-1
            if add
                for i in 0:length(tile.rows)-1
                    globalvec[q+i] += localvec[p+i]
                end
            else
                copyto!(globalvec,q,localvec,p,length(tile.rows))
            end
            p += length(tile.rows)
        end
    end
    globalvec
end

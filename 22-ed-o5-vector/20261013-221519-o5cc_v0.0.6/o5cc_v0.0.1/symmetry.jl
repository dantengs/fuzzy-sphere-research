# o5cc_v0.0.1: physical decomposition of the O(5) vector model blocks.
#
# G2  Weyl reflections Y1 (x2 -> -x2, i.e. c_{+e1} <-> c_{-e1}) and Y2 (c_{+e2} <-> c_{-e2}).
#     Both are O(5) elements, hence exact symmetries of H, C2 and every O(5)-covariant observable
#     up to the usual tensor transformation.  Y1 acts only on segment A and maps Q1 -> -Q1, so it
#     is a segment-local Z2 inside every block with Q1 = 0 (Y2 likewise on B when Q2 = 0).
#     On the two-flavour segment, Y = exp(-i pi N/2) exp(i pi S_x), with S the local flavour SU(2)
#     of the segment (a construction device only; it is NOT a symmetry of H).  In the S_z = Q/2 = 0
#     sector exp(i pi S_x)|S,0> = (-1)^S |S,0>, and N is even, therefore
#         Y = (-1)^(N/2 + S)    on every local multiplet with definite flavour spin S.
#     Building the segment with BuildSegSpaces(..., C2_SU(2), [even S], [odd S]) and choosing, per
#     particle-number sector, the S parity with (-1)^(N/2+S) = y gives the y-eigenspace exactly.
#     Because [H,Y]=0 and Y = Y_A (x) 1 (x) 1 is even (no fermion string), the composite space built
#     from the restricted A space is H-invariant, and the CompOperator on it is the exact block of H.
#
# G1  Segment exchange X (A <-> B, i.e. x1<->x3, x2<->x4, an SO(5) element) in blocks with Q1 = Q2
#     and identical A/B segment spaces.  Same reduced-space construction as Tcc_v0.0.1/src/exchange.jl,
#     but with an own three-segment index map (FuzzifiED.PermFirstSecondSegs is two-segment only).
#     Fermion reordering sign (-1)^(N_A N_B) = +1 because N_A, N_B are even when Q1 = Q2 = 0.
#
# No FuzzifiED / KrylovKit source is modified.

module O5ccSymmetry

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra
using ..O5PrunedBasis
const Baseline = O5PrunedBasis.Baseline

export build_reflected_segments, build_reflected_space, reflection_sectors,
       exchange_map, ExchangeSector, sector_reduce!, sector_expand!, ReducedAction

# ---------------------------------------------------------------------------- G2

"""Segment space of `part` restricted to Weyl-reflection eigenvalue `y` (+1/-1). Charge of the part must be 0."""
function _reflected_segment(n::Int, part::Int, sec::Matrix{Int64}, y::Int; num_th::Int=1)
    y in (1, -1) || throw(ArgumentError("y must be +1 or -1"))
    part in (1, 2) || throw(ArgumentError("reflections act on segments A (1) and B (2)"))
    all(iszero, sec[2+part, :]) || throw(ArgumentError("reflection requires zero Cartan charge on the segment"))
    all(iseven, sec[1, :]) || error("zero-charge two-flavour sectors must have even particle number")
    smax = n
    even = Float64[s * (s + 1) for s in 0:2:smax]
    odd = Float64[s * (s + 1) for s in 1:2:smax]
    spaces = BuildSegSpaces(2n, sec, Baseline.segment_qns(n, part), GetLzLpTerms(n, 2),
                            GetC2Terms(n, 2, :SU), [even, odd], Baseline.MODUL;
                            eltype=Float64, num_th, disp_std=false)
    T = Float64
    nsec = size(sec, 2)
    l_rng = Vector{Vector{Int64}}(undef, nsec); l_lookup = Vector{Dict{Int64,Int64}}(undef, nsec)
    ptr = Vector{Vector{Int64}}(undef, nsec)
    sts = Vector{Matrix{T}}(undef, nsec); sts1 = Vector{Matrix{T}}(undef, nsec)
    choice = Int[]
    for i in 1:nsec
        half = sec[1, i] ÷ 2
        # y = (-1)^(half + S)  =>  S parity = (half + (y == 1 ? 0 : 1)) mod 2
        g = mod(half + (y == 1 ? 0 : 1), 2) == 0 ? 1 : 2
        push!(choice, g)
        sp = spaces[g]
        l_rng[i] = copy(sp.l_rng[i]); l_lookup[i] = copy(sp.l_lookup[i])
        ptr[i] = sp.ptr_st[i] .- (sp.ptr_st[i][1] - 1)
        sts[i] = sp.sts[i]
        isassigned(sp.sts1, i) && (sts1[i] = sp.sts1[i])
    end
    off = 0
    for i in 1:nsec
        ptr[i] = ptr[i] .+ off; off = ptr[i][end] - 1
    end
    sp = spaces[1]
    out = SegSpace{T}(copy(sec), copy(sp.sec_modul), l_rng, l_lookup, ptr, sp.bs, sp.bs1, sts, sts1)
    # completeness: the two parity spaces together hold every multiplet of the unrestricted build
    total = sum(size(s.sts[i], 2) for s in spaces for i in 1:nsec)
    return out, (multiplets=off, multiplets_both_parities=total, s_parity_group=choice)
end

"""Allowed reflection labels of a block: (y1, y2) entries are `nothing` when the reflection is not a symmetry."""
reflection_sectors(q1, q2) = (q1 == 0 ? (1, -1) : (nothing,), q2 == 0 ? (1, -1) : (nothing,))

"""
    build_reflected_segments(n; L, q1, q2, parity, y1, y2, num_th)

Pruned three-segment spaces of the block (L,Q1,Q2,p) restricted to Y1 = y1 (needs Q1 = 0) and
Y2 = y2 (needs Q2 = 0); `nothing` keeps the segment unrestricted.  Same pruning as o5_v0.0.4.
"""
function build_reflected_segments(n::Int; L::Int=0, q1::Int=0, q2::Int=0, parity::Int=0,
                                  y1=nothing, y2=nothing, num_th::Int=1)
    ys = (y1, y2)
    spaces = SegSpace{Float64}[]; diagnostics = Any[]
    built = Dict{Any,Int}()                      # identical (part-local content, y) -> index
    ident = Int[]
    for part in 1:3
        original = Baseline.segment_sectors(n, part, q1, q2, parity)
        if part == 3
            keep = findall(k -> mod(k, 2) == mod(n - q1 - q2, 2), vec(original[1, :]))
            sec = original[:, keep]
            raw = BuildSegSpace(2n, sec, Baseline.segment_qns(n, part), GetLzLpTerms(n, 2),
                                zero(Terms), [0.0], Baseline.MODUL; eltype=Float64, num_th, disp_std=false)
            pruned, rep = O5PrunedBasis._prune_segment(raw, n, L)
            push!(spaces, pruned); push!(diagnostics, rep); push!(ident, length(spaces)); continue
        end
        charge = part == 1 ? q1 : q2
        y = ys[part]
        # A and B with zero charge and the same y have identical local content (as in o5_v0.0.2)
        key = (charge, y)
        if part == 2 && haskey(built, key) && q1 == q2 == 0
            push!(ident, built[key]); push!(diagnostics, (shared_with_part=1,)); continue
        end
        if y === nothing
            raw = BuildSegSpace(2n, original, Baseline.segment_qns(n, part), GetLzLpTerms(n, 2),
                                zero(Terms), [0.0], Baseline.MODUL; eltype=Float64, num_th, disp_std=false)
            info = (reflection=nothing,)
        else
            charge == 0 || throw(ArgumentError("Y$part requires Q$part = 0"))
            raw, info = _reflected_segment(n, part, original, y; num_th)
            info = merge(info, (reflection=y,))
        end
        pruned, rep = O5PrunedBasis._prune_segment(raw, n, L)
        push!(spaces, pruned); push!(diagnostics, merge(rep, info))
        built[key] = length(spaces); push!(ident, length(spaces))
        GC.gc()
    end
    sgsp = [spaces[i] for i in ident]
    ident_seg = ident == [1, 1, 2] ? [1, 1, 2] : [1, 2, 3]
    return (; n, q1, q2, parity, y1, y2, target_L=L, spaces=sgsp, ident_seg, diagnostics)
end

build_reflected_space(seg) = BuildCompSpace(seg.spaces, Int64[seg.n, 0, seg.q1, seg.q2, seg.parity], 2seg.target_L; disp_std=false)

# ---------------------------------------------------------------------------- G1 (Tcc exchange.jl)

struct ExchangeSector
    dim::Int
    sigma::Int
    first::Vector{Int32}
    second::Vector{Int32}
    c::Vector{Int8}
end
Base.length(x::ExchangeSector) = length(x.first)

"""
Index/sign map of X on a three-segment CompSpace whose A and B parts are the same SegSpace
object: X e_i = sgn[i] e_{perm[i]}.

Not FuzzifiED.PermFirstSecondSegs: that routine reshapes a channel as (d_C, d_B, d_A) and
permutes axes (2,1,3), i.e. it swaps the B and C multiplet indices; it is correct only for two
segments (found here: X^2 != 1 at N6).  Here the A and B multiplet axes (2 and 3 of the
column-major (d_C, d_B, d_A) layout used by CompOperator) are exchanged.  Sign: the CG symmetry
(-1)^(l_A + l_B - j_AB) times the fermion reordering sign (-1)^(N_A N_B); only even N_A (Q1 = Q2
even, e.g. the neutral blocks) is supported, where the latter is +1.
"""
function exchange_map(cpsp)
    cpsp.np == 3 || error("three segments expected")
    cpsp.sgsp[1] === cpsp.sgsp[2] || error("exchange needs identical A and B segment spaces")
    D = cpsp.dim
    D < 2^31 || error("dimension too large for Int32 maps")
    sg = cpsp.sgsp
    lookup = Dict(Tuple(cpsp.idsec[:, i]) => i for i in axes(cpsp.idsec, 2))
    perm = zeros(Int32, D); sgn = zeros(Int8, D)
    mdim(p, sec, l2) = (il = sg[p].l_lookup[sec][l2]; sg[p].ptr_st[sec][il+1] - sg[p].ptr_st[sec][il])
    for isec in axes(cpsp.idsec, 2)
        ids = cpsp.idsec[:, isec]
        all(iseven, (sg[1].sec[1, ids[1]], sg[2].sec[1, ids[2]])) || error("odd segment particle number: exchange sign not implemented")
        jsec = lookup[(ids[2], ids[1], ids[3])]
        chj = Dict((c[1, 1], c[1, 2], c[2, 2], c[1, 3], c[2, 3]) => k for (k, c) in enumerate(cpsp.chs[jsec]))
        for (ich, c) in enumerate(cpsp.chs[isec])
            lA, lB, jAB = c[1, 1], c[1, 2], c[2, 2]
            jch = chj[(lB, lA, jAB, c[1, 3], c[2, 3])]
            s = isodd((lA + lB - jAB) ÷ 2) ? -1 : 1
            dA = mdim(1, ids[1], lA); dB = mdim(2, ids[2], lB); dC = mdim(3, ids[3], c[1, 3])
            i0 = cpsp.ptr_st[isec][ich] - 1; j0 = cpsp.ptr_st[jsec][jch] - 1
            cpsp.ptr_st[isec][ich+1] - 1 - i0 == dA * dB * dC || error("channel dimension mismatch")
            for a in 1:dA, b in 1:dB, cc in 1:dC
                i = i0 + cc + dC * (b - 1) + dC * dB * (a - 1)        # (c, b, a), c fastest
                j = j0 + cc + dC * (a - 1) + dC * dA * (b - 1)        # target: A' = old B, B' = old A
                perm[i] = j; sgn[i] = s
            end
        end
    end
    for i in 1:D
        j = perm[i]
        (j != 0 && perm[j] == i && sgn[i] * sgn[j] == 1) || error("exchange map is not an involution")
    end
    perm, sgn
end

function ExchangeSector(perm::Vector{Int32}, sgn::Vector{Int8}, sigma::Int)
    sigma in (1, -1) || error("sigma must be +-1")
    D = length(perm); f = Int32[]; s = Int32[]; c = Int8[]
    for i in 1:D
        j = perm[i]
        if j == i
            sgn[i] == sigma && (push!(f, i); push!(s, 0); push!(c, 1))
        elseif i < j
            push!(f, i); push!(s, j); push!(c, Int8(sigma * sgn[i]))
        end
    end
    ExchangeSector(D, sigma, f, s, c)
end

function sector_reduce!(r::AbstractVector{T}, x::ExchangeSector, v::AbstractVector{T}) where T
    h = T(1 / sqrt(2))
    @inbounds Threads.@threads for k in eachindex(x.first)
        i = x.first[k]; j = x.second[k]
        r[k] = j == 0 ? v[i] : h * (v[i] + x.c[k] * v[j])
    end
    r
end

function sector_expand!(v::AbstractVector{T}, x::ExchangeSector, r::AbstractVector{T}) where T
    h = T(1 / sqrt(2)); fill!(v, zero(T))
    @inbounds Threads.@threads for k in eachindex(x.first)
        i = x.first[k]; j = x.second[k]
        if j == 0
            v[i] = r[k]
        else
            v[i] = h * r[k]; v[j] = x.c[k] * h * r[k]
        end
    end
    v
end

"""r -> reduce(A * expand(r)) with persistent full-length buffers (A: any mul!-able action)."""
struct ReducedAction{A}
    action::A
    sector::ExchangeSector
    xbuf::Vector{Float64}
    ybuf::Vector{Float64}
end
ReducedAction(a, x::ExchangeSector) = ReducedAction(a, x, zeros(x.dim), zeros(x.dim))
Base.size(r::ReducedAction) = (length(r.sector), length(r.sector))
Base.size(r::ReducedAction, k::Int) = length(r.sector)
Base.eltype(::ReducedAction) = Float64
function LinearAlgebra.mul!(out::AbstractVector{Float64}, r::ReducedAction, v::AbstractVector{Float64})
    sector_expand!(r.xbuf, r.sector, v)
    mul!(r.ybuf, r.action, r.xbuf)
    sector_reduce!(out, r.sector, r.ybuf)
end
(r::ReducedAction)(v::AbstractVector) = mul!(similar(v), r, v)

end # module

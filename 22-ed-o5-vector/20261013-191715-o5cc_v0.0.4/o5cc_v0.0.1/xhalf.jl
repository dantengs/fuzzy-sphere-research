# v0.0.4: segment exchange X inside the operator.
# For an X-symmetric input (X x = sigma x) the output y = H x is X-symmetric too, so only one
# representative of every exchange pair is needed: y_{perm(i)} = sigma sgn(i) y_i.  Every prepared
# tensor task writes one whole composite channel; X maps channels to channels, so the tasks whose
# destination channel is the upper member of a pair (perm(i) < i) are dropped.  Self-mapped
# channels (same sector pair, l_A = l_B) keep all their tasks.  The reduced-space projection then
# needs only representatives:  r_k = y_i (fixed point)  or  sqrt(2) y_i (pair, i = first(k)).

"""Prepared action restricted to tasks/scalars whose destination is canonical (perm[i] >= i)."""
function xhalf_prepared(p::PreparedAction{T}, perm::Vector{Int32}) where T
    keep(i) = perm[i] >= i
    tasks = [t for t in p.tasks if keep(first(t.destination))]
    # a channel is either wholly canonical, wholly upper, or self-mapped (then first index is canonical)
    sd = Int[]; ss = Int[]; sv = T[]
    for k in eachindex(p.scalar_coefficient)
        keep(p.scalar_destination[k]) || continue
        push!(sd, p.scalar_destination[k]); push!(ss, p.scalar_source[k]); push!(sv, p.scalar_coefficient[k])
    end
    PreparedAction{T}(p.destination_dimension, p.source_dimension, tasks, sd, ss, sv,
                      similar(p.work1), similar(p.work2), similar(p.work3),
                      length(tasks), length(sv), p.coalesced_scalars, p.recoupling_cutoff)
end

"""Check that every channel is wholly canonical, wholly upper, or self-mapped (task ranges respect X)."""
function xhalf_check(p::PreparedAction, perm::Vector{Int32})
    for t in p.tasks
        d = t.destination
        up = count(i -> perm[i] < i, d)
        (up == 0 || up == length(d) || all(i -> perm[i] in d, d)) || return false
    end
    true
end

"""Reduced action r -> P_sigma H P_sigma r using a half (canonical-destination) action."""
struct XReducedAction{A}
    half::A
    sector::ExchangeSector
    xbuf::Vector{Float64}
    ybuf::Vector{Float64}
end
XReducedAction(a, s::ExchangeSector) = XReducedAction(a, s, zeros(s.dim), zeros(s.dim))
Base.size(r::XReducedAction) = (length(r.sector), length(r.sector))
Base.size(r::XReducedAction, k::Int) = length(r.sector)
Base.eltype(::XReducedAction) = Float64
function LinearAlgebra.mul!(out::AbstractVector{Float64}, r::XReducedAction, v::AbstractVector{Float64})
    sector_expand!(r.xbuf, r.sector, v)
    mul!(r.ybuf, r.half, r.xbuf)
    s = r.sector; y = r.ybuf; h = sqrt(2.0)
    @inbounds Threads.@threads for k in eachindex(s.first)
        out[k] = s.second[k] == 0 ? y[s.first[k]] : h * y[s.first[k]]
    end
    out
end
(r::XReducedAction)(v::AbstractVector) = mul!(similar(v), r, v)

"""Penalty in the reduced space with two half actions (H, C2)."""
struct XPenalty{A,B}
    H::A
    C::B
    lambda::Float64
    c::Float64
    t::Vector{Float64}
end
XPenalty(H, C, l, c) = XPenalty(H, C, Float64(l), Float64(c), zeros(size(H, 1)))
Base.size(a::XPenalty) = size(a.H); Base.size(a::XPenalty, k::Int) = size(a.H, k)
function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::XPenalty, x::AbstractVector{Float64})
    mul!(y, a.H, x); mul!(a.t, a.C, x)
    @. y += a.lambda * (a.t - a.c * x)
    y
end
(a::XPenalty)(x::AbstractVector) = mul!(similar(x), a, x)

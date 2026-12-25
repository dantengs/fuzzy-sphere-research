# v0.0.6: streaming, task-parallel assembly of the prepared tensor action.
#
# o5_v0.0.6 assembles a full CompOperator first: one dense nch_i x nch_j 9j matrix per (channel d,
# sector pair) -- about 97% zeros -- and only then prepare_action() turns the nonzero entries into
# tensor tasks.  v0.0.2 measured that this mat9j array, alive together with the prepared tasks, sets
# the process peak (N9 stress baseline 22.6 GiB vs 7.3 GiB of final H+C2 actions).
#
# Here the 9j factor of every (target channel, source channel) pair is computed on the fly with the
# frozen vendor arithmetic (BigFloat d9j, same product order, same signed-zero handling, same
# fermion sign, same cutoff sqrt(eps)) and turned into a task immediately; no mat9j is stored.
# Work is partitioned by DESTINATION composite channel, so threads never write the same output and
# the result is already grouped for the action.  Tasks are compact isbits records that refer to the
# segment reduced matrices through a shared table (no boxed task objects).
# Optional `keep`: a predicate on the destination channel (used by the v0.0.4 X-half reduction, so
# upper-half channels are neither assembled nor stored).

module O5ccStreaming

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra
const d9j = FuzzifiED.SO3lver.d9j

export build_streaming_action, StreamAction

@inline triangle(a, b, c) = abs(a - b) <= c <= a + b && iseven(a + b + c)
@inline allowed9(k) = triangle(k[1], k[2], k[3]) && triangle(k[4], k[5], k[6]) &&
    triangle(k[7], k[8], k[9]) && triangle(k[1], k[4], k[7]) &&
    triangle(k[2], k[5], k[8]) && triangle(k[3], k[6], k[9])

struct CTask                     # isbits, 40 bytes
    d0::Int32
    dlen::Int32
    s0::Int32
    slen::Int32
    coef::Float64
    a::Int32
    b::Int32
    c::Int32
    nf::UInt8
end

struct Chunk
    tasks::Vector{CTask}
    si::Vector{Int32}            # scalar (1x1x1) entries: destination, source, coefficient
    sj::Vector{Int32}
    sv::Vector{Float64}
end

struct StreamAction
    dim_d::Int                   # destination (target) dimension
    dim_s::Int
    chunks::Vector{Chunk}        # destination-disjoint
    table::Vector{Matrix{Float64}}
    scratch::Vector{NTuple{3,Vector{Float64}}}
    stats::Dict{String,Any}
end
Base.size(a::StreamAction) = (a.dim_d, a.dim_s)
Base.size(a::StreamAction, k::Int) = k == 1 ? a.dim_d : a.dim_s
Base.eltype(::StreamAction) = Float64

"""Matrix table of all segment reduced blocks + per-SegOperator offsets."""
function _table(sgop)
    table = Matrix{Float64}[]; zero_flag = Bool[]; base = IdDict{Any,Vector{Int}}()
    empty = zeros(0, 0)
    for op in sgop
        haskey(base, op) && continue
        offs = Int[]
        for M in op.elmat
            push!(offs, length(table))
            for k in eachindex(M)
                if isassigned(M, k)
                    push!(table, M[k]); push!(zero_flag, all(iszero, M[k]))
                else
                    push!(table, empty); push!(zero_flag, true)
                end
            end
        end
        base[op] = offs
    end
    length(table) < typemax(Int32) || error("matrix table too large for Int32 ids")
    table, zero_flag, base
end

function build_streaming_action(source::CompSpace{T}, target::CompSpace{T}, cpd, sgop;
                                keep=nothing, workers::Int=Threads.nthreads(),
                                cache_entries::Int=200_000) where T
    T === Float64 || error("Float64 only")
    source.np == target.np == 3 || error("three segments required")
    nd = length(cpd); size(sgop) == (3, nd) || error("segment operator array")
    max(source.dim, target.dim) < typemax(Int32) || error("dimension too large for Int32")
    t0 = time()
    # ---- connectivity (identical to cached_rectangular), inverted to destination sectors
    nsource = size(source.idsec, 2); ntarget = size(target.idsec, 2)
    lookup = Dict(ntuple(p -> target.idsec[p, i], 3) => i for i in 1:ntarget)
    incoming = [Tuple{Int,Int,NTuple{3,Int}}[] for _ in 1:ntarget]      # (d, jsec, (el_A,el_B,el_C))
    for d in 1:nd, jsec in 1:nsource
        ids = view(source.idsec, :, jsec)
        ranges = ntuple(p -> sgop[p, d].colptr[ids[p]]:sgop[p, d].colptr[ids[p]+1]-1, 3)
        for item in Iterators.product(ranges...)
            key = ntuple(p -> sgop[p, d].rowid[item[p]], 3)
            isec = get(lookup, key, 0); isec == 0 && continue
            push!(incoming[isec], (d, jsec, item))
        end
    end
    table, zflag, base = _table(sgop)
    cutoff = sqrt(eps(Float64))
    coeffs = [Float64(real(c.coeff)) for c in cpd]
    all(c -> abs(imag(c.coeff)) <= 1e-14 * max(1, abs(c.coeff)), cpd) || error("complex channel coefficient")
    exact_zero = BigFloat(0)
    # ---- work items: destination channels (isec, ich)
    items = [(isec, ich) for isec in 1:ntarget for ich in eachindex(target.chs[isec])
             if target.ptr_st[isec][ich] < target.ptr_st[isec][ich+1] && (keep === nothing || keep(isec, ich))]
    chunks = Vector{Chunk}(undef, length(items))
    nw = max(1, min(workers, length(items)))
    next = Threads.Atomic{Int}(0)
    maxes = [zeros(Int, 3) for _ in 1:nw]
    counters = [zeros(Int, 4) for _ in 1:nw]     # 9j misses, hits, selection zeros, cutoff drops
    @sync for w in 1:nw
        Threads.@spawn begin
            cache = Dict{NTuple{9,Int},BigFloat}()
            mx = maxes[w]; cnt = counters[w]
            while true
                it = Threads.atomic_add!(next, 1) + 1
                it > length(items) && break
                isec, ich = items[it]
                tasks = CTask[]; si = Int32[]; sj = Int32[]; sv = Float64[]
                chi = target.chs[isec][ich]
                idseci = view(target.idsec, :, isec)
                il = ntuple(p -> target.sgsp[p].l_lookup[idseci[p]][chi[1, p]], 3)
                irange = target.ptr_st[isec][ich]:target.ptr_st[isec][ich+1]-1
                for (d, jsec, item) in incoming[isec]
                    chh = cpd[d].ch
                    opar = ntuple(p -> mod(cpd[d].sec[1, p], 2), 3)
                    idsecj = view(source.idsec, :, jsec)
                    spar = ntuple(p -> mod(source.sgsp[p].sec[1, idsecj[p]], 2), 3)
                    fsign = mod(spar[1] * (opar[2] + opar[3]) + spar[2] * opar[3], 2)
                    for jch in eachindex(source.chs[jsec])
                        jrange = source.ptr_st[jsec][jch]:source.ptr_st[jsec][jch+1]-1
                        isempty(jrange) && continue
                        chj = source.chs[jsec][jch]
                        k2 = (chj[2, 1], chj[1, 2], chj[2, 2], chh[2, 1], chh[1, 2], chh[2, 2], chi[2, 1], chi[1, 2], chi[2, 2])
                        k3 = (chj[2, 2], chj[1, 3], chj[2, 3], chh[2, 2], chh[1, 3], chh[2, 3], chi[2, 2], chi[1, 3], chi[2, 3])
                        if !(allowed9(k2) && allowed9(k3))
                            cnt[3] += 1; continue            # exact zero: dropped by |f9| < cutoff in prepare
                        end
                        fac = 1                               # vendor starting value and product order
                        for (p, key) in ((2, k2), (3, k3))
                            value = get(cache, key, nothing)
                            if value === nothing
                                value = float(d9j(key...)); cnt[1] += 1
                                length(cache) < cache_entries && (cache[key] = value)
                            else
                                cnt[2] += 1
                            end
                            fac = fac * value * sqrt((chj[2, p] + 1) * (chh[2, p] + 1) * (chi[2, p-1] + 1) * (chi[1, p] + 1))
                        end
                        f9 = Float64(fsign == 1 ? -fac : fac)
                        abs(f9) < cutoff && (cnt[4] += 1; continue)
                        coefficient = coeffs[d] * f9
                        coefficient == 0 && continue
                        jl = ntuple(p -> source.sgsp[p].l_lookup[idsecj[p]][chj[1, p]], 3)
                        idm = ntuple(p -> begin
                                op = sgop[p, d]; M = op.elmat[item[p]]
                                base[op][item[p]] + LinearIndices(M)[il[p], jl[p]]
                            end, 3)
                        any(i -> zflag[i], idm) && continue
                        mats = ntuple(p -> table[idm[p]], 3)
                        prod(size(a, 1) for a in mats) == length(irange) || error("destination tensor dimensions mismatch")
                        prod(size(a, 2) for a in mats) == length(jrange) || error("source tensor dimensions mismatch")
                        nont = Int32[]
                        for p in 1:3
                            if size(mats[p]) == (1, 1)
                                coefficient *= mats[p][1, 1]
                            else
                                push!(nont, Int32(idm[p]))
                            end
                        end
                        coefficient == 0 && continue
                        nf = length(nont)
                        if nf == 0
                            push!(si, Int32(first(irange))); push!(sj, Int32(first(jrange))); push!(sv, coefficient)
                            continue
                        end
                        a = nont[1]; b = nf >= 2 ? nont[2] : Int32(0); c = nf == 3 ? nont[3] : Int32(0)
                        push!(tasks, CTask(Int32(first(irange)), Int32(length(irange)), Int32(first(jrange)),
                                           Int32(length(jrange)), coefficient, a, b, c, UInt8(nf)))
                        mx[3] = max(mx[3], length(irange))
                        A = table[a]
                        if nf == 2
                            B = table[b]; mx[1] = max(mx[1], size(B, 1) * size(A, 2))
                        elseif nf == 3
                            B = table[b]; C = table[c]
                            mx[1] = max(mx[1], size(C, 1) * size(B, 2) * size(A, 2))
                            mx[2] = max(mx[2], size(C, 1) * size(B, 1) * size(A, 2))
                        end
                    end
                end
                chunks[it] = Chunk(tasks, si, sj, sv)
            end
        end
    end
    mxs = [maximum(x[k] for x in maxes) for k in 1:3]
    scratch = [(zeros(max(mxs[1], 1)), zeros(max(mxs[2], 1)), zeros(max(mxs[3], 1))) for _ in 1:workers]
    csum = reduce(+, counters)
    stats = Dict{String,Any}("seconds" => time() - t0, "chunks" => length(chunks),
        "tasks" => sum(length(ch.tasks) for ch in chunks; init=0),
        "scalars" => sum(length(ch.sv) for ch in chunks; init=0), "table_entries" => length(table),
        "d9j_misses" => csum[1], "d9j_hits" => csum[2], "selection_zeros" => csum[3], "cutoff_drops" => csum[4],
        "kept_destination_channels" => length(items), "workers" => nw)
    StreamAction(target.dim, source.dim, chunks, table, scratch, stats)
end

@inline function _apply!(y, t::CTask, x, table, w1, w2, w3)
    src = view(x, t.s0:t.s0+t.slen-1)
    res = view(w3, 1:t.dlen)
    A = table[t.a]
    if t.nf == 1
        mul!(res, A, src)
    elseif t.nf == 2
        B = table[t.b]
        m1, n1 = size(A); m2, n2 = size(B)
        inter = reshape(view(w1, 1:m2*n1), m2, n1)
        mul!(inter, B, reshape(src, n2, n1))
        mul!(reshape(res, m2, m1), inter, transpose(A))
    else
        B = table[t.b]; C = table[t.c]
        m1, n1 = size(A); m2, n2 = size(B); m3, n3 = size(C)
        first = reshape(view(w1, 1:m3*n2*n1), m3, n2 * n1)
        mul!(first, C, reshape(src, n3, n2 * n1))
        second = reshape(view(w2, 1:m3*m2*n1), m3, m2, n1)
        for col in 1:n1
            mul!(view(second, :, :, col), view(first, :, (col-1)*n2+1:col*n2), transpose(B))
        end
        mul!(reshape(res, m3 * m2, m1), reshape(second, m3 * m2, n1), transpose(A))
    end
    off = t.d0 - 1; cf = t.coef
    @inbounds for k in 1:t.dlen
        y[off+k] += cf * res[k]
    end
    nothing
end

function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::StreamAction, x::AbstractVector{Float64})
    length(x) == a.dim_s && length(y) == a.dim_d || throw(DimensionMismatch())
    fill!(y, 0.0)
    next = Threads.Atomic{Int}(0)
    @sync for w in eachindex(a.scratch)
        Threads.@spawn begin
            w1, w2, w3 = a.scratch[w]
            while true
                it = Threads.atomic_add!(next, 1) + 1
                it > length(a.chunks) && break
                ch = a.chunks[it]
                @inbounds for k in eachindex(ch.sv)
                    y[ch.si[k]] += ch.sv[k] * x[ch.sj[k]]
                end
                for t in ch.tasks
                    _apply!(y, t, x, a.table, w1, w2, w3)
                end
            end
        end
    end
    y
end
(a::StreamAction)(x::AbstractVector) = mul!(similar(x, a.dim_d), a, x)

end # module

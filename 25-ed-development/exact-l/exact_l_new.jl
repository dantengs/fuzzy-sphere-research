# Native six-flavour angular tensor assembly. All Wigner arguments are doubled.
# Selected local-tower/projection functions are individually attributed below;
# no donor module, launcher, certificate or runtime include is retained.
# Local-tower functions retain the MIT notice in LICENSE.FuzzySphereLDiag.
module NativeO5
using LinearAlgebra, SparseArrays
using FuzzySphereCore.AngularMomentum: phase, triangle, cg, ninej
const NF=6
const NFLAVOURS=6
const _phase=phase
const _triangle_values=(a,b)->abs(a-b):2:a+b

mutable struct Orbit
    N::Int
    two_j::Int
    blocks::Dict{Int,Dict{Int,Vector{Int}}}
    hw::Dict{Int,Dict{Int,Matrix{Float64}}}
    rmes::Dict{Any,Any}
    components::Dict{Any,Matrix{Float64}}
end
Orbit(N)=Orbit(N,N-1,Dict(),Dict(),Dict(),Dict())
block_dim(orb,n,M)=length(get(blocks(orb,n),M,Int[]))
# Function-level adaptation: O5ExactLAngular.jl :: apply_ops
function apply_ops(state::Int, ops)
    sign = 1
    for i in length(ops):-1:1
        dagger, orbital = ops[i]
        bit = 1 << orbital
        occupied = state & bit != 0
        (dagger == occupied) && return 0, 0
        sign *= isodd(count_ones(state & (bit - 1))) ? -1 : 1
        state = dagger ? state | bit : state & ~bit
    end
    return state, sign
end


# Function-level adaptation: O5ExactLAngular.jl :: blocks
function blocks(orb::Orbit, n::Int)
    get!(orb.blocks, n) do
        out = Dict{Int,Vector{Int}}()
        if n == 0
            out[0] = [0]
            return out
        end
        mask = (1 << n) - 1
        limit = 1 << orb.N
        while mask < limit
            two_M = 0
            bits = mask
            while bits != 0
                k = trailing_zeros(bits)
                two_M += 2k - orb.two_j
                bits &= bits - 1
            end
            push!(get!(() -> Int[], out, two_M), mask)
            # Gosper's hack: next integer with the same popcount
            low = mask & -mask
            ripple = mask + low
            mask = ripple | (((mask ⊻ ripple) >> 2) ÷ low)
        end
        foreach(sort!, values(out))
        out
    end
end


# Function-level adaptation: O5ExactLAngular.jl :: block_operator
function block_operator(orb::Orbit, terms, n_in, two_M_in, n_out, two_M_out)
    source = get(blocks(orb, n_in), two_M_in, Int[])
    target = get(blocks(orb, n_out), two_M_out, Int[])
    index = Dict(s => i for (i, s) in enumerate(target))
    matrix = zeros(length(target), length(source))
    for (column, state) in enumerate(source)
        for (coefficient, ops) in terms
            out, sign = apply_ops(state, ops)
            if sign != 0
                row = get(index, out, 0)
                row != 0 && (matrix[row, column] += sign * coefficient)
            end
        end
    end
    return matrix
end


# Function-level adaptation: O5ExactLAngular.jl :: robust_nullspace
function robust_nullspace(A::Matrix{Float64})
    F = try
        svd(A; full = true)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        svd(A; full = true, alg = LinearAlgebra.QRIteration())
    end
    tol = maximum(size(A)) * eps(Float64) *
          (isempty(F.S) ? 1.0 : first(F.S))
    rank = count(>(tol), F.S)
    return F.V[:, rank+1:end]
end


# Function-level adaptation: O5ExactLAngular.jl :: hw
# _hw_value is the pure per-n computation; hw memoizes it. The split lets the
# parallel assembly prewarm missing n in private storages before workers read.
function _hw_value(orb::Orbit, n::Int)
    out = Dict{Int,Matrix{Float64}}()
    jj = 0.25 * orb.two_j * (orb.two_j + 2)
    for (two_M, states) in sort(collect(blocks(orb, n)); by = first)
        two_M < 0 && continue
        d_up = block_dim(orb, n, two_M + 2)
        length(states) == d_up && continue
        if d_up == 0
            out[two_M] = Matrix{Float64}(I, length(states), length(states))
        else
            terms = [(sqrt(jj - 0.25 * (2k - orb.two_j) *
                                (2k - orb.two_j + 2)),
                      [(true, k + 1), (false, k)])
                     for k in 0:orb.N-2]
            raising = block_operator(orb, terms, n, two_M, n, two_M + 2)
            out[two_M] = robust_nullspace(raising)
        end
    end
    out
end
function hw(orb::Orbit, n::Int)
    get!(orb.hw, n) do
        _hw_value(orb, n)
    end
end


# Function-level adaptation: O5ExactLAngular.jl :: t_terms
function t_terms(N, two_lam, two_mu)
    two_j = N - 1
    out = Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k1 in 0:N-1
        two_m1 = 2k1 - two_j
        two_m2 = two_m1 - two_mu
        k2 = (two_m2 + two_j) ÷ 2
        (0 <= k2 < N && iseven(two_m2 + two_j)) || continue
        value = cg(two_j, two_m1, two_j, -two_m2, two_lam, two_mu) *
                phase((two_j + two_m2) ÷ 2)
        value != 0 && push!(out, (value, [(true, k1), (false, k2)]))
    end
    return out
end


# Function-level adaptation: O5ExactLAngular.jl :: pair_create_terms
function pair_create_terms(N, two_J0, two_mu)
    two_j = N - 1
    out = Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k1 in 0:N-1
        two_m1 = 2k1 - two_j
        two_m2 = two_mu - two_m1
        k2 = (two_m2 + two_j) ÷ 2
        (0 <= k2 < N && k1 != k2 && iseven(two_m2 + two_j)) || continue
        value = sqrt(0.5) * cg(two_j, two_m1, two_j, two_m2, two_J0, two_mu)
        value != 0 && push!(out, (value, [(true, k1), (true, k2)]))
    end
    return out
end


# Function-level adaptation: O5ExactLAngular.jl :: pair_y_terms
function pair_y_terms(N, two_J0, two_nu)
    two_j = N - 1
    sign = phase((two_J0 - two_nu) ÷ 2)
    out = Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k3 in 0:N-1
        two_m3 = 2k3 - two_j
        two_m4 = -two_nu - two_m3
        k4 = (two_m4 + two_j) ÷ 2
        (0 <= k4 < N && k3 != k4 && iseven(two_m4 + two_j)) || continue
        value = sign * sqrt(0.5) *
                cg(two_j, two_m3, two_j, two_m4, two_J0, -two_nu)
        value != 0 && push!(out, (value, [(false, k4), (false, k3)]))
    end
    return out
end


# Function-level adaptation: O5ExactLAngular.jl :: stretched
function stretched(orb::Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)
    abs(two_Jp - two_J) <= two_k <= two_Jp + two_J || return nothing
    hw_in = get(hw(orb, n_in), two_J, nothing)
    hw_out = get(hw(orb, n_out), two_Jp, nothing)
    (hw_in === nothing || hw_out === nothing) && return nothing
    op = block_operator(orb, terms, n_in, two_J, n_out, two_Jp)
    matrix = hw_out' * (op * hw_in)
    c = cg(two_J, two_J, two_k, two_Jp - two_J, two_Jp, two_Jp)
    return matrix .* (sqrt(two_Jp + 1.0) / c)
end


# Function-level adaptation: O5ExactLAngular.jl :: t_coefficient_matrix
function t_coefficient_matrix(N, two_lam, two_mu)
    matrix = zeros(N, N)
    for (value, ops) in t_terms(N, two_lam, two_mu)
        matrix[ops[1][2]+1, ops[2][2]+1] += value
    end
    return matrix
end


multiplets(orb,n)=Dict(j=>size(V,2) for (j,V) in hw(orb,n))

# _local_rme_value is the pure computation behind local_rme; the parallel
# assembly fills the rmes cache through it in worker-private storages.
function _local_rme_value(orb,kind,n,k,jo,ji)
    q=jo-ji
    if kind==:t
        terms=t_terms(orb.N,k,q); nout=n
    elseif kind==:pair_create
        terms=pair_create_terms(orb.N,k,q); nout=n+2
    elseif kind==:pair_annih
        terms=pair_y_terms(orb.N,k,q); nout=n-2
    elseif kind==:create
        m=(q+orb.two_j)÷2
        0<=m<orb.N || return nothing
        terms=[(1.,[(true,m)])]; nout=n+1
    elseif kind==:annih
        m=(-q+orb.two_j)÷2
        0<=m<orb.N || return nothing
        terms=[(phase((orb.two_j-q)÷2),[(false,m)])]; nout=n-1
    else
        error("unknown local tensor $kind")
    end
    0<=nout<=orb.N || return nothing
    stretched(orb,terms,n,ji,nout,jo,k)
end
function local_rme(orb,kind,n,k,jo,ji)
    get!(orb.rmes,(kind,n,k,jo,ji)) do
        _local_rme_value(orb,kind,n,k,jo,ji)
    end
end

struct PathState
    occupation::NTuple{6,Int}
    two_j::NTuple{6,Int}
    couplings::NTuple{4,Int}
    alpha::NTuple{6,Int}
end

function occupations(N,q1,q2,parity)
    result=NTuple{6,Int}[]
    for a in 0:N,b in 0:N-a,c in 0:N-a-b,d in 0:N-a-b-c,e in 0:N-a-b-c-d
        f=N-a-b-c-d-e
        a-b==q1 && c-d==q2 && mod(a+b+c+d+e,2)==parity || continue
        push!(result,(a,b,c,d,e,f))
    end
    result
end

function paths(orb,L,q1,q2,parity)
    towers=[multiplets(orb,n) for n in 0:orb.N]
    states=PathState[]
    for occ in occupations(orb.N,q1,q2,parity)
        lists=ntuple(f->sort!(collect(keys(towers[occ[f]+1]))),6)
        for js in Iterators.product(lists...)
            for j12 in _triangle_values(js[1],js[2]),j34 in _triangle_values(js[3],js[4]),
                j1234 in _triangle_values(j12,j34),j56 in _triangle_values(js[5],js[6])
                triangle(j1234,j56,2L) || continue
                for aa in Iterators.product(ntuple(f->1:towers[occ[f]+1][js[f]],6)...)
                    push!(states,PathState(occ,js,(j12,j34,j1234,j56),aa))
                end
            end
        end
    end
    states
end

function decode(term)
    raw=[(term.cstr[i]==1,mod(term.cstr[i+1]-1,6)+1,div(term.cstr[i+1]-1,6))
         for i in 1:2:length(term.cstr)]
    inversions=sum((raw[i][2]>raw[j][2] for i in 1:length(raw) for j in i+1:length(raw));init=0)
    groups=ntuple(_->Tuple{Bool,Int}[],6)
    for (dagger,f,m) in raw
        push!(groups[f],(dagger,m))
    end
    (;coefficient=ComplexF64(term.coeff)*phase(inversions),groups)
end
_nonempty_flavours(term)=Tuple(f for f in 1:6 if !isempty(term.groups[f]))
# Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_slots
function _pair_slots(N::Int)
    slots = Tuple{Int,Int}[]
    for a in 0:N-1, b in a+1:N-1
        push!(slots, (a, b))
    end
    return slots, Dict(pair => i for (i, pair) in enumerate(slots))
end


# Function-level adaptation: O5NativeExactLFullCPU.jl :: _canonical_pair
@inline function _canonical_pair(a::Int, b::Int, index)
    a == b && return (0, 0)
    a < b ? (index[(a, b)], 1) : (index[(b, a)], -1)
end


# Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_vector
function _pair_vector(N::Int, terms, index)
    result = zeros(length(index))
    for (value, ops) in terms
        length(ops) == 2 || error("pair tensor contains a non-pair string")
        slot, sign = _canonical_pair(ops[1][2], ops[2][2], index)
        slot == 0 || (result[slot] += sign * value)
    end
    return result
end


# Function-level adaptation: O5NativeRankOne.jl :: _local_kind
@inline function _local_kind(ops)
    pattern = Tuple(first(op) for op in ops)
    pattern == (true, false) && return :t
    pattern == (true,) && return :create
    pattern == (false,) && return :annih
    pattern == (true, true) && return :pair_create
    pattern == (false, false) && return :pair_annih
    error("rank-one term has unsupported local string $pattern")
end


# Function-level adaptation: O5NativeRankOne.jl :: _local_dimension
@inline function _local_dimension(N::Int, kind::Symbol)
    kind === :t && return N * N
    (kind === :create || kind === :annih) && return N
    (kind === :pair_create || kind === :pair_annih) &&
        return length(first(_pair_slots(N)))
    error("unknown local tensor kind $kind")
end


# Function-level adaptation: O5NativeRankOne.jl :: _raw_local_slot
function _raw_local_slot(N::Int, kind::Symbol, ops)
    if kind === :t
        length(ops) == 2 && ops[1][1] && !ops[2][1] ||
            error("invalid one-body string")
        return ops[1][2] + 1 + ops[2][2] * N, 1
    elseif kind === :create || kind === :annih
        length(ops) == 1 || error("invalid odd one-particle string")
        return ops[1][2] + 1, 1
    else
        _, pair_index = _pair_slots(N)
        length(ops) == 2 || error("invalid pair string")
        return _canonical_pair(ops[1][2], ops[2][2], pair_index)
    end
end


# Function-level adaptation: O5NativeRankOne.jl :: _channel_target
function _channel_target(N::Int, decoded, signature)
    active, kinds = signature.active, signature.kinds
    dimensions = Tuple(_local_dimension(N, kind) for kind in kinds)
    strides = accumulate(*, (1, dimensions[1:end-1]...))
    target = zeros(ComplexF64, prod(dimensions))
    count = 0
    for term in decoded
        _channel_signature(term) == signature || continue
        slots = Int[]
        sign = 1
        for (f, kind) in zip(active, kinds)
            slot, local_sign = _raw_local_slot(N, kind, term.groups[f])
            slot == 0 && continue
            push!(slots, slot)
            sign *= local_sign
        end
        length(slots) == length(active) || continue
        linear = 1 + sum((slots[i] - 1) * strides[i] for i in eachindex(slots))
        target[linear] += sign * term.coefficient
        count += 1
    end
    return target, count
end


# Function-level adaptation: O5NativeRankOne.jl :: _rank_candidates
@inline function _rank_candidates(N::Int, kind::Symbol)
    kind === :t && return 0:2:2(N - 1)
    (kind === :create || kind === :annih) && return (N - 1,)
    (kind === :pair_create || kind === :pair_annih) && return 0:2:2(N - 1)
    error("unknown local tensor kind $kind")
end


# Function-level adaptation: O5NativeRankOne.jl :: _local_component
function _local_component(N::Int, kind::Symbol, two_k::Int, two_q::Int)
    if kind === :t
        return vec(t_coefficient_matrix(N, two_k, two_q))
    elseif kind === :create
        out = zeros(Float64, N)
        orbital = (two_q + N - 1) ÷ 2
        0 <= orbital < N && (out[orbital + 1] = 1.0)
        return out
    elseif kind === :annih
        out = zeros(Float64, N)
        orbital = (-two_q + N - 1) ÷ 2
        0 <= orbital < N &&
            (out[orbital + 1] = _phase((N - 1 - two_q) ÷ 2))
        return out
    else
        _, pair_index = _pair_slots(N)
        terms = kind === :pair_create ?
            pair_create_terms(N, two_k, two_q) :
            pair_y_terms(N, two_k, two_q)
        return _pair_vector(N, terms, pair_index)
    end
end


# Function-level adaptation: O5NativeRankOne.jl :: _occupation_delta
@inline function _occupation_delta(kind::Symbol)
    kind === :t && return 0
    kind === :create && return 1
    kind === :annih && return -1
    kind === :pair_create && return 2
    kind === :pair_annih && return -2
    error("unknown tensor kind $kind")
end


# Function-level adaptation: O5NativeRankOne.jl :: _destination_occupation
function _destination_occupation(input::NTuple{NF,Int}, signature)
    return ntuple(f -> begin
        index = findfirst(==(f), signature.active)
        input[f] + (index === nothing ? 0 : _occupation_delta(signature.kinds[index]))
    end, NF)
end


function _channel_signature(term)
    active=_nonempty_flavours(term)
    (;active,kinds=Tuple(_local_kind(term.groups[f]) for f in active))
end

function node_profiles(leaf,rank)
    result=NTuple{5,Int}[]
    for a in _triangle_values(leaf[1],leaf[2]), b in _triangle_values(leaf[3],leaf[4]),
        c in _triangle_values(a,b), d in _triangle_values(leaf[5],leaf[6])
        triangle(c,d,rank) && push!(result,(a,b,c,d,rank))
    end
    result
end

function tree_weight(leaf,nodes,qs,mu)
    a=qs[1]+qs[2]; b=qs[3]+qs[4]; c=a+b; d=qs[5]+qs[6]
    c+d==mu || return 0.
    k12,k34,k1234,k56,k=nodes
    cg(leaf[1],qs[1],leaf[2],qs[2],k12,a)*
    cg(leaf[3],qs[3],leaf[4],qs[4],k34,b)*
    cg(k12,a,k34,b,k1234,c)*cg(leaf[5],qs[5],leaf[6],qs[6],k56,d)*
    cg(k1234,c,k56,d,k,mu)
end

function profile_vector(N,signature,leaf,nodes,mu)
    active,kinds=signature.active,signature.kinds
    result=zeros(prod(_local_dimension(N,k) for k in kinds))
    for aq in Iterators.product(Tuple(-leaf[f]:2:leaf[f] for f in active)...)
        sum(aq)==mu || continue
        qs=ntuple(f->(i=findfirst(==(f),active); isnothing(i) ? 0 : aq[i]),6)
        weight=tree_weight(leaf,nodes,qs,mu)
        abs(weight)<1e-15 && continue
        vectors=[_local_component(N,k,leaf[f],qs[f]) for (f,k) in zip(active,kinds)]
        component=length(vectors)==1 ? vectors[1] : reduce(kron,reverse(vectors))
        result .+= weight.*component
    end
    result
end

function project_channel(N,decoded,signature,rank,mu)
    target,_=_channel_target(N,decoded,signature)
    norm(target)<1e-13 && return nothing
    active,kinds=signature.active,signature.kinds
    columns=Vector{Vector{Float64}}(); profiles=Tuple{NTuple{6,Int},NTuple{5,Int}}[]
    for ar in Iterators.product(Tuple(_rank_candidates(N,k) for k in kinds)...)
        leaf=ntuple(f->(i=findfirst(==(f),active);isnothing(i) ? 0 : ar[i]),6)
        for nodes in node_profiles(leaf,rank)
            column=profile_vector(N,signature,leaf,nodes,mu)
            norm(column)>1e-12 || continue
            push!(columns,column);push!(profiles,(leaf,nodes))
        end
    end
    isempty(columns) && error("operator is outside the specified tensor rank $rank")
    design=hcat(columns...)
    fit=design\target
    residual=norm(design*fit-target)
    residual<1e-10*max(norm(target),1) || error("tensor coefficient reconstruction defect $residual")
    keep=findall(>(1e-12),abs.(fit))
    (;signature,profiles=profiles[keep],coefficients=fit[keep],residual)
end

function project_terms(orb,terms,rank;mu=0)
    decoded=decode.(terms)
    constants=zero(ComplexF64); localpairs=zeros(ComplexF64,6)
    rest=Any[]
    for t in decoded
        active=_nonempty_flavours(t)
        if isempty(active)
            rank==0 || error("constant in nonscalar operator")
            constants+=t.coefficient
        elseif length(active)==1 && length(t.groups[first(active)])==4
            # C2 has total-number squares on a single flavour. Their normal-
            # ordered part is a scalar identity in the two-particle tower.
            rank==0 || error("general single-flavour four-body tensor not supplied")
        else
            push!(rest,t)
        end
    end
    for f in 1:6
        localterms=[(t.coefficient,t.groups[f]) for t in decoded
                    if _nonempty_flavours(t)==(f,) && length(t.groups[f])==4]
        isempty(localterms) && continue
        all(Tuple(first.(ops))==(true,true,false,false) &&
            ops[1][2]+ops[2][2]==ops[3][2]+ops[4][2] for (_,ops) in localterms) ||
            error("local quartic must conserve particle number and magnetic weight")
        all(abs(imag(c))<1e-12 for (c,_) in localterms) || error("complex local number-square")
        realterms=[(real(c),ops) for (c,ops) in localterms]
        coefficient=nothing
        for m in keys(blocks(orb,2))
            A=block_operator(orb,realterms,2,m,2,m)
            isempty(A) && continue
            isnothing(coefficient) && (coefficient=A[1,1])
            norm(A-coefficient*I)<1e-10 || error("local quartic is not a number polynomial")
        end
        localpairs[f]=isnothing(coefficient) ? 0. : coefficient
    end
    signatures=unique(_channel_signature(t) for t in rest)
    channels=Any[]
    for signature in signatures
        c=project_channel(orb.N,rest,signature,rank,mu)
        isnothing(c) || push!(channels,c)
    end
    (;channels,constants,localpairs,rank)
end

function node_factor(cache,a,b,c,d,e,f,g,h,i)
    get!(cache,(a,b,c,d,e,f,g,h,i)) do
        sqrt((c+1.)*(i+1.)*(f+1.))*ninej(a,b,c,d,e,f,g,h,i)
    end
end

function angular(cache,out,input,leaf,nodes,active,Li,Lo)
    for f in 1:6
        triangle(out.two_j[f],input.two_j[f],leaf[f]) || return 0.
    end
    for f in 1:4
        triangle(out.couplings[f],input.couplings[f],nodes[f]) || return 0.
    end
    triangle(2Li,2Lo,nodes[5]) || return 0.
    ji,jo=input.two_j,out.two_j; ci,co=input.couplings,out.couplings
    spectator=prod(sqrt(jo[f]+1.) for f in 1:6 if !(f in active);init=1.)
    a=node_factor(cache,ji[1],ji[2],ci[1],leaf[1],leaf[2],nodes[1],jo[1],jo[2],co[1])
    a==0 && return 0.
    b=node_factor(cache,ji[3],ji[4],ci[2],leaf[3],leaf[4],nodes[2],jo[3],jo[4],co[2])
    b==0 && return 0.
    c=node_factor(cache,ci[1],ci[2],ci[3],nodes[1],nodes[2],nodes[3],co[1],co[2],co[3])
    c==0 && return 0.
    d=node_factor(cache,ji[5],ji[6],ci[4],leaf[5],leaf[6],nodes[4],jo[5],jo[6],co[4])
    d==0 && return 0.
    root=node_factor(cache,ci[3],ci[4],2Li,nodes[3],nodes[4],nodes[5],co[3],co[4],2Lo)
    spectator*a*b*c*d*root/sqrt(2Lo+1.)
end

function signature(state,active)
    leaves=ntuple(f->f in active ? (-1,-1) : (state.two_j[f],state.alpha[f]),6)
    nodes=ntuple(4) do k
        subtree=((1,2),(3,4),(1,2,3,4),(5,6))[k]
        any(f->f in active,subtree) ? -1 : state.couplings[k]
    end
    (leaves,nodes)
end

function jw_sign(state,signature)
    odd=Tuple(f for (f,k) in zip(signature.active,signature.kinds) if k in (:create,:annih))
    _jw_sign(state,odd)
end
# Allocation-free JW parity for a precomputed tuple of odd-active flavours.
@inline function _jw_sign(state,odd)
    s=0
    for f in odd
        for g in 1:f-1
            s+=state.occupation[g]
        end
    end
    phase(s)
end

# Shared empty default: callers only iterate it, never mutate it.
const _NO_HITS=Int[]

function assemble(orb,cache,source,target,projected,Li,Lo,Mi,Mo)
    rank=projected.rank; q=Mo-Mi
    cgweight=cg(2Li,2Mi,rank,2q,2Lo,2Mo)
    abs(cgweight)<1e-15 && return spzeros(ComplexF64,length(target),length(source))
    rows=Int[];cols=Int[];vals=ComplexF64[]
    for channel in projected.channels
        sig=channel.signature; active=sig.active
        index=Dict{Any,Vector{Int}}()
        for (i,out) in enumerate(target)
            push!(get!(() -> Int[],index,(out.occupation,signature(out,active))),i)
        end
        for (ii,input) in enumerate(source)
            occ=_destination_occupation(input.occupation,sig)
            any(n->n<0 || n>orb.N,occ) && continue
            jw=jw_sign(input,sig)
            hits=get(index,(occ,signature(input,active)),_NO_HITS)
            hits===nothing && continue
            for oo in hits
                out=target[oo]; total=0.0+0.0im
                for ((leaf,nodes),coefficient) in zip(channel.profiles,channel.coefficients)
                    a=angular(cache,out,input,leaf,nodes,active,Li,Lo)
                    abs(a)<1e-15 && continue
                    value=coefficient*a
                    for (f,kind) in zip(active,sig.kinds)
                        R=local_rme(orb,kind,input.occupation[f],leaf[f],out.two_j[f],input.two_j[f])
                        if isnothing(R)
                            value=0.;break
                        end
                        value*=R[out.alpha[f],input.alpha[f]]
                        abs(value)<1e-15 && break
                    end
                    total+=value
                end
                abs(total)>1e-13 || continue
                push!(rows,oo);push!(cols,ii);push!(vals,jw*cgweight*total)
            end
        end
    end
    if rank==0 && Li==Lo && Mi==Mo
        index=Dict(s=>i for (i,s) in enumerate(target))
        for (i,s) in enumerate(source)
            j=get(index,s,0); j==0 && continue
            d=projected.constants+sum(projected.localpairs[f]*binomial(s.occupation[f],2) for f in 1:6)
            abs(d)>1e-13 || continue
            push!(rows,j);push!(cols,i);push!(vals,d)
        end
    end
    A=sparse(rows,cols,vals,length(target),length(source));droptol!(A,1e-13);A
end

# The existing assemble above is the serial reference. Parallel assembly shares
# frozen local RMEs and basis data; only a worker's new 9j values are private.
struct AssemblyNodeCache
    shared::Dict{NTuple{9,Int},Float64}
    added::Dict{NTuple{9,Int},Float64}
end
function node_factor(cache::AssemblyNodeCache,a,b,c,d,e,f,g,h,i)
    key=(a,b,c,d,e,f,g,h,i)
    haskey(cache.shared,key) && return cache.shared[key]
    node_factor(cache.added,a,b,c,d,e,f,g,h,i)
end

# Each worker computes an independent subset of items into a private
# dictionary; the shared cache is merged only after the @sync barrier, so no
# shared dictionary is mutated while other workers are reading it.
function _private_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)
    storages=[Dict{Any,Any}() for _ in 1:workers]
    @sync for worker in 1:workers
        Threads.@spawn for i in worker:workers:length(items)
            item=items[i]
            storages[worker][item]=compute(item)
        end
    end
    for storage in storages
        merge!(merge_into,storage)
    end
    merge_into
end

function assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads())
    workers=min(num_th,Threads.nthreads())
    # A target bucket fixes every inactive leaf and inactive intermediate node.
    # Identical active sets share the same read-only index across tensor channels.
    actives=Any[]
    for channel in projected.channels
        active=channel.signature.active
        active in actives || push!(actives,active)
    end
    indices=Dict{Any,Dict{Any,Vector{Int}}}()
    if workers>1 && length(target)>=workers && !isempty(actives)
        # Build per-active-set target tables chunk-parallel; chunk vectors
        # concatenate in index order, matching the serial construction exactly.
        chunks=workers
        bounds=[fld(i*length(target),chunks)+1 for i in 0:chunks]
        partial=Vector{Dict{Any,Dict{Any,Vector{Int}}}}(undef,chunks)
        @sync for c in 1:chunks
            Threads.@spawn begin
                local_indices=Dict{Any,Dict{Any,Vector{Int}}}()
                for active in actives
                    table=Dict{Any,Vector{Int}}()
                    for i in bounds[c]:bounds[c+1]-1
                        out=target[i]
                        push!(get!(() -> Int[],table,(out.occupation,signature(out,active))),i)
                    end
                    local_indices[active]=table
                end
                partial[c]=local_indices
            end
        end
        for active in actives
            table=Dict{Any,Vector{Int}}()
            for c in 1:chunks
                for (key,vec) in partial[c][active]
                    append!(get!(() -> Int[],table,key),vec)
                end
            end
            indices[active]=table
        end
    else
        for active in actives
            table=Dict{Any,Vector{Int}}()
            for (i,out) in enumerate(target)
                push!(get!(() -> Int[],table,(out.occupation,signature(out,active))),i)
            end
            indices[active]=table
        end
    end
    channels=map(projected.channels) do channel
        active=channel.signature.active
        kinds=channel.signature.kinds
        # Per-channel constants for the column loop: occupation deltas and the
        # JW-parity flavours, avoiding per-column closures and comprehensions.
        deltas=ntuple(f->(i=findfirst(==(f),active);isnothing(i) ? 0 : _occupation_delta(kinds[i])),6)
        jw=Tuple(f for (f,k) in zip(active,kinds) if k in (:create,:annih))
        (;channel,index=indices[active],deltas,jw)
    end
    incoming=[Set((s.occupation[f],s.two_j[f]) for s in source) for f in 1:6]
    outgoing=[Dict{Int,Set{Int}}() for _ in 1:6]
    for s in target,f in 1:6
        push!(get!(() -> Set{Int}(),outgoing[f],s.occupation[f]),s.two_j[f])
    end
    keys=Set{Tuple{Symbol,Int,Int,Int,Int}}()
    for channel in projected.channels
        for (f,kind) in zip(channel.signature.active,channel.signature.kinds)
            ranks=unique(profile[1][f] for profile in channel.profiles)
            for (n,ji) in incoming[f]
                nout=n+_occupation_delta(kind)
                haskey(outgoing[f],nout) || continue
                for k in ranks,jo in outgoing[f][nout]
                    triangle(jo,ji,k) && push!(keys,(kind,n,k,jo,ji))
                end
            end
        end
    end
    # Tower (hw) caches must be complete before workers start; missing n are
    # computed in private storages and merged. This must precede the local RME
    # fill because stretched()/block_operator() read hw and blocks.
    missing_hw=[n for n in 0:orb.N if !haskey(orb.hw,n)]
    if !isempty(missing_hw)
        # blocks(orb,n) is a per-n get!; prewarm serially so workers only read.
        for n in 0:orb.N
            blocks(orb,n)
        end
        if workers>1 && length(missing_hw)>1
            _private_parallel_fill!(orb.hw,n->_hw_value(orb,n),missing_hw,workers)
        else
            for n in missing_hw
                orb.hw[n]=_hw_value(orb,n)
            end
        end
    end
    # All potentially used local entries, including exact-zero/nothing entries,
    # are computed before any worker starts. Workers never call local_rme/get!.
    keylist=collect(keys)
    if workers>1 && length(keylist)>1
        _private_parallel_fill!(orb.rmes,key->_local_rme_value(orb,key...),keylist,workers)
    else
        for key in keylist
            local_rme(orb,key...)
        end
    end
    channels
end

function assemble_columns(orb,cache,source,target,projected,channels,Li,Lo,cgweight,columns,diagonal)
    rows=Int[];cols=Int[];vals=ComplexF64[]
    firstcolumn=first(columns)
    for entry in channels
        channel=entry.channel; index=entry.index
        sig=channel.signature; active=sig.active
        deltas=entry.deltas; jwflavours=entry.jw
        for ii in columns
            input=source[ii]
            occ=input.occupation .+ deltas
            any(n->n<0 || n>orb.N,occ) && continue
            jw=_jw_sign(input,jwflavours)
            hits=get(index,(occ,signature(input,active)),_NO_HITS)
            hits===nothing && continue
            for oo in hits
                out=target[oo]; total=0.0+0.0im
                for ((leaf,nodes),coefficient) in zip(channel.profiles,channel.coefficients)
                    a=angular(cache,out,input,leaf,nodes,active,Li,Lo)
                    abs(a)<1e-15 && continue
                    value=coefficient*a
                    for (f,kind) in zip(active,sig.kinds)
                        R=orb.rmes[(kind,input.occupation[f],leaf[f],out.two_j[f],input.two_j[f])]
                        if isnothing(R)
                            value=0.;break
                        end
                        value*=R[out.alpha[f],input.alpha[f]]
                        abs(value)<1e-15 && break
                    end
                    total+=value
                end
                abs(total)>1e-13 || continue
                push!(rows,oo);push!(cols,ii-firstcolumn+1);push!(vals,jw*cgweight*total)
            end
        end
    end
    if !isnothing(diagonal)
        for ii in columns
            s=source[ii];j=get(diagonal,s,0);j==0 && continue
            d=projected.constants+sum(projected.localpairs[f]*binomial(s.occupation[f],2) for f in 1:6)
            abs(d)>1e-13 || continue
            push!(rows,j);push!(cols,ii-firstcolumn+1);push!(vals,d)
        end
    end
    # Raw triplets; the caller concatenates blocks and builds one sparse matrix.
    rows,cols,vals
end

function assemble_parallel(orb,cache,source,target,projected,Li,Lo,Mi,Mo;num_th=Threads.nthreads())
    rank=projected.rank
    cgweight=cg(2Li,2Mi,rank,2(Mo-Mi),2Lo,2Mo)
    (abs(cgweight)<1e-15 || isempty(source)) && return spzeros(ComplexF64,length(target),length(source))
    channels=assembly_inputs(orb,source,target,projected;num_th)
    diagonal=rank==0 && Li==Lo && Mi==Mo ? Dict(s=>i for (i,s) in enumerate(target)) : nothing
    workers=min(num_th,Threads.nthreads(),length(source))
    blocks=min(length(source),4workers)
    bounds=[fld(i*length(source),blocks)+1 for i in 0:blocks]
    triplets=Vector{Tuple{Vector{Int},Vector{Int},Vector{ComplexF64}}}(undef,blocks)
    caches=[AssemblyNodeCache(cache,Dict{NTuple{9,Int},Float64}()) for _ in 1:workers]
    # Tasks own disjoint column blocks and caches even if a task migrates between
    # Julia threads. No atomics, shared output accumulation, or full Orbit copies.
    @sync for worker in 1:workers
        Threads.@spawn begin
            for block in worker:workers:blocks
                columns=bounds[block]:bounds[block+1]-1
                triplets[block]=assemble_columns(orb,caches[worker],source,target,projected,
                    channels,Li,Lo,cgweight,columns,diagonal)
            end
        end
    end
    # Only after every read has finished can the reusable context cache grow.
    for localcache in caches
        merge!(cache,localcache.added)
    end
    # Disjoint column blocks: offset each block's local column indices back to
    # global ones, concatenate triplets and build one sparse matrix instead of
    # per-block sparse() plus hcat.
    rows=Int[];cols=Int[];vals=ComplexF64[]
    for b in eachindex(triplets)
        blockrows,blockcols,blockvals=triplets[b]
        append!(rows,blockrows)
        append!(cols,blockcols .+ (bounds[b]-1))
        append!(vals,blockvals)
    end
    A=sparse(rows,cols,vals,length(target),length(source));droptol!(A,1e-13);A
end
end # NativeO5

mutable struct ExactLContext
    N::Int
    terms::Any
    orbit::NativeO5.Orbit
    nodes::Dict{NTuple{9,Int},Float64}
    projected::Dict{Any,Any}
end
ExactLContext(N::Integer;terms=model_terms(N))=
    ExactLContext(N,terms,NativeO5.Orbit(N),Dict(),Dict())

struct ExactLSpace
    N::Int
    L::Int
    M::Int
    sector::Sector
    states::Vector{NativeO5.PathState}
    context::ExactLContext
end
Base.length(space::ExactLSpace)=length(space.states)

function build_exact_l_space(N::Integer;L=0,M=0,q1=0,q2=0,parity=0,
                             context=ExactLContext(N))
    3<=N<=62 || throw(ArgumentError("local Int64 occupation masks require 3≤N≤62"))
    0<=L && abs(M)<=L || throw(ArgumentError("require L≥0 and |M|≤L"))
    context.N==N || throw(DimensionMismatch("context has another N"))
    sector=Sector(q1,q2,parity,iseven(L) ? 1 : -1)
    states=NativeO5.paths(context.orbit,L,q1,q2,parity)
    ExactLSpace(N,L,M,sector,states,context)
end

function exact_operator(source::ExactLSpace,target::ExactLSpace,terms,rank;key=nothing,
                        parallel=Threads.nthreads()>1,num_th=Threads.nthreads())
    source.N==target.N || throw(DimensionMismatch("orbital counts differ"))
    source.context===target.context || throw(ArgumentError("use one shared ExactLContext for both spaces"))
    ctx=source.context
    projected=isnothing(key) ? NativeO5.project_terms(ctx.orbit,terms,2rank) :
        get!(() -> NativeO5.project_terms(ctx.orbit,terms,2rank),ctx.projected,key)
    num_th>=1 || throw(ArgumentError("num_th must be positive"))
    if parallel && num_th>1 && Threads.nthreads()>1
        return NativeO5.assemble_parallel(ctx.orbit,ctx.nodes,source.states,target.states,projected,
                      source.L,target.L,source.M,target.M;num_th)
    end
    NativeO5.assemble(ctx.orbit,ctx.nodes,source.states,target.states,projected,
                      source.L,target.L,source.M,target.M)
end

function prepare_exact_l(N::Integer;L=0,M=0,q1=0,q2=0,parity=0,
                         context=ExactLContext(N),terms=context.terms,
                         parallel=Threads.nthreads()>1,num_th=Threads.nthreads())
    space=build_exact_l_space(N;L,M,q1,q2,parity,context)
    matrices=map((:density,:gradient,:field)) do k
        A=exact_operator(space,space,getproperty(terms,k),0;key=(:hamiltonian,k),parallel,num_th)
        isreal(A) ? real.(A) : A
    end
    family=AffineFamily(matrices,theta->[1.,-theta.U1,theta.h1])
    C2=exact_operator(space,space,terms.C2,0;key=:C2,parallel,num_th)
    isreal(C2) && (C2=real.(C2))
    L2=spdiagm(0=>fill(Float64(L*(L+1)),length(space)))
    (;space,family,observables=(;L2,C2),terms,context)
end

function transition(source::ExactLSpace,target::ExactLSpace;channel=:field,l=1,m=0,
                    component=5,terms=source.context.terms,num_th=Threads.nthreads(),parallel=num_th>1)
    target.M==source.M+m || throw(ArgumentError("target M must equal source M+m"))
    0<=l<source.N && abs(m)<=l || throw(ArgumentError("invalid spherical component"))
    obs=channel==:field ? terms.field_obs : channel==:density ? terms.density_obs :
        channel==:vector && 1<=component<=5 ? terms.vector_obs[component] :
        throw(ArgumentError("unknown insertion channel"))
    # Project q=0 coefficients once; Wigner–Eckart generates every allowed q.
    t=SimplifyTerms(GetComponent(obs,l,0))
    exact_operator(source,target,t,l;key=(:insertion,channel,l,component),parallel,num_th)
end

# Observable of the k-th Lambda_z generator candidate (k=1,2,3), built on
# demand so streaming callers never hold all three at once.
function _generator_observable(source::ExactLSpace,k::Integer;terms=source.context.terms)
    if k==1
        terms.density_obs'*terms.density_obs
    elseif k==2
        lap=[Laplacian(v;norm_r2=Float64(source.N)) for v in terms.vector_obs]
        (terms.vector_obs'*lap+lap'*terms.vector_obs)/2
    elseif k==3
        terms.field_obs
    else
        throw(ArgumentError("generator candidate index must be 1, 2 or 3"))
    end
end

"""Assemble one Lambda_z generator candidate (k=1,2,3). Returns the same
matrix, with the same context cache entry, as the k-th element of
`generator_candidates`, but constructs only that candidate."""
function generator_candidate(source::ExactLSpace,target::ExactLSpace,k::Integer;
                             terms=source.context.terms,num_th=Threads.nthreads(),parallel=num_th>1)
    target.M==source.M || throw(ArgumentError("Lambda_z preserves M"))
    o=_generator_observable(source,k;terms)
    exact_operator(source,target,SimplifyTerms(GetComponent(o,1,0)),1;
                   key=(:generator,k),parallel,num_th)
end

"""Lazy stream of the three generator candidates: constructs candidate k only
when the iterator advances, so callers can assemble, use and release one
candidate at a time."""
function generator_candidate_stream(source::ExactLSpace,target::ExactLSpace;
                                    terms=source.context.terms,num_th=Threads.nthreads(),parallel=num_th>1)
    target.M==source.M || throw(ArgumentError("Lambda_z preserves M"))
    (generator_candidate(source,target,k;terms,num_th,parallel) for k in 1:3)
end

function generator_candidates(source::ExactLSpace,target::ExactLSpace;
                              terms=source.context.terms,num_th=Threads.nthreads(),parallel=num_th>1)
    target.M==source.M || throw(ArgumentError("Lambda_z preserves M"))
    [generator_candidate(source,target,k;terms,num_th,parallel) for k in 1:3]
end

export ExactLContext,ExactLSpace,build_exact_l_space,prepare_exact_l,exact_operator,
       generator_candidate,generator_candidate_stream

# Explicit magnetic expansion is an oracle/interoperability tool only. Native H
# and tensor assembly above never constructs it and never constructs an M basis.
function _tower_component(orb,n,j,m)
    get!(orb.components,(n,j,m)) do
        m==j && return NativeO5.hw(orb,n)[j]
        abs(m)<=j && iseven(j-m) || throw(ArgumentError("invalid tower component"))
        above=_tower_component(orb,n,j,m+2)
        jj=orb.two_j*(orb.two_j+2)/4
        terms=[(sqrt(jj-(2k-orb.two_j)*(2k-orb.two_j-2)/4),
                [(true,k-1),(false,k)]) for k in 1:orb.N-1]
        lower=NativeO5.block_operator(orb,terms,n,m+2,n,m)
        lower*above/sqrt((j+m+2)*(j-m)/4)
    end
end

function _path_components(state,L,M)
    j=state.two_j; a,b,c,d=state.couplings
    pairs(x,y,z)=[(mx,my,mx+my,NativeO5.cg(x,mx,y,my,z,mx+my))
                   for mx in -x:2:x for my in -y:2:y if abs(mx+my)<=z]
    result=Tuple{NTuple{6,Int},Float64}[]
    for (m1,m2,ma,ca) in pairs(j[1],j[2],a),
        (m3,m4,mb,cb) in pairs(j[3],j[4],b),
        (m5,m6,md,cd) in pairs(j[5],j[6],d)
        ma+mb+md==2M || continue
        value=ca*cb*cd*NativeO5.cg(a,ma,b,mb,c,ma+mb)*NativeO5.cg(c,ma+mb,d,md,2L,2M)
        abs(value)>1e-14 && push!(result,((m1,m2,m3,m4,m5,m6),value))
    end
    result
end

function _interleaved_configuration(masks,N)
    occupied=Int[]
    for f in 1:6,m in 0:N-1
        (masks[f]>>m)&1==1 && push!(occupied,6m+f-1)
    end
    inversions=sum((occupied[i]>occupied[j] for i in eachindex(occupied)
                    for j in i+1:length(occupied));init=0)
    mask=foldl(|,(Int(1)<<i for i in occupied);init=0)
    mask,NativeO5.phase(inversions)
end

"""Small-N exact CG isometry to a supplied FuzzifiED basis at the same M.
Rows use the supplied basis order, columns use native complete multiplicities.
No nullspace of a many-flavour M-scheme matrix is constructed.
"""
function exact_l_isometry(space::ExactLSpace,basis::FuzzifiED.Basis)
    basis.cfs.no==6space.N || throw(DimensionMismatch("basis orbital count"))
    orb=space.context.orbit
    index=Dict(Int(c)=>i for (i,c) in enumerate(basis.cfs.conf))
    rows=Int[];cols=Int[];vals=ComplexF64[]
    for (column,state) in enumerate(space.states)
        for (ms,cgweight) in _path_components(state,space.L,space.M)
            localblocks=ntuple(f->NativeO5.blocks(orb,state.occupation[f])[ms[f]],6)
            vectors=ntuple(f->_tower_component(orb,state.occupation[f],state.two_j[f],ms[f])[:,state.alpha[f]],6)
            indices=ntuple(f->findall(x->abs(x)>1e-14,vectors[f]),6)
            for selected in Iterators.product(indices...)
                coefficient=cgweight*prod(vectors[f][selected[f]] for f in 1:6)
                mask,sign=_interleaved_configuration(ntuple(f->localblocks[f][selected[f]],6),space.N)
                position=get(index,mask,0)
                position==0 && throw(ArgumentError("supplied basis omits native configuration"))
                row=basis.cfgr[position]
                row<1 && continue
                value=coefficient*sign*conj(basis.cffac[position])
                push!(rows,row);push!(cols,column);push!(vals,value)
            end
        end
    end
    U=sparse(rows,cols,vals,basis.dim,length(space));droptol!(U,1e-13);U
end
exact_l_isometry(space::ExactLSpace,mscheme::Space)=exact_l_isometry(space,mscheme.basis)
export exact_l_isometry

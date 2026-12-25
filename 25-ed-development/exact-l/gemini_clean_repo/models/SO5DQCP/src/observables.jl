# Native SO(5) observables in the (1,3)(2,4) four-tower coupling tree.
# No many-body magnetic basis is constructed by these production routines.
const SO5_GAMMAS = let
    x=ComplexF64[0 1;1 0]; y=ComplexF64[0 -im;im 0]; z=ComplexF64[1 0;0 -1]
    e=Matrix{ComplexF64}(I,2,2)
    (kron(e,x),kron(e,z),kron(x,y),kron(y,y),kron(z,y))
end
const SO5_CHARGES=((1,0),(0,1),(-1,0),(0,-1))
const GAMMA_PLUS=(SO5_GAMMAS[4]-im*SO5_GAMMAS[3])/sqrt(2)

"""Lightweight exact-L sector for observable intermediate states, without Hamiltonian assembly."""
function observable_sector(source::BlockLazySector;two_L=source.two_L,q1=source.q1,q2=source.q2)
    t=source.transition_sector.tower
    ch,dim=four_channels(t,two_L,q1,q2)
    groups,_=build_coupled_groups(ch,build_cluster_layouts(ch))
    emptytable=LazyTransitionTables(Dict(),Dict(),Dict(),Dict())
    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>i for (i,c) in enumerate(ch))
    lazy=LazyFourSector(source.N,q1,q2,two_L,dim,t,ch,lookup,emptytable,Pair{Int,Float64}[],Dict(),0.0)
    BlockLazySector(source.N,q1,q2,two_L,dim,ch,groups,BlockTask[],BlockTask[],BlockTask[],lazy)
end

function _leaf_observable(t,nout,Jout,nin,Jin,kind)
    if kind==:identity
        nout==nin && Jout==Jin || return nothing
        return sqrt(Jin+1.0)*Matrix{Float64}(I,multiplets(t,nin)[Jin],multiplets(t,nin)[Jin])
    elseif kind==:create
        nout==nin+1 || return nothing
        return rme_create1(t,nin,Jout,Jin)
    elseif kind==:annih
        nout==nin-1 || return nothing
        q=Jout-Jin; iseven(t.two_j-q) || return nothing
        m=(t.two_j-q)÷2; 0<=m<t.N || return nothing
        return stretched(t,[(Float64(phase((t.two_j-q)÷2)),[(false,m)])],nin,Jin,nout,Jout,t.two_j)
    end
    error("unknown leaf observable $kind")
end

function _cluster_bilinear(t,o,i,ka,kb,k)
    ra=ka==:identity ? 0 : t.two_j; rb=kb==:identity ? 0 : t.two_j
    a=_leaf_observable(t,o.na,o.Ja,i.na,i.Ja,ka); a===nothing && return nothing
    b=_leaf_observable(t,o.nb,o.Jb,i.nb,i.Jb,kb); b===nothing && return nothing
    w=ninej(i.Ja,i.Jb,i.Jc,ra,rb,k,o.Ja,o.Jb,o.Jc)
    abs(w)>1e-16 || return nothing
    sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0))*w*kron(a,b)
end

function _flavour_bilinear(source,target,f,g,k,scale;parallel=false)
    f!=g || return _density_reduced(source,target,k,ntuple(a->Float64(a==f),4),scale,parallel)
    positions=(1,3,2,4); pf=findfirst(==(f),positions); pg=findfirst(==(g),positions)
    kinds=ntuple(a->a==pf ? :create : a==pg ? :annih : :identity,4)
    same=(pf<=2)==(pg<=2)
    k13=same ? (pf<=2 ? k : 0) : source.N-1
    k24=same ? (pf>2 ? k : 0) : source.N-1
    # The tensor-product tree orders leaves 1,3,2,4. Swap the two spin-j factors
    # if annihilation precedes creation in that tree; JW parity is separate.
    swap=pf>pg ? phase((2(source.N-1)-k)÷2) : 1
    sl=build_cluster_layouts(source.channels); tl=build_cluster_layouts(target.channels)
    cache=Dict{Any,Matrix{Float64}}(); t=source.transition_sector.tower
    function block(ok,ik,ka,kb,r)
        get!(cache,(ok,ik,ka,kb,r)) do
            ol=tl[ok]; il=sl[ik]; B=zeros(ol.dim,il.dim)
            for o in ol.states,i in il.states
                R=_cluster_bilinear(t,o,i,ka,kb,r); R===nothing && continue
                a=ol.offsets[cluster_key(o)]; b=il.offsets[cluster_key(i)]
                @views B[a+1:a+size(R,1),b+1:b+size(R,2)] .+= R
            end
            B
        end
    end
    bs=NamedTuple[]
    byocc=Dict{NTuple{4,Int},Vector{Int}}()
    for (oi,o) in enumerate(target.groups); push!(get!(() -> Int[],byocc,o.key[1:4]),oi); end
    for (ii,i) in enumerate(source.groups)
        ni=i.key[1:4]; no=ntuple(a->ni[a]+(a==pf)-(a==pg),4)
        jw=phase(sum(ni[a] for a in 1:pg-1;init=0)+sum(ni[a] for a in 1:pf-1;init=0)-(pg<pf))
        for oi in get(byocc,no,Int[])
            o=target.groups[oi]
            R13=block(o.cluster13_key,i.cluster13_key,kinds[1],kinds[2],k13)
            R24=block(o.cluster24_key,i.cluster24_key,kinds[3],kinds[4],k24)
            maximum(abs,R13;init=0)>1e-14 && maximum(abs,R24;init=0)>1e-14 || continue
            w=sqrt((source.two_L+1.0)*(target.two_L+1.0)*(k+1.0))*
              ninej(i.key[5],i.key[6],source.two_L,k13,k24,k,o.key[5],o.key[6],target.two_L)
            abs(w)>1e-16 || continue
            push!(bs,(out_group=oi,in_group=ii,coefficient=Float64(scale*swap*jw*w),R13=R13,R24=R24))
        end
    end
    tensor_from_blocks(source,target,bs;two_rank=k,parallel)
end

"""Complex linear combination of native real actions, retaining all flavour phases."""
mutable struct ObservableWorkspace
    bx::Vector{Float64}
    by::Vector{Float64}
end

struct ObservableSum <: AbstractMatrix{ComplexF64}
    dims::Tuple{Int,Int}
    terms::Vector{Tuple{ComplexF64,Any}}
    ws::ObservableWorkspace
    ObservableSum(dims::Tuple{Int,Int}, terms::Vector{Tuple{ComplexF64,Any}}) =
        new(dims, terms, ObservableWorkspace(Float64[], Float64[]))
    ObservableSum(dims::Tuple{Int,Int}, terms::Vector{Tuple{ComplexF64,Any}}, ws::ObservableWorkspace) =
        new(dims, terms, ws)
end
Base.size(A::ObservableSum) = A.dims

# High-performance zero-allocation real-vector action
function LinearAlgebra.mul!(y::AbstractVector{T}, A::ObservableSum, x::AbstractVector{T}) where T<:Real
    fill!(y, zero(T))
    m, n = A.dims
    if length(A.ws.bx) != n
        A.ws.bx = zeros(Float64, n)
    end
    if length(A.ws.by) != m
        A.ws.by = zeros(Float64, m)
    end
    bx = A.ws.bx
    by = A.ws.by
    copyto!(bx, x)
    for (c, B) in A.terms
        mul!(by, B, bx)
        rc = real(c)
        if !iszero(rc)
            @inbounds @simd for i in 1:m
                y[i] += rc * by[i]
            end
        end
    end
    y
end

# Fallback for complex vectors
function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}, A::ObservableSum, x::AbstractVector{ComplexF64})
    fill!(y, zero(ComplexF64))
    m, n = A.dims
    if length(A.ws.bx) != n
        A.ws.bx = zeros(Float64, n)
    end
    if length(A.ws.by) != m
        A.ws.by = zeros(Float64, m)
    end
    bx = A.ws.bx
    by = A.ws.by
    
    # Real part pass
    xr = real.(x)
    copyto!(bx, xr)
    for (c, B) in A.terms
        mul!(by, B, bx)
        @inbounds for i in 1:m
            y[i] += c * by[i]
        end
    end
    
    # Imag part pass if present
    if any(!iszero, imag.(x))
        xi = imag.(x)
        copyto!(bx, xi)
        for (c, B) in A.terms
            mul!(by, B, bx)
            imc = im * c
            @inbounds for i in 1:m
                y[i] += imc * by[i]
            end
        end
    end
    y
end

Base.:*(A::ObservableSum, x::AbstractVector) = mul!(zeros(ComplexF64, size(A, 1)), A, x)
action_workspace(A::ObservableSum) = ObservableSum(A.dims, [(c, action_workspace(B)) for (c, B) in A.terms], ObservableWorkspace(zeros(Float64, A.dims[2]), zeros(Float64, A.dims[1])))

"""Bilinear ∑F[f,g] T^k_q(f,g), optionally reduced. Fixed-M phases follow t_terms.
Only the charge component connecting the supplied sectors is included.
"""
function bilinear_tensor(source::BlockLazySector, target::BlockLazySector, F::AbstractMatrix;
                         two_rank::Int=0, two_M_source::Int=source.two_L,
                         two_M_target::Int=target.two_L, reduced=false, parallel=false)
    size(F) == (4,4) || throw(ArgumentError("flavour matrix must be 4×4"))
    source.N == target.N || throw(ArgumentError("N mismatch"))
    0 <= two_rank <= 2(source.N - 1) && iseven(two_rank) || throw(ArgumentError("invalid rank"))
    scale = reduced ? 1.0 : cg(source.two_L, two_M_source, two_rank, two_M_target - two_M_source, target.two_L, two_M_target) / sqrt(target.two_L + 1.0)
    terms = Tuple{ComplexF64,Any}[]
    lock(BUILD_LOCK) do
        for f in 1:4, g in 1:4
            iszero(F[f,g]) && continue
            dq = SO5_CHARGES[f] .- SO5_CHARGES[g]
            (target.q1 - source.q1, target.q2 - source.q2) == dq || continue
            A = _flavour_bilinear(source, target, f, g, two_rank, scale; parallel)
            push!(terms, (ComplexF64(F[f,g]), A))
        end
    end
    ObservableSum((target.dim, source.dim), terms)
end

"""Physical global flavour charge B(F)=∑m c†[m,f] F[f,g] c[m,g]."""
function flavour_charge(source, target, F; parallel=false)
    bilinear_tensor(source, target, phase(source.N - 1) * sqrt(source.N) .* F; two_rank=0, parallel)
end

"""Gamma-vector bilinear. `:plus` has Δ(q1,q2)=(1,1); `2` is the neutral component."""
vector_tensor(source, target, component=2; kwargs...) = bilinear_tensor(source, target,
    component == :plus ? GAMMA_PLUS : component == :minus ? GAMMA_PLUS' : SO5_GAMMAS[component]; kwargs...)

mutable struct SO5CasimirWorkspace
    temp_k::Vector{Float64}
    term_n::Vector{Float64}
end

struct SO5Casimir <: AbstractMatrix{ComplexF64}
    dimension::Int
    terms::Vector{Tuple{Any,Any}}
    workspaces::Vector{SO5CasimirWorkspace}
    function SO5Casimir(dim::Int, terms::Vector{Tuple{Any,Any}})
        ws = [SO5CasimirWorkspace(zeros(Float64, size(t[1], 1)), zeros(Float64, dim)) for t in terms]
        new(dim, terms, ws)
    end
    function SO5Casimir(dim::Int, terms::Vector{Tuple{Any,Any}}, ws::Vector{SO5CasimirWorkspace})
        new(dim, terms, ws)
    end
end
Base.size(A::SO5Casimir) = (A.dimension, A.dimension)
LinearAlgebra.ishermitian(::SO5Casimir) = true

# Zero-allocation, fully multi-threaded Casimir action
function LinearAlgebra.mul!(y::AbstractVector{T}, A::SO5Casimir, x::AbstractVector{T}) where T<:Real
    fill!(y, zero(T))
    n = A.dimension
    num_terms = length(A.terms)
    num_terms == 0 && return y

    # Ensure thread workspaces are allocated once and bound to operator lifetime
    for idx in 1:num_terms
        forward, _ = A.terms[idx]
        k = size(forward, 1)
        ws = A.workspaces[idx]
        if length(ws.temp_k) != k
            ws.temp_k = zeros(Float64, k)
        end
        if length(ws.term_n) != n
            ws.term_n = zeros(Float64, n)
        end
    end

    # 1. Parallel execution across all independent Casimir generator terms
    Threads.@threads :dynamic for idx in 1:num_terms
        forward, backward = A.terms[idx]
        ws = A.workspaces[idx]
        # Forward pass (in-place)
        mul!(ws.temp_k, forward, x)
        # Backward pass (in-place)
        mul!(ws.term_n, backward, ws.temp_k)
    end

    # 2. Multi-threaded static chunk accumulation to output vector (0 contention)
    Threads.@threads :static for i in 1:n
        acc = zero(T)
        @inbounds for idx in 1:num_terms
            acc += A.workspaces[idx].term_n[i]
        end
        y[i] = acc
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}, A::SO5Casimir, x::AbstractVector{ComplexF64})
    fill!(y, zero(ComplexF64))
    n = A.dimension
    xr = real.(x)
    xi = imag.(x)
    yr = zeros(Float64, n)
    yi = zeros(Float64, n)
    mul!(yr, A, xr)
    mul!(yi, A, xi)
    @inbounds for i in 1:n
        y[i] = yr[i] + im * yi[i]
    end
    y
end

Base.:*(A::SO5Casimir, x::AbstractVector) = mul!(zeros(ComplexF64, size(A, 1)), A, x)
action_workspace(A::SO5Casimir) = SO5Casimir(A.dimension, [(action_workspace(f), action_workspace(b)) for (f, b) in A.terms])

"""C₂=∑a<b B(-i[Γa,Γb]/(4√2))²; vector=2, adjoint=3, traceless tensor=5."""
function so5_casimir(source::BlockLazySector; parallel=false)
    generators = [-im * (SO5_GAMMAS[a] * SO5_GAMMAS[b] - SO5_GAMMAS[b] * SO5_GAMMAS[a]) / (4sqrt(2)) for a in 1:5 for b in a+1:5]
    shifts = unique([SO5_CHARGES[f] .- SO5_CHARGES[g] for f in 1:4 for g in 1:4])
    terms = Tuple{Any,Any}[]
    for dq in shifts
        # Diagonalise the tiny flavour Gram matrix to remove duplicate root actions.
        parts = [vec([SO5_CHARGES[f] .- SO5_CHARGES[g] == dq ? T[f,g] : 0im for f in 1:4, g in 1:4]) for T in generators]
        V = Matrix{ComplexF64}(hcat(parts...)); ev = eigen(Hermitian(V * V'))
        maximum(real.(ev.values); init=0) > 1e-13 || continue
        target = observable_sector(source; q1=source.q1 + dq[1], q2=source.q2 + dq[2])
        target.dim == 0 && continue
        for a in eachindex(real.(ev.values))
            real.(ev.values)[a] > 1e-13 || continue
            F = reshape(sqrt(real.(ev.values)[a]) .* ev.vectors[:, a], 4, 4)
            push!(terms, (flavour_charge(source, target, F; parallel), flavour_charge(target, source, F'; parallel)))
        end
    end
    SO5Casimir(source.dim, terms)
end

# Spherical first moment of a spin-J coherent-state projector. In the convention
# ∫dΩ h(Ω)=H, ∫dΩ cosθ h(Ω) inserts Jz/(J+1). The ±1 components
# are spherical J±/sqrt(2), retaining their relative rotation signs.
function _pair_moment(K,Mout,Min)
    q=Mout-Min
    q==0 && return Min/(K+2.0)
    q==2 && return -sqrt((K-Min)*(K+Min+2)/8)/(K/2+1)
    q== -2 && return sqrt((K+Min)*(K-Min+2)/8)/(K/2+1)
    0.0
end

function _cluster_pair_moment(t,o,i,K)
    o.na==i.na && o.nb==i.nb && triangle(i.Jc,2,o.Jc) || return nothing
    q=o.Jc-i.Jc; abs(q)<=2 || return nothing
    we=cg(i.Jc,i.Jc,2,q,o.Jc,o.Jc)/sqrt(o.Jc+1.0)
    abs(we)>1e-15 || return nothing
    R=zeros(o.ma*o.mb,i.ma*i.mb)
    o.na>=1 && o.nb>=1 || return R
    for (Ja,ma) in multiplets(t,o.na-1),(Jb,mb) in multiplets(t,o.nb-1),Jl in abs(Ja-Jb):2:Ja+Jb
        low=ClusterState(o.na-1,o.nb-1,Ja,Jb,Jl,ma,mb)
        Ro=cluster_pair_create(t,o,low,K); Ri=cluster_pair_create(t,i,low,K)
        (Ro===nothing || Ri===nothing) && continue
        a=0.0
        for Ml in -Jl:2:Jl
            M1=o.Jc-Ml; M2=i.Jc-Ml
            abs(M1)<=K && abs(M2)<=K || continue
            a+=cg(Jl,Ml,K,M1,o.Jc,o.Jc)*cg(Jl,Ml,K,M2,i.Jc,i.Jc)*_pair_moment(K,M1,M2)
        end
        R .+= (a/(sqrt((o.Jc+1.0)*(i.Jc+1.0))*we)).*(Ro*Ri')
    end
    R
end

"""Generalized Pandya coefficients of the genuine two-particle local rank-one density."""
function _moment_pandya(N)
    j=N-1; K=2j; G=zeros(N,N,N,N)
    for a in 0:N-1,b in 0:N-1,c in 0:N-1,d in 0:N-1
        ma=2a-j; mb=2b-j; mc=2c-j; md=2d-j
        ma+mb==mc+md || continue
        G[a+1,c+1,b+1,d+1]=2cg(j,ma,j,mb,K,ma+mb)*cg(j,mc,j,md,K,mc+md)*_pair_moment(K,ma+mb,mc+md)
    end
    result=Tuple{Int,Int,Float64}[]; residual=copy(G)
    for ka in 0:2:2j,kb in 0:2:2j
        triangle(ka,kb,2) || continue
        B=zeros(size(G))
        for mu in -ka:2:ka
            abs(mu)<=kb || continue
            cc=cg(ka,mu,kb,-mu,2,0); abs(cc)>1e-15 || continue
            A=t_coefficient_matrix(N,ka,mu); C=t_coefficient_matrix(N,kb,-mu)
            for a in 1:N,c in 1:N,b in 1:N,d in 1:N; B[a,c,b,d]+=cc*A[a,c]*C[b,d]; end
        end
        n=sum(abs2,B); n>1e-20 || continue
        p=dot(vec(B),vec(G))/n
        abs(p)>1e-13 || continue
        push!(result,(ka,kb,p)); residual .-= p.*B
    end
    maximum(abs,residual)<3e-12 || error("rank-one Pandya residual $(maximum(abs,residual))")
    result
end

function _contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)
    source.N==target.N && (source.q1,source.q2)==(target.q1,target.q2) || throw(ArgumentError("contact moment preserves N and charges"))
    k=2; N=source.N; K=2(N-1); t=source.transition_sector.tower
    scale=cg(source.two_L,two_M_source,2,two_M_target-two_M_source,target.two_L,two_M_target)/sqrt(target.two_L+1.0)
    sl=build_cluster_layouts(source.channels); tl=build_cluster_layouts(target.channels)
    cache=Dict{Any,Matrix{Float64}}()
    function block(ok,ik,op,rank=0,active=:a)
        get!(cache,(ok,ik,op,rank,active)) do
            ol=tl[ok]; il=sl[ik]; B=zeros(ol.dim,il.dim)
            for o in ol.states,i in il.states
                R=op==:moment ? _cluster_pair_moment(t,o,i,K) : op==:create ? cluster_pair_create(t,o,i,K) :
                  op==:annih ? cluster_pair_annih(t,o,i,K) : op==:density ? cluster_density(t,o,i,rank,active) :
                  cluster_key(o)==cluster_key(i) ? sqrt(i.Jc+1.0)*Matrix{Float64}(I,i.ma*i.mb,i.ma*i.mb) : nothing
                R===nothing && continue
                a=ol.offsets[cluster_key(o)]; b=il.offsets[cluster_key(i)]
                @views B[a+1:a+size(R,1),b+1:b+size(R,2)] .+= R
            end
            B
        end
    end
    bs=NamedTuple[]
    function add(oi,ii,c,R13,R24,k13,k24)
        maximum(abs,R13;init=0)>1e-14 && maximum(abs,R24;init=0)>1e-14 || return
        i=source.groups[ii]; o=target.groups[oi]
        a=scale*c*sqrt((source.two_L+1.0)*(target.two_L+1.0)*3)*ninej(i.key[5],i.key[6],source.two_L,k13,k24,2,o.key[5],o.key[6],target.two_L)
        abs(a)>1e-15 && push!(bs,(out_group=oi,in_group=ii,coefficient=a,R13=R13,R24=R24))
    end
    pandya=kind==:density ? _moment_pandya(N) : Tuple{Int,Int,Float64}[]
    # Coupled pair tensor normalization from one nonzero magnetic component.
    paircoef=0.0
    for M in -K:2:K
        denom=cg(K,M,K,-M,2,0)*phase((K+M)÷2)
        abs(denom)>1e-14 || continue
        paircoef=_pair_moment(K,M,M)/denom; break
    end
    byocc=Dict{NTuple{4,Int},Vector{Int}}()
    for (oi,o) in enumerate(target.groups); push!(get!(() -> Int[],byocc,o.key[1:4]),oi); end
    for (ii,i) in enumerate(source.groups)
        for oi in get(byocc,i.key[1:4],Int[])
            o=target.groups[oi]
            c=kind==:density ? 2.0 : 1.0
            add(oi,ii,c,block(o.cluster13_key,i.cluster13_key,:moment),block(o.cluster24_key,i.cluster24_key,:identity),2,0)
            add(oi,ii,c,block(o.cluster13_key,i.cluster13_key,:identity),block(o.cluster24_key,i.cluster24_key,:moment),0,2)
            for (ka,kb,p) in pandya,a in (:a,:b),b in (:a,:b)
                add(oi,ii,p,block(o.cluster13_key,i.cluster13_key,:density,ka,a),block(o.cluster24_key,i.cluster24_key,:density,kb,b),ka,kb)
            end
        end
        if kind==:pair
            for direction in (-1,1)
                no=(i.key[1]+direction,i.key[2]+direction,i.key[3]-direction,i.key[4]-direction)
                for oi in get(byocc,no,Int[])
                    o=target.groups[oi]
                    # For reverse transfer, reversing the coupled factors contributes
                    # (-1)^(2J-1), required by spherical Hermitian conjugation.
                    c=direction==1 ? paircoef : phase(K-1)*paircoef
                    add(oi,ii,c,block(o.cluster13_key,i.cluster13_key,direction==1 ? :create : :annih),block(o.cluster24_key,i.cluster24_key,direction==1 ? :annih : :create),K,K)
                end
            end
        end
    end
    tensor_from_blocks(source,target,bs;two_rank=2,parallel)
end

"""Physical local-density candidates, normalized so their scalar integrals are
Hden + (2N-1)Ne/N and Hpair. Components are spherical coordinate moments
(cosθ for q=0), not a one-body proxy for the local Hamiltonian density.
The coordinates follow FuzzifiED density `mom_incr=true`: cosθ projects to
−Jz/(J+1) for the negative-monopole electron convention. For R²=N the
rank-one factor to `GetComponent(rho' * rho,1,q)` is
4π(2N−1)√(4π/3). FuzzifiED 1.3 pairing `mom_incr=false` must first be
mapped as (−1)^q GetComponent(pair' * pair,1,−q), including q reversal.
"""
function generator_candidates(source::BlockLazySector,target::BlockLazySector;
                              two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)
    lock(BUILD_LOCK) do
        den=_contact_moment(source,target,:density;two_M_source,two_M_target,parallel)
        pair=_contact_moment(source,target,:pair;two_M_source,two_M_target,parallel)
        # Projected-field contraction rho² = :rho²: + N rho/(4π).
        # Density t_10 is proportional to total orbital J; this term vanishes
        # between distinct L sectors but is retained for the general API.
        D=t_coefficient_matrix(source.N,2,0)
        orbital=collect(0:source.N-1).-((source.N-1)/2)
        conversion=dot(diag(D),orbital)/sum(abs2,D)/(0.5(source.N+1))
        one=density_tensor(source,target;two_rank=2,two_M_source,two_M_target,parallel)
        density=ObservableSum((target.dim,source.dim),[(-1.0+0im,den),(ComplexF64(-(2source.N-1)/source.N*conversion),one)])
        (names=("density_squared","symplectic_pair_squared"),density_squared=density,
         pair_squared=ObservableSum((target.dim,source.dim),[(-1.0+0im,pair)]),
         integral_density_shift_per_particle=(2source.N-1)/source.N,
         normalization="spherical coordinate moment; scalar integrals Hden + shift*Ne, Hpair")
    end
end

"""First spherical moment of rho² + V0 Δ†Δ in the Hamiltonian coupling convention."""
function hamiltonian_density_moment(source::BlockLazySector,target::BlockLazySector,V0::Real;kwargs...)
    candidates=generator_candidates(source,target;kwargs...)
    ObservableSum((target.dim,source.dim),vcat(candidates.density_squared.terms,
        [(ComplexF64(V0*c),A) for (c,A) in candidates.pair_squared.terms]))
end



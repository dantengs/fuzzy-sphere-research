module FourTowerDQCP

using LinearAlgebra

export FourChannel, ScalarTask, FourSector, FourOperator,
       PackedFourSector, PackedFourOperator, build_packed_sector,
       LazyFourSector, LazyFourOperator, build_lazy_sector,
       BlockLazySector, BlockLazyOperator, build_block_lazy_sector,
       four_channels, build_sector, dense_component, build_utree,
       read_fuzzified_terms, truth_matrix, directional_transfer_truth,
       literal_fuzzified_terms, truth_action, validate_n4, validate_n6,
       validate_n8, validate_block_lazy_equivalence, validate_n9

phase(n::Integer) = isodd(n) ? -1.0 : 1.0
triangle(a, b, c) = abs(a-b) <= c <= a+b && iseven(a+b+c)

# -----------------------------------------------------------------------------
# Doubled-argument Wigner algebra (MIT FuzzySphereLDiag convention)
# -----------------------------------------------------------------------------

const _LOGFACT = Float64[0.0]
function logfact(n::Integer)
    n < 0 && return Inf
    while length(_LOGFACT) <= n
        push!(_LOGFACT, _LOGFACT[end] + log(length(_LOGFACT)))
    end
    return _LOGFACT[n+1]
end
logfact(512)

function wigner3j(j1, j2, j3, m1, m2, m3)
    (m1+m2+m3 != 0 || abs(m1)>j1 || abs(m2)>j2 || abs(m3)>j3) && return 0.0
    (isodd(j1+j2+j3) || j3>j1+j2 || j3<abs(j1-j2)) && return 0.0
    parts = (j1+m1,j1-m1,j2+m2,j2-m2,j3+m3,j3-m3)
    any(isodd, parts) && return 0.0
    a,b,c = (j1+j2-j3)÷2,(j1-j2+j3)÷2,(-j1+j2+j3)÷2
    min(a,b,c) < 0 && return 0.0
    triangle_log = logfact(a)+logfact(b)+logfact(c)-logfact((j1+j2+j3)÷2+1)
    numerator = sum(logfact(p÷2) for p in parts)
    isodd(j1-j2-m3) && return 0.0
    prefactor = phase((j1-j2-m3)÷2)*exp(0.5*(triangle_log+numerator))
    zb,zc = (j1-m1)÷2,(j2+m2)÷2
    zd,ze = (j3-j2+m1)÷2,(j3-j1-m2)÷2
    total = 0.0
    for z in max(0,-zd,-ze):min(a,zb,zc)
        total += phase(z)*exp(-(logfact(z)+logfact(a-z)+logfact(zb-z)+
                                logfact(zc-z)+logfact(zd+z)+logfact(ze+z)))
    end
    prefactor*total
end

const _CG = Dict{NTuple{6,Int},Float64}()
function cg(j1,m1,j2,m2,J,M)
    m1+m2 == M || return 0.0
    get!(_CG,(j1,m1,j2,m2,J,M)) do
        phase((j1-j2+M)÷2)*sqrt(J+1.0)*wigner3j(j1,j2,J,m1,m2,-M)
    end
end

const _SIXJ = Dict{NTuple{6,Int},Float64}()
function sixj(j1,j2,j3,j4,j5,j6)
    get!(_SIXJ,(j1,j2,j3,j4,j5,j6)) do
        triangles = ((j1,j2,j3),(j1,j5,j6),(j4,j2,j6),(j4,j5,j3))
        all(t -> triangle(t...), triangles) || return 0.0
        logpref = 0.0
        for (a,b,c) in triangles
            logpref += 0.5*(logfact((a+b-c)÷2)+logfact((a-b+c)÷2)+
                            logfact((-a+b+c)÷2)-logfact((a+b+c)÷2+1))
        end
        lows = ((j1+j2+j3)÷2,(j1+j5+j6)÷2,(j4+j2+j6)÷2,(j4+j5+j3)÷2)
        highs = ((j1+j2+j4+j5)÷2,(j2+j3+j5+j6)÷2,(j3+j1+j6+j4)÷2)
        total = Rational{BigInt}(0)
        for t in maximum(lows):minimum(highs)
            den = BigInt(1)
            for low in lows; den *= factorial(big(t-low)); end
            for high in highs; den *= factorial(big(high-t)); end
            total += Rational{BigInt}((-1)^t*factorial(big(t+1)),den)
        end
        total == 0 && return 0.0
        sign(total)*exp(logpref+Float64(log(abs(numerator(total)))-log(denominator(total))))
    end
end

function ninej(a,b,c,d,e,f,g,h,i)
    lo=max(abs(a-i),abs(b-f),abs(d-h)); hi=min(a+i,b+f,d+h)
    lo>hi && return 0.0
    sum((x+1)*phase(x)*sixj(a,b,c,f,i,x)*sixj(d,e,f,b,x,h)*
        sixj(g,h,i,x,a,d) for x in lo:2:hi)
end

scalar_coef(j1o,j2o,j1i,j2i,L,k) =
    phase((j1i+j2o+L)÷2)*sixj(j1o,j2o,L,j2i,j1i,k)

# -----------------------------------------------------------------------------
# One tower: Slater blocks, highest weights, and leaf RMEs
# -----------------------------------------------------------------------------

function apply_ops(state::Int, ops)
    signv=1
    for i in length(ops):-1:1
        dagger,orbital=ops[i]; bit=1<<orbital; occupied=state&bit!=0
        dagger==occupied && return 0,0
        isodd(count_ones(state&(bit-1))) && (signv=-signv)
        state = dagger ? state|bit : state&~bit
    end
    state,signv
end

mutable struct Tower
    N::Int
    two_j::Int
    blocks_cache::Dict{Int,Dict{Int,Vector{Int}}}
    hw_cache::Dict{Int,Dict{Int,Matrix{Float64}}}
    state_cache::Dict{NTuple{3,Int},Matrix{Float64}}
    rme_t_cache::Dict{NTuple{4,Int},Union{Nothing,Matrix{Float64}}}
    rme_c_cache::Dict{NTuple{3,Int},Union{Nothing,Matrix{Float64}}}
    pair_scalar_cache::Dict{Any,Matrix{Float64}}
end
Tower(N)=Tower(N,N-1,Dict(),Dict(),Dict(),Dict(),Dict(),Dict())

function blocks(t::Tower,n::Int)
    get!(t.blocks_cache,n) do
        out=Dict{Int,Vector{Int}}()
        (n<0 || n>t.N) && return out
        if n==0; out[0]=[0]; return out; end
        mask=(1<<n)-1; limit=1<<t.N
        while mask<limit
            M=0; bits=mask
            while bits!=0
                k=trailing_zeros(bits); M += 2k-t.two_j; bits &= bits-1
            end
            push!(get!(() -> Int[],out,M),mask)
            low=mask&-mask; ripple=mask+low
            mask=ripple|(((mask⊻ripple)>>2)÷low)
        end
        foreach(sort!,values(out)); out
    end
end

blockdim(t,n,M)=length(get(blocks(t,n),M,Int[]))

function block_operator(t::Tower,terms,nin,Min,nout,Mout)
    src=get(blocks(t,nin),Min,Int[]); dst=get(blocks(t,nout),Mout,Int[])
    index=Dict(s=>i for (i,s) in enumerate(dst)); A=zeros(length(dst),length(src))
    for (col,state) in enumerate(src), (coef,ops) in terms
        output,sgn=apply_ops(state,ops); sgn==0 && continue
        row=get(index,output,0); row==0 || (A[row,col]+=sgn*coef)
    end
    A
end

function robust_nullspace(A::Matrix{Float64})
    F=svd(A;full=true); scale=isempty(F.S) ? 1.0 : first(F.S)
    tol=maximum(size(A))*eps(Float64)*max(scale,1.0); rank=count(>(tol),F.S)
    F.V[:,rank+1:end]
end

function highest_weights(t::Tower,n::Int)
    get!(t.hw_cache,n) do
        out=Dict{Int,Matrix{Float64}}(); jj=0.25*t.two_j*(t.two_j+2)
        for (M,states) in sort(collect(blocks(t,n));by=first)
            M<0 && continue; dup=blockdim(t,n,M+2); length(states)==dup && continue
            if dup==0
                out[M]=Matrix{Float64}(I,length(states),length(states))
            else
                terms=[(sqrt(jj-0.25*(2k-t.two_j)*(2k-t.two_j+2)),
                        [(true,k+1),(false,k)]) for k in 0:t.N-2]
                out[M]=robust_nullspace(block_operator(t,terms,n,M,n,M+2))
            end
        end
        out
    end
end
multiplets(t,n)=Dict(J=>size(U,2) for (J,U) in highest_weights(t,n))

function t_terms(N,lam,mu)
    j=N-1; out=Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k1 in 0:N-1
        m1=2k1-j; m2=m1-mu; k2=(m2+j)÷2
        (0<=k2<N && iseven(m2+j)) || continue
        v=cg(j,m1,j,-m2,lam,mu)*phase((j+m2)÷2)
        v==0 || push!(out,(v,[(true,k1),(false,k2)]))
    end
    out
end

function stretched(t::Tower,terms,nin,Jin,nout,Jout,k)
    triangle(Jin,k,Jout) || return nothing
    Uin=get(highest_weights(t,nin),Jin,nothing)
    Uout=get(highest_weights(t,nout),Jout,nothing)
    (Uin===nothing || Uout===nothing) && return nothing
    A=block_operator(t,terms,nin,Jin,nout,Jout)
    c=cg(Jin,Jin,k,Jout-Jin,Jout,Jout); abs(c)<1e-15 && return nothing
    Uout'*(A*Uin)*(sqrt(Jout+1.0)/c)
end

function rme_t(t::Tower,n,lam,Jout,Jin)
    get!(t.rme_t_cache,(n,lam,Jout,Jin)) do
        stretched(t,t_terms(t.N,lam,Jout-Jin),n,Jin,n,Jout,lam)
    end
end

function rme_create1(t::Tower,n,Jout,Jin)
    get!(t.rme_c_cache,(n,Jout,Jin)) do
        q=Jout-Jin; iseven(q+t.two_j) || return nothing
        k=(q+t.two_j)÷2; 0<=k<t.N || return nothing
        stretched(t,[(1.0,[(true,k)])],n,Jin,n+1,Jout,t.two_j)
    end
end

function leaf_states(t::Tower,n,J,M)
    abs(M)<=J || error("leaf projection outside multiplet")
    get!(t.state_cache,(n,J,M)) do
        if M==J
            return highest_weights(t,n)[J]
        end
        above=leaf_states(t,n,J,M+2)
        jj=0.25*t.two_j*(t.two_j+2)
        terms=[(sqrt(jj-0.25*(2k-t.two_j)*(2k-t.two_j+2)),
                [(true,k+1),(false,k)]) for k in 0:t.N-2]
        raising=block_operator(t,terms,n,M,n,M+2)
        denom=sqrt(((J+M+2)/2)*((J-M)/2))
        raising'*above/denom
    end
end

# -----------------------------------------------------------------------------
# Four-tower channels and cluster RMEs
# -----------------------------------------------------------------------------

struct FourChannel
    n1::Int; n3::Int; n2::Int; n4::Int
    two_J1::Int; two_J3::Int; two_J2::Int; two_J4::Int
    two_J13::Int; two_J24::Int
    m1::Int; m3::Int; m2::Int; m4::Int
    offset::Int
end
channel_key(c::FourChannel)=(c.n1,c.n3,c.n2,c.n4,c.two_J1,c.two_J3,
    c.two_J2,c.two_J4,c.two_J13,c.two_J24)
channel_size(c::FourChannel)=c.m1*c.m3*c.m2*c.m4
m13(c)=c.m1*c.m3; m24(c)=c.m2*c.m4

struct ClusterState
    na::Int; nb::Int; Ja::Int; Jb::Int; Jc::Int; ma::Int; mb::Int
end
cluster13(c)=ClusterState(c.n1,c.n3,c.two_J1,c.two_J3,c.two_J13,c.m1,c.m3)
cluster24(c)=ClusterState(c.n2,c.n4,c.two_J2,c.two_J4,c.two_J24,c.m2,c.m4)
cluster_key(c::ClusterState)=(c.na,c.nb,c.Ja,c.Jb,c.Jc)

function four_channels(t::Tower,two_L::Int,q1::Int,q2::Int)
    raw=NTuple{14,Int}[]
    for n1 in 0:t.N, n3 in 0:t.N, n2 in 0:t.N, n4 in 0:t.N
        n1+n3+n2+n4==2t.N || continue; n1-n3==q1 || continue; n2-n4==q2 || continue
        ms1=multiplets(t,n1); ms3=multiplets(t,n3); ms2=multiplets(t,n2); ms4=multiplets(t,n4)
        for (J1,a1) in sort(collect(ms1);by=first), (J3,a3) in sort(collect(ms3);by=first),
            (J2,a2) in sort(collect(ms2);by=first), (J4,a4) in sort(collect(ms4);by=first)
            for J13 in abs(J1-J3):2:J1+J3, J24 in abs(J2-J4):2:J2+J4
                triangle(J13,J24,two_L) || continue
                push!(raw,(n1,n3,n2,n4,J1,J3,J2,J4,J13,J24,a1,a3,a2,a4))
            end
        end
    end
    sort!(raw)
    out=FourChannel[]; offset=0
    for r in raw
        c=FourChannel(r...,offset); push!(out,c); offset+=channel_size(c)
    end
    out,offset
end

function cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)
    o.na==i.na && o.nb==i.nb || return nothing
    if active==:a
        o.Jb==i.Jb && o.mb==i.mb || return nothing
        R=rme_t(t,i.na,k,o.Ja,i.Ja); R===nothing && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,k,0,k,o.Ja,i.Jb,o.Jc); nine==0 && return nothing
        coef=sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0)*(i.Jb+1.0))*nine
        return coef*kron(R,Matrix{Float64}(I,i.mb,i.mb))
    elseif active==:b
        o.Ja==i.Ja && o.ma==i.ma || return nothing
        R=rme_t(t,i.nb,k,o.Jb,i.Jb); R===nothing && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,0,k,k,i.Ja,o.Jb,o.Jc); nine==0 && return nothing
        coef=sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0)*(i.Ja+1.0))*nine
        return coef*kron(Matrix{Float64}(I,i.ma,i.ma),R)
    end
    error("active leaf must be :a or :b")
end

function cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na+1 && o.nb==i.nb+1 || return nothing
    triangle(i.Jc,K,o.Jc) || return nothing
    Ra=rme_create1(t,i.na,o.Ja,i.Ja); Rb=rme_create1(t,i.nb,o.Jb,i.Jb)
    (Ra===nothing || Rb===nothing) && return nothing
    nine=ninej(i.Ja,i.Jb,i.Jc,t.two_j,t.two_j,K,o.Ja,o.Jb,o.Jc)
    nine==0 && return nothing
    coef=phase(i.na)*sqrt((i.Jc+1.0)*(o.Jc+1.0)*(K+1.0))*nine
    coef*kron(Ra,Rb)
end

function cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)
    Rp=cluster_pair_create(t,top,low,K); Rp===nothing && return nothing
    phase((K+low.Jc-top.Jc)÷2)*Matrix(Rp')
end

function cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na && o.nb==i.nb && o.Jc==i.Jc || return nothing
    key=(t.N,o.na,o.nb,o.Ja,o.Jb,o.Jc,i.Ja,i.Jb,i.Jc,K)
    get!(t.pair_scalar_cache,key) do
        total=zeros(o.ma*o.mb,i.ma*i.mb)
        o.na>=1 && o.nb>=1 || return total
        for (Ja,ma) in sort(collect(multiplets(t,o.na-1));by=first),
            (Jb,mb) in sort(collect(multiplets(t,o.nb-1));by=first)
            for Jc in abs(Ja-Jb):2:Ja+Jb
                triangle(Jc,K,o.Jc) || continue
                low=ClusterState(o.na-1,o.nb-1,Ja,Jb,Jc,ma,mb)
                Ro=cluster_pair_create(t,o,low,K); Ri=cluster_pair_create(t,i,low,K)
                (Ro===nothing || Ri===nothing) && continue
                total .+= (Ro*Ri')./(o.Jc+1.0)
            end
        end
        total
    end
end

# Pandya projection for the four cross-cluster density pairs.
function t_coefficient_matrix(N,lam,mu)
    A=zeros(N,N)
    for (v,ops) in t_terms(N,lam,mu); A[ops[1][2]+1,ops[2][2]+1]+=v; end
    A
end

function pandya_coefficients(N::Int,K::Int)
    j=N-1; G=zeros(N,N,N,N)
    for k1 in 0:N-1,k2 in 0:N-1
        M=(2k1-j)+(2k2-j); abs(M)<=K || continue
        left=cg(j,2k1-j,j,2k2-j,K,M); left==0 && continue
        for k3 in 0:N-1
            m4=M-(2k3-j); k4=(m4+j)÷2
            (0<=k4<N && iseven(m4+j)) || continue
            right=cg(j,2k3-j,j,m4,K,M)
            G[k1+1,k3+1,k2+1,k4+1] += 2.0*left*right
        end
    end
    out=Dict{Int,Float64}(); recon=zeros(size(G))
    for lam in 0:2:2j
        B=zeros(size(G))
        for mu in -lam:2:lam
            A=t_coefficient_matrix(N,lam,mu); C=t_coefficient_matrix(N,lam,-mu)
            p=phase(mu÷2)
            for i4 in 1:N,i2 in 1:N,i3 in 1:N,i1 in 1:N
                B[i1,i3,i2,i4]+=p*A[i1,i3]*C[i2,i4]
            end
        end
        norm2=sum(abs2,B); norm2<1e-14 && continue
        c=dot(vec(B),vec(G))/norm2
        abs(c)>1e-14 && (out[lam]=c; recon .+= c.*B)
    end
    residual=maximum(abs,G.-recon); residual<1e-12 || error("Pandya residual $residual")
    out,residual
end

# -----------------------------------------------------------------------------
# Scalar tasks and sector assembly
# -----------------------------------------------------------------------------

struct ScalarTask
    out_channel::Int
    in_channel::Int
    coef::Float64
    R13::Matrix{Float64}
    R24::Matrix{Float64}
end

struct FourSector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    tower::Tower
    channels::Vector{FourChannel}
    hden_tasks::Vector{ScalarTask}
    hpair_tasks::Vector{ScalarTask}
    transfer_forward_tasks::Vector{ScalarTask}
    pandya_residual::Float64
end

function nonzero_task(coef,R13,R24)
    abs(coef)>1e-15 && !isempty(R13) && !isempty(R24) &&
        maximum(abs,R13)*maximum(abs,R24)*abs(coef)>1e-14
end

function add_task!(tasks,outidx,inidx,coef,R13,R24)
    nonzero_task(coef,R13,R24) && push!(tasks,ScalarTask(outidx,inidx,coef,R13,R24))
end

function build_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,
                      build_tasks::Bool=true)
    t=Tower(N); channels,dim=four_channels(t,two_L,q1,q2); K=2*(N-1)
    hden=ScalarTask[]; hpair=ScalarTask[]; forward=ScalarTask[]
    build_tasks || return FourSector(N,q1,q2,two_L,dim,t,channels,
        hden,hpair,forward,NaN)
    p_lam,pres=pandya_coefficients(N,K)

    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>index
                for (index,c) in enumerate(channels))
    identity_cache=Dict{Int,Matrix{Float64}}()
    eye(n)=get!(() -> Matrix{Float64}(I,n,n),identity_cache,n)
    adjoint_cache=IdDict{Matrix{Float64},Matrix{Float64}}()
    adj(R)=get!(() -> Matrix(R'),adjoint_cache,R)

    pair_scalar_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function pair_scalar_transitions(i::ClusterState)
        get!(pair_scalar_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first)
                triangle(Ja,Jb,i.Jc) || continue
                o=ClusterState(i.na,i.nb,Ja,Jb,i.Jc,ma,mb)
                R=cluster_pair_scalar(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    density_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function density_transitions(i::ClusterState,lam::Int,active::Symbol)
        get!(density_cache,(cluster_key(i),lam,active)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            if active==:a
                for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                    Jc in abs(Ja-i.Jb):2:Ja+i.Jb
                    o=ClusterState(i.na,i.nb,Ja,i.Jb,Jc,ma,i.mb)
                    R=cluster_density(t,o,i,lam,:a); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            else
                for (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first),
                    Jc in abs(i.Ja-Jb):2:i.Ja+Jb
                    o=ClusterState(i.na,i.nb,i.Ja,Jb,Jc,i.ma,mb)
                    R=cluster_density(t,o,i,lam,:b); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            end
            out
        end
    end

    create_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function create_transitions(i::ClusterState)
        get!(create_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            i.na<t.N && i.nb<t.N || return out
            for (Ja,ma) in sort(collect(multiplets(t,i.na+1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb+1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na+1,i.nb+1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_create(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    annih_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function annih_transitions(i::ClusterState)
        get!(annih_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            i.na>0 && i.nb>0 || return out
            for (Ja,ma) in sort(collect(multiplets(t,i.na-1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb-1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na-1,i.nb-1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_annih(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    active_pairs=((:a,:a),(:a,:b),(:b,:a),(:b,:b))
    for (ii,i) in enumerate(channels)
        i13,i24=cluster13(i),cluster24(i)

        for (o13,P13) in pair_scalar_transitions(i13)
            oi=get(lookup,(cluster_key(o13),cluster_key(i24)),0); oi==0 && continue
            add_task!(hden,oi,ii,2.0,P13,eye(m24(i)))
            add_task!(hpair,oi,ii,1.0,P13,eye(m24(i)))
        end
        for (o24,P24) in pair_scalar_transitions(i24)
            oi=get(lookup,(cluster_key(i13),cluster_key(o24)),0); oi==0 && continue
            add_task!(hden,oi,ii,2.0,eye(m13(i)),P24)
            add_task!(hpair,oi,ii,1.0,eye(m13(i)),P24)
        end

        for (a13,a24) in active_pairs,(lam,p) in sort(collect(p_lam);by=first)
            for (o13,R13) in density_transitions(i13,lam,a13),
                (o24,R24) in density_transitions(i24,lam,a24)
                oi=get(lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
                c=p*scalar_coef(o13.Jc,o24.Jc,i13.Jc,i24.Jc,two_L,lam)
                add_task!(hden,oi,ii,c,R13,R24)
            end
        end

        for (o13,Rp) in create_transitions(i13),(o24,Rm) in annih_transitions(i24)
            oi=get(lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
            c=phase(K÷2)*scalar_coef(o13.Jc,o24.Jc,i13.Jc,i24.Jc,two_L,K)
            if nonzero_task(c,Rp,Rm)
                task=ScalarTask(oi,ii,c,Rp,Rm); push!(forward,task); push!(hpair,task)
                push!(hpair,ScalarTask(ii,oi,c,adj(Rp),adj(Rm)))
            end
        end
    end
    FourSector(N,q1,q2,two_L,dim,t,channels,hden,hpair,forward,pres)
end

function apply_tasks!(y::AbstractVector{Float64},sector::FourSector,
                      tasks::Vector{ScalarTask},x::AbstractVector{Float64})
    length(x)==sector.dim==length(y) || throw(DimensionMismatch())
    fill!(y,0.0)
    for task in tasks
        ci=sector.channels[task.in_channel]; co=sector.channels[task.out_channel]
        X=reshape(view(x,ci.offset+1:ci.offset+channel_size(ci)),m24(ci),m13(ci))
        Y=reshape(view(y,co.offset+1:co.offset+channel_size(co)),m24(co),m13(co))
        Y .+= task.coef .* (task.R24*X*transpose(task.R13))
    end
    y
end

function dense_tasks(sector::FourSector,tasks::Vector{ScalarTask})
    H=zeros(sector.dim,sector.dim)
    for task in tasks
        ci=sector.channels[task.in_channel]; co=sector.channels[task.out_channel]
        rows=co.offset+1:co.offset+channel_size(co); cols=ci.offset+1:ci.offset+channel_size(ci)
        H[rows,cols] .+= task.coef .* kron(task.R13,task.R24)
    end
    H
end

dense_component(s::FourSector,component::Symbol)=component==:Hden ? dense_tasks(s,s.hden_tasks) :
    component==:Hpair ? dense_tasks(s,s.hpair_tasks) :
    component==:transfer_forward ? dense_tasks(s,s.transfer_forward_tasks) :
    error("unknown component")

struct FourOperator <: AbstractMatrix{Float64}
    sector::FourSector
    component::Symbol
end
Base.size(A::FourOperator)=(A.sector.dim,A.sector.dim)
Base.getindex(A::FourOperator,i::Int,j::Int)=dense_component(A.sector,A.component)[i,j]
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::FourOperator,x::AbstractVector{Float64})
    tasks=A.component==:Hden ? A.sector.hden_tasks : A.component==:Hpair ? A.sector.hpair_tasks :
        A.component==:transfer_forward ? A.sector.transfer_forward_tasks : error("unknown component")
    apply_tasks!(y,A.sector,tasks,x)
end
Base.:*(A::FourOperator,x::AbstractVector{Float64})=mul!(zeros(A.sector.dim),A,x)

# -----------------------------------------------------------------------------
# Column-compressed task action for multiplicity-bearing N=8 sectors
# -----------------------------------------------------------------------------

struct PackedCSC
    n::Int
    colptr::Vector{Int}
    rowval::Vector{Int32}
    nzval::Vector{Float64}
end

mutable struct CSCBuilder
    n::Int
    colptr::Vector{Int}
    rowval::Vector{Int32}
    nzval::Vector{Float64}
end
CSCBuilder(n)=CSCBuilder(n,[1],Int32[],Float64[])

function append_columns!(builder::CSCBuilder,columns)
    for column in columns
        for (row,value) in sort(collect(column);by=first)
            abs(value)>1e-14 || continue
            push!(builder.rowval,row); push!(builder.nzval,value)
        end
        push!(builder.colptr,length(builder.nzval)+1)
    end
end
finish(builder::CSCBuilder)=begin
    length(builder.colptr)==builder.n+1 || error("incomplete CSC build")
    PackedCSC(builder.n,builder.colptr,builder.rowval,builder.nzval)
end

function add_packed!(y,A::PackedCSC,x,coefficient=1.0;transpose=false)
    length(x)==A.n==length(y) || throw(DimensionMismatch())
    if transpose
        @inbounds for column in 1:A.n
            total=0.0
            for pointer in A.colptr[column]:A.colptr[column+1]-1
                total += A.nzval[pointer]*x[A.rowval[pointer]]
            end
            y[column] += coefficient*total
        end
    else
        @inbounds for column in 1:A.n
            amplitude=coefficient*x[column]; amplitude==0 && continue
            for pointer in A.colptr[column]:A.colptr[column+1]-1
                y[A.rowval[pointer]] += A.nzval[pointer]*amplitude
            end
        end
    end
    y
end

struct PackedFourSector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    tower::Tower
    channels::Vector{FourChannel}
    hden::PackedCSC
    hpair_base::PackedCSC
    transfer_forward::PackedCSC
    hden_task_count::Int
    hpair_base_task_count::Int
    transfer_forward_task_count::Int
    density_multiplicity_pairs::Vector{Tuple{Int,Int}}
    transfer_multiplicity_pairs::Vector{Tuple{Int,Int}}
    pandya_residual::Float64
end

struct PackedFourOperator <: AbstractMatrix{Float64}
    sector::PackedFourSector
    component::Symbol
end
Base.size(A::PackedFourOperator)=(A.sector.dim,A.sector.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::PackedFourOperator,
                            x::AbstractVector{Float64})
    fill!(y,0.0); s=A.sector
    if A.component==:Hden
        add_packed!(y,s.hden,x)
    elseif A.component==:Hpair
        add_packed!(y,s.hpair_base,x)
        add_packed!(y,s.transfer_forward,x)
        add_packed!(y,s.transfer_forward,x,1.0;transpose=true)
    elseif A.component==:transfer_forward
        add_packed!(y,s.transfer_forward,x)
    elseif A.component==:H
        add_packed!(y,s.hden,x)
        add_packed!(y,s.hpair_base,x,-0.915)
        add_packed!(y,s.transfer_forward,x,-0.915)
        add_packed!(y,s.transfer_forward,x,-0.915;transpose=true)
    else
        error("unknown packed component")
    end
    y
end
Base.:*(A::PackedFourOperator,x::AbstractVector{Float64})=
    mul!(zeros(A.sector.dim),A,x)

const ClusterTransition = Tuple{ClusterState,Matrix{Float64}}

struct LazyTransitionTables
    pair_scalar::Dict{Any,Vector{ClusterTransition}}
    density::Dict{Any,Vector{ClusterTransition}}
    create::Dict{Any,Vector{ClusterTransition}}
    annih::Dict{Any,Vector{ClusterTransition}}
end

struct LazyFourSector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    tower::Tower
    channels::Vector{FourChannel}
    lookup::Dict{Any,Int}
    transitions::LazyTransitionTables
    pandya::Vector{Pair{Int,Float64}}
    identity_cache::Dict{Int,Matrix{Float64}}
    pandya_residual::Float64
end

function cluster_transition_tables(t::Tower,channels,K,p_lam)
    states=ClusterState[]; seen=Set{Any}()
    for channel in channels,cluster in (cluster13(channel),cluster24(channel))
        key=cluster_key(cluster); key in seen && continue
        push!(seen,key); push!(states,cluster)
    end
    pair_table=Dict{Any,Vector{ClusterTransition}}()
    density_table=Dict{Any,Vector{ClusterTransition}}()
    create_table=Dict{Any,Vector{ClusterTransition}}()
    annih_table=Dict{Any,Vector{ClusterTransition}}()
    for i in states
        key=cluster_key(i); pair_out=ClusterTransition[]
        for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
            (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first)
            triangle(Ja,Jb,i.Jc) || continue
            o=ClusterState(i.na,i.nb,Ja,Jb,i.Jc,ma,mb)
            R=cluster_pair_scalar(t,o,i,K); R===nothing && continue
            maximum(abs,R)>1e-14 && push!(pair_out,(o,R))
        end
        pair_table[key]=pair_out

        for (lam,_) in p_lam,active in (:a,:b)
            out=ClusterTransition[]
            if active==:a
                for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                    Jc in abs(Ja-i.Jb):2:Ja+i.Jb
                    o=ClusterState(i.na,i.nb,Ja,i.Jb,Jc,ma,i.mb)
                    R=cluster_density(t,o,i,lam,:a); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            else
                for (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first),
                    Jc in abs(i.Ja-Jb):2:i.Ja+Jb
                    o=ClusterState(i.na,i.nb,i.Ja,Jb,Jc,i.ma,mb)
                    R=cluster_density(t,o,i,lam,:b); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            end
            density_table[(key,lam,active)]=out
        end

        create_out=ClusterTransition[]
        if i.na<t.N && i.nb<t.N
            for (Ja,ma) in sort(collect(multiplets(t,i.na+1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb+1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na+1,i.nb+1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_create(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(create_out,(o,R))
            end
        end
        create_table[key]=create_out

        annih_out=ClusterTransition[]
        if i.na>0 && i.nb>0
            for (Ja,ma) in sort(collect(multiplets(t,i.na-1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb-1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na-1,i.nb-1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_annih(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(annih_out,(o,R))
            end
        end
        annih_table[key]=annih_out
    end
    LazyTransitionTables(pair_table,density_table,create_table,annih_table)
end

"""Channel-only preflight followed by compatibility-indexed transition tables.

No channel edge, ScalarTask, packed CSC, dense matrix, or Utree is built.
"""
function build_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0)
    preflight=build_sector(N;two_L=two_L,q1=q1,q2=q2,build_tasks=false)
    K=2*(N-1); p_lam,pres=pandya_coefficients(N,K)
    pandya=sort(collect(p_lam);by=first)
    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>index
                for (index,c) in enumerate(preflight.channels))
    tables=cluster_transition_tables(preflight.tower,preflight.channels,K,pandya)
    identities=Dict(n=>Matrix{Float64}(I,n,n)
                    for n in unique(vcat([m13(c) for c in preflight.channels],
                                         [m24(c) for c in preflight.channels])))
    LazyFourSector(N,q1,q2,two_L,preflight.dim,preflight.tower,
        preflight.channels,lookup,tables,pandya,identities,pres)
end

function add_factor_action!(y,o::FourChannel,i::FourChannel,coefficient,R13,R24,x)
    nonzero_task(coefficient,R13,R24) || return
    @inbounds for c13 in axes(R13,2),c24 in axes(R24,2)
        local_column=c24+size(R24,2)*(c13-1)
        amplitude=coefficient*x[i.offset+local_column]; amplitude==0 && continue
        for r13 in axes(R13,1),r24 in axes(R24,1)
            local_row=r24+size(R24,1)*(r13-1)
            y[o.offset+local_row] += R13[r13,c13]*R24[r24,c24]*amplitude
        end
    end
end

function add_factor_adjoint_action!(y,i::FourChannel,o::FourChannel,
                                    coefficient,R13,R24,x)
    nonzero_task(coefficient,R13,R24) || return
    @inbounds for c13 in axes(R13,2),c24 in axes(R24,2)
        local_column=c24+size(R24,2)*(c13-1); total=0.0
        for r13 in axes(R13,1),r24 in axes(R24,1)
            local_row=r24+size(R24,1)*(r13-1)
            total += R13[r13,c13]*R24[r24,c24]*x[o.offset+local_row]
        end
        y[i.offset+local_column] += coefficient*total
    end
end

struct LazyFourOperator <: AbstractMatrix{Float64}
    sector::LazyFourSector
    component::Symbol
end
Base.size(A::LazyFourOperator)=(A.sector.dim,A.sector.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::LazyFourOperator,
                            x::AbstractVector{Float64})
    length(x)==A.sector.dim==length(y) || throw(DimensionMismatch())
    fill!(y,0.0); s=A.sector; K=2*(s.N-1)
    den_scale,pair_scale = A.component==:Hden ? (1.0,0.0) :
        A.component==:Hpair ? (0.0,1.0) : A.component==:H ? (1.0,-0.915) :
        error("unknown lazy component")
    internal_scale=2den_scale+pair_scale
    active_pairs=((:a,:a),(:a,:b),(:b,:a),(:b,:b))
    for (ii,i) in enumerate(s.channels)
        i13,i24=cluster13(i),cluster24(i)
        if internal_scale!=0
            for (o13,R13) in s.transitions.pair_scalar[cluster_key(i13)]
                oi=get(s.lookup,(cluster_key(o13),cluster_key(i24)),0); oi==0 && continue
                add_factor_action!(y,s.channels[oi],i,internal_scale,R13,
                                   s.identity_cache[m24(i)],x)
            end
            for (o24,R24) in s.transitions.pair_scalar[cluster_key(i24)]
                oi=get(s.lookup,(cluster_key(i13),cluster_key(o24)),0); oi==0 && continue
                add_factor_action!(y,s.channels[oi],i,internal_scale,
                                   s.identity_cache[m13(i)],R24,x)
            end
        end
        if den_scale!=0
            for (a13,a24) in active_pairs,(lam,p) in s.pandya
                left=s.transitions.density[(cluster_key(i13),lam,a13)]
                right=s.transitions.density[(cluster_key(i24),lam,a24)]
                for (o13,R13) in left,(o24,R24) in right
                    oi=get(s.lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
                    coefficient=den_scale*p*scalar_coef(o13.Jc,o24.Jc,
                        i13.Jc,i24.Jc,s.two_L,lam)
                    add_factor_action!(y,s.channels[oi],i,coefficient,R13,R24,x)
                end
            end
        end
        if pair_scale!=0
            for (o13,R13) in s.transitions.create[cluster_key(i13)],
                (o24,R24) in s.transitions.annih[cluster_key(i24)]
                oi=get(s.lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
                o=s.channels[oi]
                coefficient=pair_scale*phase(K÷2)*scalar_coef(o13.Jc,o24.Jc,
                    i13.Jc,i24.Jc,s.two_L,K)
                nonzero_task(coefficient,R13,R24) || continue
                add_factor_action!(y,o,i,coefficient,R13,R24,x)
                add_factor_adjoint_action!(y,i,o,coefficient,R13,R24,x)
            end
        end
    end
    y
end
Base.:*(A::LazyFourOperator,x::AbstractVector{Float64})=
    mul!(zeros(A.sector.dim),A,x)

struct ClusterLayout
    key::NTuple{3,Int}
    states::Vector{ClusterState}
    offsets::Dict{Any,Int}
    dim::Int
end

struct CoupledGroup
    key::NTuple{5,Int}
    cluster13_key::NTuple{3,Int}
    cluster24_key::NTuple{3,Int}
    placements::Vector{NTuple{3,Int}}
    dim13::Int
    dim24::Int
end

struct BlockTask
    out_group::Int
    in_group::Int
    coefficient::Float64
    R13::Matrix{Float64}
    R24::Matrix{Float64}
end

struct BlockLazySector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    channels::Vector{FourChannel}
    groups::Vector{CoupledGroup}
    hden_tasks::Vector{BlockTask}
    hpair_base_tasks::Vector{BlockTask}
    transfer_forward_tasks::Vector{BlockTask}
    transition_sector::LazyFourSector
end

cluster_layout_key(c::ClusterState)=(c.na,c.nb,c.Jc)

function build_cluster_layouts(channels)
    raw=Dict{NTuple{3,Int},Dict{Any,ClusterState}}()
    for channel in channels,cluster in (cluster13(channel),cluster24(channel))
        bucket=get!(() -> Dict{Any,ClusterState}(),raw,cluster_layout_key(cluster))
        bucket[cluster_key(cluster)]=cluster
    end
    layouts=Dict{NTuple{3,Int},ClusterLayout}()
    for (key,bucket) in raw
        states=sort(collect(values(bucket));by=cluster_key)
        offsets=Dict{Any,Int}(); offset=0
        for state in states
            offsets[cluster_key(state)]=offset; offset+=state.ma*state.mb
        end
        layouts[key]=ClusterLayout(key,states,offsets,offset)
    end
    layouts
end

function build_coupled_groups(channels,layouts)
    raw=Dict{NTuple{5,Int},Vector{Int}}()
    for (index,c) in enumerate(channels)
        key=(c.n1,c.n3,c.n2,c.n4,c.two_J13)
        push!(get!(() -> Int[],raw,key),index)
    end
    groups=CoupledGroup[]; lookup=Dict{NTuple{5,Int},Int}()
    for key in sort(collect(keys(raw)))
        k13=(key[1],key[2],key[5]); k24=(key[3],key[4],key[5])
        l13=layouts[k13]; l24=layouts[k24]; placements=NTuple{3,Int}[]
        for index in raw[key]
            c=channels[index]
            push!(placements,(index,l24.offsets[cluster_key(cluster24(c))],
                               l13.offsets[cluster_key(cluster13(c))]))
        end
        push!(groups,CoupledGroup(key,k13,k24,placements,l13.dim,l24.dim))
        lookup[key]=length(groups)
    end
    sum(g.dim13*g.dim24 for g in groups)==sum(channel_size,channels) ||
        error("coupled group layout is not an isometry")
    groups,lookup
end

function assemble_transition_block(lazy::LazyFourSector,outlayout::ClusterLayout,
                                   inlayout::ClusterLayout,kind::Symbol;
                                   lam::Int=0,active::Symbol=:a)
    R=zeros(outlayout.dim,inlayout.dim)
    table=lazy.transitions
    for input in inlayout.states
        transitions = kind==:pair_scalar ? table.pair_scalar[cluster_key(input)] :
            kind==:density ? table.density[(cluster_key(input),lam,active)] :
            kind==:create ? table.create[cluster_key(input)] :
            kind==:annih ? table.annih[cluster_key(input)] : error("bad transition kind")
        cin=inlayout.offsets[cluster_key(input)]
        for (output,block) in transitions
            cluster_layout_key(output)==outlayout.key || continue
            rout=outlayout.offsets[cluster_key(output)]
            R[rout+1:rout+size(block,1),cin+1:cin+size(block,2)] .+= block
        end
    end
    R
end

function build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0)
    two_L==0 || error("block-lazy layout currently implements L=0")
    lazy=build_lazy_sector(N;two_L=two_L,q1=q1,q2=q2)
    layouts=build_cluster_layouts(lazy.channels)
    groups,group_lookup=build_coupled_groups(lazy.channels,layouts)
    by_occupation=Dict{NTuple{4,Int},Vector{Int}}()
    for (index,g) in enumerate(groups)
        occ=(g.key[1],g.key[2],g.key[3],g.key[4])
        push!(get!(() -> Int[],by_occupation,occ),index)
    end
    block_cache=Dict{Any,Matrix{Float64}}()
    function block(outkey,inkey,kind;lam=0,active=:a)
        get!(block_cache,(outkey,inkey,kind,lam,active)) do
            assemble_transition_block(lazy,layouts[outkey],layouts[inkey],kind;
                                      lam=lam,active=active)
        end
    end
    identities=Dict(n=>Matrix{Float64}(I,n,n)
                    for n in unique(vcat([g.dim13 for g in groups],[g.dim24 for g in groups])))
    hden=BlockTask[]; pairbase=BlockTask[]; forward=BlockTask[]
    active_pairs=((:a,:a),(:a,:b),(:b,:a),(:b,:b)); K=2*(N-1)
    for (ii,i) in enumerate(groups)
        P13=block(i.cluster13_key,i.cluster13_key,:pair_scalar)
        if maximum(abs,P13)>1e-14
            push!(hden,BlockTask(ii,ii,2.0,P13,identities[i.dim24]))
            push!(pairbase,BlockTask(ii,ii,1.0,P13,identities[i.dim24]))
        end
        P24=block(i.cluster24_key,i.cluster24_key,:pair_scalar)
        if maximum(abs,P24)>1e-14
            push!(hden,BlockTask(ii,ii,2.0,identities[i.dim13],P24))
            push!(pairbase,BlockTask(ii,ii,1.0,identities[i.dim13],P24))
        end

        occupation=(i.key[1],i.key[2],i.key[3],i.key[4])
        for oi in get(by_occupation,occupation,Int[])
            o=groups[oi]
            for (a13,a24) in active_pairs,(lam,p) in lazy.pandya
                R13=block(o.cluster13_key,i.cluster13_key,:density;lam=lam,active=a13)
                maximum(abs,R13)>1e-14 || continue
                R24=block(o.cluster24_key,i.cluster24_key,:density;lam=lam,active=a24)
                maximum(abs,R24)>1e-14 || continue
                coefficient=p*scalar_coef(o.key[5],o.key[5],i.key[5],i.key[5],two_L,lam)
                abs(coefficient)>1e-15 && push!(hden,BlockTask(oi,ii,coefficient,R13,R24))
            end
        end

        target=(i.key[1]+1,i.key[2]+1,i.key[3]-1,i.key[4]-1)
        for oi in get(by_occupation,target,Int[])
            o=groups[oi]
            R13=block(o.cluster13_key,i.cluster13_key,:create)
            maximum(abs,R13)>1e-14 || continue
            R24=block(o.cluster24_key,i.cluster24_key,:annih)
            maximum(abs,R24)>1e-14 || continue
            coefficient=phase(K÷2)*scalar_coef(o.key[5],o.key[5],i.key[5],i.key[5],two_L,K)
            abs(coefficient)>1e-15 && push!(forward,BlockTask(oi,ii,coefficient,R13,R24))
        end
    end
    BlockLazySector(N,q1,q2,two_L,lazy.dim,lazy.channels,groups,hden,pairbase,forward,lazy)
end

function gather_groups(sector::BlockLazySector,x)
    matrices=[zeros(group.dim24,group.dim13) for group in sector.groups]
    for (gi,group) in enumerate(sector.groups),placement in group.placements
        channel=sector.channels[placement[1]]
        X=reshape(view(x,channel.offset+1:channel.offset+channel_size(channel)),m24(channel),m13(channel))
        matrices[gi][placement[2]+1:placement[2]+m24(channel),
                     placement[3]+1:placement[3]+m13(channel)] .= X
    end
    matrices
end

function scatter_groups!(y,sector::BlockLazySector,matrices)
    for (gi,group) in enumerate(sector.groups),placement in group.placements
        channel=sector.channels[placement[1]]
        Y=reshape(view(y,channel.offset+1:channel.offset+channel_size(channel)),m24(channel),m13(channel))
        Y .+= view(matrices[gi],placement[2]+1:placement[2]+m24(channel),
                               placement[3]+1:placement[3]+m13(channel))
    end
    y
end

struct BlockLazyOperator <: AbstractMatrix{Float64}
    sector::BlockLazySector
    component::Symbol
end
Base.size(A::BlockLazyOperator)=(A.sector.dim,A.sector.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockLazyOperator,
                            x::AbstractVector{Float64})
    length(x)==A.sector.dim==length(y) || throw(DimensionMismatch())
    fill!(y,0.0); X=gather_groups(A.sector,x)
    Y=[zeros(size(matrix)) for matrix in X]
    den_scale,pair_scale = A.component==:Hden ? (1.0,0.0) :
        A.component==:Hpair ? (0.0,1.0) : A.component==:H ? (1.0,-0.915) :
        error("unknown block-lazy component")
    if den_scale!=0
        for task in A.sector.hden_tasks
            Y[task.out_group] .+= den_scale*task.coefficient.*
                (task.R24*X[task.in_group]*transpose(task.R13))
        end
    end
    if pair_scale!=0
        for task in A.sector.hpair_base_tasks
            Y[task.out_group] .+= pair_scale*task.coefficient.*
                (task.R24*X[task.in_group]*transpose(task.R13))
        end
        for task in A.sector.transfer_forward_tasks
            Y[task.out_group] .+= pair_scale*task.coefficient.*
                (task.R24*X[task.in_group]*transpose(task.R13))
            Y[task.in_group] .+= pair_scale*task.coefficient.*
                (transpose(task.R24)*X[task.out_group]*task.R13)
        end
    end
    scatter_groups!(y,A.sector,Y)
end
Base.:*(A::BlockLazyOperator,x::AbstractVector{Float64})=
    mul!(zeros(A.sector.dim),A,x)

function emit_factor!(columns,o::FourChannel,coefficient,R13,R24)
    nonzero_task(coefficient,R13,R24) || return false
    @inbounds for c13 in axes(R13,2),c24 in axes(R24,2),
        r13 in axes(R13,1),r24 in axes(R24,1)
        value=coefficient*R13[r13,c13]*R24[r24,c24]
        value==0 && continue
        local_column=c24+(size(R24,2))*(c13-1)
        local_row=r24+(size(R24,1))*(r13-1)
        row=Int32(o.offset+local_row)
        column=columns[local_column]
        column[row]=get(column,row,0.0)+value
    end
    true
end

"""Build the same factorized task graph directly into compact CSC actions.

`transfer_forward` stores only 24->13.  Hpair applies it together with its
algebraic transpose, avoiding the 21-million-task duplicated adjoint graph at
N=8 while preserving the frozen grading convention.
"""
function build_packed_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,
                             sample_pairs::Int=2)
    t=Tower(N); channels,dim=four_channels(t,two_L,q1,q2); K=2*(N-1)
    p_lam,pres=pandya_coefficients(N,K)
    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>index
                for (index,c) in enumerate(channels))
    identity_cache=Dict{Int,Matrix{Float64}}()
    eye(n)=get!(() -> Matrix{Float64}(I,n,n),identity_cache,n)

    pair_scalar_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function pair_scalar_transitions(i::ClusterState)
        get!(pair_scalar_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first)
                triangle(Ja,Jb,i.Jc) || continue
                o=ClusterState(i.na,i.nb,Ja,Jb,i.Jc,ma,mb)
                R=cluster_pair_scalar(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    density_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function density_transitions(i::ClusterState,lam::Int,active::Symbol)
        get!(density_cache,(cluster_key(i),lam,active)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            if active==:a
                for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                    Jc in abs(Ja-i.Jb):2:Ja+i.Jb
                    o=ClusterState(i.na,i.nb,Ja,i.Jb,Jc,ma,i.mb)
                    R=cluster_density(t,o,i,lam,:a); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            else
                for (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first),
                    Jc in abs(i.Ja-Jb):2:i.Ja+Jb
                    o=ClusterState(i.na,i.nb,i.Ja,Jb,Jc,i.ma,mb)
                    R=cluster_density(t,o,i,lam,:b); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            end
            out
        end
    end

    create_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function create_transitions(i::ClusterState)
        get!(create_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            i.na<t.N && i.nb<t.N || return out
            for (Ja,ma) in sort(collect(multiplets(t,i.na+1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb+1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na+1,i.nb+1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_create(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    annih_cache=Dict{Any,Vector{Tuple{ClusterState,Matrix{Float64}}}}()
    function annih_transitions(i::ClusterState)
        get!(annih_cache,cluster_key(i)) do
            out=Tuple{ClusterState,Matrix{Float64}}[]
            i.na>0 && i.nb>0 || return out
            for (Ja,ma) in sort(collect(multiplets(t,i.na-1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb-1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na-1,i.nb-1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_annih(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(out,(o,R))
            end
            out
        end
    end

    denbuilder=CSCBuilder(dim); pairbuilder=CSCBuilder(dim); fwdbuilder=CSCBuilder(dim)
    hden_count=0; pairbase_count=0; forward_count=0
    density_samples=Tuple{Int,Int}[]; transfer_samples=Tuple{Int,Int}[]
    density_seen=Set{Tuple{Int,Int}}(); transfer_seen=Set{Tuple{Int,Int}}()
    active_pairs=((:a,:a),(:a,:b),(:b,:a),(:b,:b))

    for (ii,i) in enumerate(channels)
        denacc=[Dict{Int32,Float64}() for _ in 1:channel_size(i)]
        pairacc=[Dict{Int32,Float64}() for _ in 1:channel_size(i)]
        fwdacc=[Dict{Int32,Float64}() for _ in 1:channel_size(i)]
        i13,i24=cluster13(i),cluster24(i)

        for (o13,P13) in pair_scalar_transitions(i13)
            oi=get(lookup,(cluster_key(o13),cluster_key(i24)),0); oi==0 && continue
            o=channels[oi]
            if emit_factor!(denacc,o,2.0,P13,eye(m24(i))); hden_count+=1; end
            if emit_factor!(pairacc,o,1.0,P13,eye(m24(i))); pairbase_count+=1; end
        end
        for (o24,P24) in pair_scalar_transitions(i24)
            oi=get(lookup,(cluster_key(i13),cluster_key(o24)),0); oi==0 && continue
            o=channels[oi]
            if emit_factor!(denacc,o,2.0,eye(m13(i)),P24); hden_count+=1; end
            if emit_factor!(pairacc,o,1.0,eye(m13(i)),P24); pairbase_count+=1; end
        end

        for (a13,a24) in active_pairs,(lam,p) in sort(collect(p_lam);by=first)
            for (o13,R13) in density_transitions(i13,lam,a13),
                (o24,R24) in density_transitions(i24,lam,a24)
                oi=get(lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
                o=channels[oi]
                c=p*scalar_coef(o13.Jc,o24.Jc,i13.Jc,i24.Jc,two_L,lam)
                if emit_factor!(denacc,o,c,R13,R24)
                    hden_count+=1
                    pair=(oi,ii)
                    if channel_size(o)>1 && channel_size(i)>1 &&
                       length(density_samples)<sample_pairs && !(pair in density_seen)
                        push!(density_seen,pair); push!(density_samples,pair)
                    end
                end
            end
        end

        for (o13,Rp) in create_transitions(i13),(o24,Rm) in annih_transitions(i24)
            oi=get(lookup,(cluster_key(o13),cluster_key(o24)),0); oi==0 && continue
            o=channels[oi]
            c=phase(K÷2)*scalar_coef(o13.Jc,o24.Jc,i13.Jc,i24.Jc,two_L,K)
            if emit_factor!(fwdacc,o,c,Rp,Rm)
                forward_count+=1
                pair=(oi,ii)
                if (channel_size(o)>1 || channel_size(i)>1) &&
                   length(transfer_samples)<sample_pairs && !(pair in transfer_seen)
                    push!(transfer_seen,pair); push!(transfer_samples,pair)
                end
            end
        end
        append_columns!(denbuilder,denacc)
        append_columns!(pairbuilder,pairacc)
        append_columns!(fwdbuilder,fwdacc)
    end
    PackedFourSector(N,q1,q2,two_L,dim,t,channels,finish(denbuilder),
        finish(pairbuilder),finish(fwdbuilder),hden_count,pairbase_count,
        forward_count,density_samples,transfer_samples,pres)
end

# -----------------------------------------------------------------------------
# Signed Utree isometry to FuzzifiED orbital-major q00 basis
# -----------------------------------------------------------------------------

function global_qnums(N,state)
    ne=M=q1=q2=0; bits=state
    while bits!=0
        k=trailing_zeros(bits); orbital=k÷4; f=k%4
        ne+=1; M+=2orbital-(N-1)
        q1 += f==0 ? 1 : f==2 ? -1 : 0
        q2 += f==1 ? 1 : f==3 ? -1 : 0
        bits &= bits-1
    end
    ne,M,q1,q2
end

function global_basis(N,ne,M,q1,q2)
    [s for s in 0:((1<<(4N))-1) if count_ones(s)==ne && global_qnums(N,s)==(ne,M,q1,q2)]
end

function leaf_product_global(N,s1,s3,s2,s4)
    ordered=Int[]
    for (f,s) in ((0,s1),(2,s3),(1,s2),(3,s4))
        bits=s
        while bits!=0
            k=trailing_zeros(bits); push!(ordered,4k+f); bits &= bits-1
        end
    end
    inversions=0
    for a in 1:length(ordered), b in (a+1):length(ordered)
        inversions += ordered[a]>ordered[b]
    end
    state=foldl((x,k)->x|(1<<k),ordered;init=0)
    state,phase(inversions)
end

function build_utree(sector::FourSector)
    t=sector.tower; basis=global_basis(sector.N,2sector.N,sector.two_L,sector.q1,sector.q2)
    row=Dict(s=>i for (i,s) in enumerate(basis)); U=zeros(length(basis),sector.dim)
    for c in sector.channels
        for M1 in -c.two_J1:2:c.two_J1, M3 in -c.two_J3:2:c.two_J3
            M13=M1+M3; abs(M13)<=c.two_J13 || continue
            cg13=cg(c.two_J1,M1,c.two_J3,M3,c.two_J13,M13); cg13==0 && continue
            V1=leaf_states(t,c.n1,c.two_J1,M1); V3=leaf_states(t,c.n3,c.two_J3,M3)
            b1=get(blocks(t,c.n1),M1,Int[]); b3=get(blocks(t,c.n3),M3,Int[])
            for M2 in -c.two_J2:2:c.two_J2, M4 in -c.two_J4:2:c.two_J4
                M24=M2+M4; M13+M24==sector.two_L || continue
                abs(M24)<=c.two_J24 || continue
                cg24=cg(c.two_J2,M2,c.two_J4,M4,c.two_J24,M24); cg24==0 && continue
                cgout=cg(c.two_J13,M13,c.two_J24,M24,sector.two_L,sector.two_L)
                cgout==0 && continue
                V2=leaf_states(t,c.n2,c.two_J2,M2); V4=leaf_states(t,c.n4,c.two_J4,M4)
                b2=get(blocks(t,c.n2),M2,Int[]); b4=get(blocks(t,c.n4),M4,Int[])
                angular=cg13*cg24*cgout
                for a1 in 1:c.m1,a3 in 1:c.m3,a2 in 1:c.m2,a4 in 1:c.m4
                    r13=(a3-1)+c.m3*(a1-1); r24=(a4-1)+c.m4*(a2-1)
                    col=c.offset+1+r24+(c.m2*c.m4)*r13
                    for (i1,s1) in enumerate(b1),(i3,s3) in enumerate(b3),
                        (i2,s2) in enumerate(b2),(i4,s4) in enumerate(b4)
                        v=V1[i1,a1]*V3[i3,a3]*V2[i2,a2]*V4[i4,a4]
                        v==0 && continue
                        state,sgn=leaf_product_global(sector.N,s1,s3,s2,s4)
                        rr=get(row,state,0); rr==0 || (U[rr,col]+=sgn*angular*v)
                    end
                end
            end
        end
    end
    basis,U
end

# -----------------------------------------------------------------------------
# Independent truth matrices from the FuzzifiED 1.3.0 TSV export
# -----------------------------------------------------------------------------

struct FockTerm
    coefficient::Float64
    ops::NTuple{4,Tuple{Bool,Int}}
end

function read_fuzzified_terms(path::AbstractString)
    out=Dict(:Hden=>FockTerm[],:Hpair=>FockTerm[])
    lines=readlines(path); isempty(lines) && error("empty Terms export")
    for line in lines[2:end]
        fields=split(line,'\t'); length(fields)==8 || error("malformed Terms TSV")
        fields[1]=="dqcp-fuzzified-terms/v1" || error("wrong Terms schema")
        fields[2]=="so5_dqcp_sp4_half_filled" || error("wrong model")
        fields[3]=="1.3.0" && fields[4]=="4" || error("wrong FuzzifiED version/size")
        abs(parse(Float64,fields[7]))<1e-14 || error("complex truth term")
        vals=parse.(Int,split(fields[8],',')); vals[1:2:end]==[1,1,0,0] || error("not quartic")
        ops=ntuple(k -> (vals[2k-1]==1,vals[2k]-1),4)
        push!(out[Symbol(fields[5])],FockTerm(parse(Float64,fields[6]),ops))
    end
    out
end

function apply_global(state,ops)
    sgn=1
    for i in 4:-1:1
        dagger,k=ops[i]; bit=1<<k; occupied=state&bit!=0
        dagger==occupied && return 0,0
        isodd(count_ones(state&(bit-1))) && (sgn=-sgn)
        state=dagger ? state|bit : state&~bit
    end
    state,sgn
end

function truth_matrix(basis,terms::Vector{FockTerm})
    index=Dict(s=>i for (i,s) in enumerate(basis)); H=zeros(length(basis),length(basis))
    for (col,state) in enumerate(basis), term in terms
        output,sgn=apply_global(state,term.ops); sgn==0 && continue
        row=get(index,output,0); row==0 || (H[row,col]+=sgn*term.coefficient)
    end
    H
end

function canonical_quartic(coefficient,o1,o2,o3,o4)
    (o1==o2 || o3==o4) && return nothing
    if o1>o2; o1,o2=o2,o1; coefficient=-coefficient; end
    if o3<o4; o3,o4=o4,o3; coefficient=-coefficient; end
    ops=((true,o1),(true,o2),(false,o3),(false,o4))
    ops,coefficient
end

"""Literal maximal-J transcription of FuzzifiED 1.3.0 DQCP Terms loops.

The maximal-spin Clebsch-Gordan coefficient is evaluated through its closed
binomial formula.  This keeps the m-scheme truth path independent of the
reduced backend's Wigner implementation.  The ordering and simplification are
the same orbital-major, creators-ascending, annihilators-descending convention
that was checked against the direct N=4 FuzzifiED Terms export.
"""
function literal_fuzzified_terms(N::Int)
    dicts=Dict(:Hden=>Dict{NTuple{4,Tuple{Bool,Int}},Float64}(),
               :Hpair=>Dict{NTuple{4,Tuple{Bool,Int}},Float64}())
    maxcg(k1,k2)=sqrt(float(binomial(N-1,k1)*binomial(N-1,k2))/
                      float(binomial(2N-2,k1+k2)))
    omega=((2,0),(3,1)); omega_dag=((0,2),(1,3))
    function accumulate!(which,coef,o1,o2,o3,o4)
        item=canonical_quartic(coef,o1,o2,o3,o4); item===nothing && return
        ops,value=item; dicts[which][ops]=get(dicts[which],ops,0.0)+value
    end
    for k1 in 0:N-1,k2 in 0:N-1,k3 in 0:N-1
        k4=k1+k2-k3; 0<=k4<N || continue
        coef=maxcg(k1,k2)*maxcg(k4,k3); abs(coef)>1e-15 || continue
        for f1 in 0:3,f2 in 0:3
            accumulate!(:Hden,coef,4k1+f1,4k2+f2,4k3+f2,4k4+f1)
        end
        for (f1,f2) in omega,(f3,f4) in omega_dag
            accumulate!(:Hpair,coef,4k1+f1,4k2+f2,4k3+f3,4k4+f4)
        end
    end
    Dict(which=>[FockTerm(v,k) for (k,v) in sort(collect(d);by=first) if abs(v)>1e-14]
         for (which,d) in dicts)
end

"""Apply normal-ordered Fock terms between explicit bitstring bases."""
function truth_action(src,dst,terms,x::AbstractVector{Float64})
    length(src)==length(x) || throw(DimensionMismatch())
    index=Dict(s=>i for (i,s) in enumerate(dst)); y=zeros(length(dst))
    for (col,state) in enumerate(src)
        amp=x[col]; amp==0 && continue
        for term in terms
            coef,ops = term isa FockTerm ? (term.coefficient,term.ops) : term
            output,sgn=apply_ops(state,ops); sgn==0 && continue
            row=get(index,output,0); row==0 || (y[row]+=sgn*coef*amp)
        end
    end
    y
end
truth_action(basis,terms,x::AbstractVector{Float64})=truth_action(basis,basis,terms,x)

function tree_channel_column(sector,c::FourChannel,local_column::Int)
    1<=local_column<=channel_size(c) || throw(BoundsError())
    t=sector.tower; N=sector.N; amplitudes=Dict{Int,Float64}()
    z=local_column-1; r24=z%m24(c); r13=z÷m24(c)
    a4=r24%c.m4+1; a2=r24÷c.m4+1
    a3=r13%c.m3+1; a1=r13÷c.m3+1
    for M1 in -c.two_J1:2:c.two_J1,M3 in -c.two_J3:2:c.two_J3
        M13=M1+M3; abs(M13)<=c.two_J13 || continue
        cg13=cg(c.two_J1,M1,c.two_J3,M3,c.two_J13,M13); cg13==0 && continue
        V1=leaf_states(t,c.n1,c.two_J1,M1); V3=leaf_states(t,c.n3,c.two_J3,M3)
        b1=get(blocks(t,c.n1),M1,Int[]); b3=get(blocks(t,c.n3),M3,Int[])
        for M2 in -c.two_J2:2:c.two_J2,M4 in -c.two_J4:2:c.two_J4
            M24=M2+M4; M13+M24==sector.two_L || continue
            abs(M24)<=c.two_J24 || continue
            cg24=cg(c.two_J2,M2,c.two_J4,M4,c.two_J24,M24); cg24==0 && continue
            cgout=cg(c.two_J13,M13,c.two_J24,M24,sector.two_L,sector.two_L)
            cgout==0 && continue
            V2=leaf_states(t,c.n2,c.two_J2,M2); V4=leaf_states(t,c.n4,c.two_J4,M4)
            b2=get(blocks(t,c.n2),M2,Int[]); b4=get(blocks(t,c.n4),M4,Int[])
            angular=cg13*cg24*cgout
            for (i1,s1) in enumerate(b1),(i3,s3) in enumerate(b3),
                (i2,s2) in enumerate(b2),(i4,s4) in enumerate(b4)
                value=angular*V1[i1,a1]*V3[i3,a3]*V2[i2,a2]*V4[i4,a4]
                value==0 && continue
                state,sgn=leaf_product_global(N,s1,s3,s2,s4)
                amplitudes[state]=get(amplitudes,state,0.0)+sgn*value
            end
        end
    end
    filter!(pair -> abs(last(pair))>1e-14,amplitudes)
    amplitudes
end

function sparse_truth_action(amplitudes::Dict{Int,Float64},terms)
    out=Dict{Int,Float64}()
    for (state,amplitude) in amplitudes,term in terms
        coef,ops = term isa FockTerm ? (term.coefficient,term.ops) : term
        output,sgn=apply_ops(state,ops); sgn==0 && continue
        out[output]=get(out,output,0.0)+sgn*coef*amplitude
    end
    filter!(pair -> abs(last(pair))>1e-14,out)
    out
end

sparse_dot(a::Dict{Int,Float64},b::Dict{Int,Float64}) =
    length(a)<length(b) ? sum(value*get(b,state,0.0) for (state,value) in a) :
                         sum(get(a,state,0.0)*value for (state,value) in b)

function directional_transfer_terms(N::Int)
    maxcg(k1,k2)=sqrt(float(binomial(N-1,k1)*binomial(N-1,k2))/
                      float(binomial(2N-2,k1+k2)))
    terms=FockTerm[]
    for k1 in 0:N-1,k3 in 0:N-1,k2 in 0:N-1,k4 in 0:N-1
        k1+k3==k2+k4 || continue
        coef=maxcg(k1,k3)*maxcg(k2,k4)
        ops=((true,4k1),(true,4k3+2),(false,4k4+3),(false,4k2+1))
        push!(terms,FockTerm(coef,ops))
    end
    terms
end

function sparse_truth_block(sector,oi,ii,terms)
    o=sector.channels[oi]; i=sector.channels[ii]
    left=[tree_channel_column(sector,o,k) for k in 1:channel_size(o)]
    B=zeros(channel_size(o),channel_size(i))
    for column in 1:channel_size(i)
        psi=tree_channel_column(sector,i,column)
        y=sparse_truth_action(psi,terms)
        for row in 1:channel_size(o); B[row,column]=sparse_dot(left[row],y); end
    end
    B
end

function packed_block(A::PackedCSC,sector::PackedFourSector,oi,ii)
    o=sector.channels[oi]; i=sector.channels[ii]
    B=zeros(channel_size(o),channel_size(i))
    firstrow=o.offset+1; lastrow=o.offset+channel_size(o)
    for local_column in 1:channel_size(i)
        column=i.offset+local_column
        for pointer in A.colptr[column]:A.colptr[column+1]-1
            row=Int(A.rowval[pointer]); firstrow<=row<=lastrow || continue
            B[row-o.offset,local_column]=A.nzval[pointer]
        end
    end
    B
end

function lanczos_lowest(A::AbstractMatrix{Float64};nev::Int=4,krylov_dim::Int=160)
    n=size(A,1); m=min(krylov_dim,n)
    Q=zeros(n,m); alpha=zeros(m); beta=zeros(max(m-1,0))
    q=[sin(0.137i)+cos(0.071i*i) for i in 1:n]; q./=norm(q)
    previous=zeros(n); z=zeros(n); coefficients=zeros(m); used=m
    for iteration in 1:m
        Q[:,iteration]=q
        mul!(z,A,q)
        iteration>1 && (z .-= beta[iteration-1].*previous)
        alpha[iteration]=dot(q,z); z .-= alpha[iteration].*q
        # Two-pass full reorthogonalization is cheap relative to the packed
        # Hamiltonian action and keeps multiplicity-induced degeneracies clean.
        for _ in 1:2
            basis=view(Q,:,1:iteration)
            weights=view(coefficients,1:iteration)
            mul!(weights,transpose(basis),z)
            mul!(z,basis,weights,-1.0,1.0)
        end
        iteration==m && break
        beta[iteration]=norm(z)
        if beta[iteration]<1e-13
            used=iteration; break
        end
        copyto!(previous,q)
        @. q=z/beta[iteration]
    end
    T=SymTridiagonal(alpha[1:used],beta[1:used-1]); F=eigen(T)
    take=min(nev,used); energies=F.values[1:take]
    vectors=view(Q,:,1:used)*F.vectors[:,1:take]; residuals=Float64[]
    Av=zeros(n)
    for column in 1:take
        v=view(vectors,:,column); mul!(Av,A,v)
        push!(residuals,norm(Av-energies[column]*v)/max(norm(Av),abs(energies[column]),1.0))
    end
    energies,vectors,residuals,used
end

function global_pair_terms(N,pair,K,Q)
    j=N-1; out=Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k1 in 0:N-1,k2 in 0:N-1
        v=cg(j,2k1-j,j,2k2-j,K,Q); v==0 && continue
        push!(out,(v,[(true,4k1+pair[1]),(true,4k2+pair[2])]))
    end
    out
end

function global_block_operator(src,dst,terms)
    index=Dict(s=>i for (i,s) in enumerate(dst)); A=zeros(length(dst),length(src))
    for (col,state) in enumerate(src),(coef,ops) in terms
        output,sgn=apply_ops(state,ops); sgn==0 && continue
        row=get(index,output,0); row==0 || (A[row,col]+=sgn*coef)
    end
    A
end

function directional_transfer_truth(N,basis,M,q1,q2)
    K=2*(N-1); H=zeros(length(basis),length(basis))
    for Q in -K:2:K
        src=global_basis(N,2N-2,M-Q,q1,q2)
        C13=global_block_operator(src,basis,global_pair_terms(N,(0,2),K,Q))
        C24=global_block_operator(src,basis,global_pair_terms(N,(1,3),K,Q))
        H .+= C13*C24'
    end
    H
end

relerr(A,B)=norm(A-B)/max(norm(B),1.0)

function validate_n4(terms_path::AbstractString)
    sector=build_sector(4;two_L=0,q1=0,q2=0)
    basis,U=build_utree(sector)
    terms=read_fuzzified_terms(terms_path)
    Hm_den=truth_matrix(basis,terms[:Hden]); Hm_pair=truth_matrix(basis,terms[:Hpair])
    Htruth_den=U'*Hm_den*U; Htruth_pair=U'*Hm_pair*U
    Hden=dense_component(sector,:Hden); Hpair=dense_component(sector,:Hpair)
    Hforward=dense_component(sector,:transfer_forward)
    Hmforward=directional_transfer_truth(4,basis,0,0,0); Htruth_forward=U'*Hmforward*U

    # Maximum individual channel-block transfer residual, Eq. (19).
    maxblock=0.0; checked=0
    for task in sector.transfer_forward_tasks
        co=sector.channels[task.out_channel]; ci=sector.channels[task.in_channel]
        rows=co.offset+1:co.offset+channel_size(co); cols=ci.offset+1:ci.offset+channel_size(ci)
        ref=Htruth_forward[rows,cols]; got=Hforward[rows,cols]
        maxblock=max(maxblock,relerr(got,ref)); checked+=1
    end

    gram=norm(U'*U-I); t=Tower(4)
    # Global L+ truth check in orbital-major basis.
    basis1=global_basis(4,8,2,0,0)
    termsLp=Tuple{Float64,Vector{Tuple{Bool,Int}}}[]; jj=15/4
    for k in 0:2,f in 0:3
        m=k-1.5; push!(termsLp,(sqrt(jj-m*(m+1)),[(true,4(k+1)+f),(false,4k+f)]))
    end
    Lp=global_block_operator(basis,basis1,termsLp); hwres=norm(Lp*U)

    x=[sin(0.37i)+cos(0.19i) for i in 1:sector.dim]
    matvec_den=norm(FourOperator(sector,:Hden)*x-Hden*x)/max(norm(Hden*x),1.0)
    matvec_pair=norm(FourOperator(sector,:Hpair)*x-Hpair*x)/max(norm(Hpair*x),1.0)
    combo=Hden-0.915Hpair; combo_truth=Htruth_den-0.915Htruth_pair
    spectrum_den=maximum(abs.(eigvals(Symmetric(Hden))-eigvals(Symmetric(Htruth_den))))
    spectrum_pair=maximum(abs.(eigvals(Symmetric(Hpair))-eigvals(Symmetric(Htruth_pair))))
    spectrum_combo=maximum(abs.(eigvals(Symmetric(combo))-eigvals(Symmetric(combo_truth))))
    (
        sector=sector,basis=basis,Utree=U,Hden=Hden,Hpair=Hpair,
        Htruth_den=Htruth_den,Htruth_pair=Htruth_pair,
        channel_dimension=sector.dim,utree_shape=size(U),utree_gram=gram,
        utree_highest_weight=hwres,pandya_residual=sector.pandya_residual,
        transfer_relative=relerr(Hforward,Htruth_forward),
        transfer_max_block_relative=maxblock,transfer_blocks_checked=checked,
        hden_relative=relerr(Hden,Htruth_den),hpair_relative=relerr(Hpair,Htruth_pair),
        hden_hermiticity=norm(Hden-Hden')/max(norm(Hden),1.0),
        hpair_hermiticity=norm(Hpair-Hpair')/max(norm(Hpair),1.0),
        spectrum_hden=spectrum_den,spectrum_hpair=spectrum_pair,
        spectrum_combo=spectrum_combo,matvec_hden=matvec_den,matvec_hpair=matvec_pair,
    )
end

function validate_n6(;samples::Int=2,nev::Int=6)
    N=6
    sector=nothing
    build_seconds=@elapsed sector=build_sector(N;two_L=0,q1=0,q2=0)
    basis=Int[]; U=zeros(0,0)
    utree_seconds=@elapsed basis,U=build_utree(sector)
    gram=norm(U'*U-I)

    terms=literal_fuzzified_terms(N)
    den_errors=Float64[]; pair_errors=Float64[]; hw_errors=Float64[]
    basis1=global_basis(N,2N,2,0,0); jj=0.25*(N-1)*(N+1)
    raising=Tuple{Float64,Vector{Tuple{Bool,Int}}}[]
    for k in 0:N-2,f in 0:3
        m=k-0.5*(N-1)
        push!(raising,(sqrt(jj-m*(m+1)),[(true,4(k+1)+f),(false,4k+f)]))
    end
    truth_compare_seconds=@elapsed begin
        for sample in 1:samples
            x=[sin((0.11+0.03sample)*i)+cos((0.07+0.02sample)*i*i) for i in 1:sector.dim]
            x./=norm(x); xm=U*x
            yden=FourOperator(sector,:Hden)*x
            ypair=FourOperator(sector,:Hpair)*x
            truth_den=U'*truth_action(basis,terms[:Hden],xm)
            truth_pair=U'*truth_action(basis,terms[:Hpair],xm)
            push!(den_errors,norm(yden-truth_den)/max(norm(truth_den),1.0))
            push!(pair_errors,norm(ypair-truth_pair)/max(norm(truth_pair),1.0))
            push!(hw_errors,norm(truth_action(basis,basis1,raising,xm)))
        end
    end

    probe=[sin(0.37i)+cos(0.19i) for i in 1:sector.dim]
    denop=FourOperator(sector,:Hden); pairop=FourOperator(sector,:Hpair)
    denop*probe; pairop*probe
    matvec_hden_seconds=@elapsed denop*probe
    matvec_hpair_seconds=@elapsed pairop*probe

    # The reduced 556-dimensional dense matrices are small; only the forbidden
    # 23096^2 m-scheme truth matrix is kept matrix-free.
    Hden=zeros(0,0); Hpair=zeros(0,0)
    reduced_dense_seconds=@elapsed begin
        Hden=dense_component(sector,:Hden); Hpair=dense_component(sector,:Hpair)
    end
    H=Hden-0.915Hpair; decomposition_seconds=@elapsed F=eigen(Symmetric(H))
    take=min(nev,length(F.values)); energies=F.values[1:take]
    residuals=Float64[]
    for p in 1:take
        v=F.vectors[:,p]; Hv=denop*v-0.915*(pairop*v)
        push!(residuals,norm(Hv-energies[p]*v)/max(norm(Hv),abs(energies[p]),1.0))
    end
    dense_probe_den=norm(denop*probe-Hden*probe)/max(norm(Hden*probe),1.0)
    dense_probe_pair=norm(pairop*probe-Hpair*probe)/max(norm(Hpair*probe),1.0)

    (
        sector=sector,basis=basis,Utree=U,
        channel_dimension=sector.dim,mscheme_dimension=length(basis),
        channel_count=length(sector.channels),
        hden_task_count=length(sector.hden_tasks),
        hpair_task_count=length(sector.hpair_tasks),
        transfer_forward_task_count=length(sector.transfer_forward_tasks),
        hden_truth_term_count=length(terms[:Hden]),
        hpair_truth_term_count=length(terms[:Hpair]),
        build_seconds=build_seconds,utree_seconds=utree_seconds,
        truth_compare_seconds=truth_compare_seconds,
        matvec_hden_seconds=matvec_hden_seconds,
        matvec_hpair_seconds=matvec_hpair_seconds,
        reduced_dense_seconds=reduced_dense_seconds,
        decomposition_seconds=decomposition_seconds,
        utree_gram=gram,highest_weight_sample_max=maximum(hw_errors),
        hden_sample_relative_max=maximum(den_errors),
        hpair_sample_relative_max=maximum(pair_errors),
        dense_probe_hden=dense_probe_den,dense_probe_hpair=dense_probe_pair,
        hden_hermiticity=norm(Hden-Hden')/max(norm(Hden),1.0),
        hpair_hermiticity=norm(Hpair-Hpair')/max(norm(Hpair),1.0),
        low_energies=energies,low_residuals=residuals,
    )
end

function validate_n8(;nev::Int=4,krylov_dim::Int=160,sample_pairs::Int=2)
    N=8; sector=nothing
    build_seconds=@elapsed sector=build_packed_sector(N;sample_pairs=sample_pairs)
    denop=PackedFourOperator(sector,:Hden)
    pairop=PackedFourOperator(sector,:Hpair)
    hop=PackedFourOperator(sector,:H)

    x=[sin(0.173i)+cos(0.097i*i) for i in 1:sector.dim]; x./=norm(x)
    z=[cos(0.131i)+sin(0.053i*i) for i in 1:sector.dim]; z./=norm(z)
    hop*x
    matvec_seconds=@elapsed hx=hop*x
    dx=denop*x; dz=denop*z; px=pairop*x; pz=pairop*z
    hermden=abs(dot(x,dz)-dot(dx,z))/max(norm(dx)*norm(z),norm(dz)*norm(x),1.0)
    hermpair=abs(dot(x,pz)-dot(px,z))/max(norm(px)*norm(z),norm(pz)*norm(x),1.0)

    literal=literal_fuzzified_terms(N); transfer_terms=directional_transfer_terms(N)
    density_errors=Float64[]; transfer_errors=Float64[]; tree_norm_errors=Float64[]
    block_seconds=@elapsed begin
        for (oi,ii) in sector.density_multiplicity_pairs
            got=packed_block(sector.hden,sector,oi,ii)
            ref=sparse_truth_block(sector,oi,ii,literal[:Hden])
            push!(density_errors,norm(got-ref)/max(norm(ref),1.0))
            for k in 1:channel_size(sector.channels[ii])
                psi=tree_channel_column(sector,sector.channels[ii],k)
                push!(tree_norm_errors,abs(sum(abs2,values(psi))-1.0))
            end
        end
        for (oi,ii) in sector.transfer_multiplicity_pairs
            got=packed_block(sector.transfer_forward,sector,oi,ii)
            ref=sparse_truth_block(sector,oi,ii,transfer_terms)
            push!(transfer_errors,norm(got-ref)/max(norm(ref),1.0))
            for k in 1:channel_size(sector.channels[ii])
                psi=tree_channel_column(sector,sector.channels[ii],k)
                push!(tree_norm_errors,abs(sum(abs2,values(psi))-1.0))
            end
        end
    end

    energies=Float64[]; vectors=zeros(sector.dim,0); residuals=Float64[]; iterations=0
    eigensolve_seconds=@elapsed energies,vectors,residuals,iterations =
        lanczos_lowest(hop;nev=nev,krylov_dim=krylov_dim)
    tower_mult=[(n,J,m) for n in 0:N for (J,m) in sort(collect(multiplets(sector.tower,n));by=first)
                if m>1]
    (
        sector=sector,channel_dimension=sector.dim,
        channel_count=length(sector.channels),
        multiplicity_channel_count=count(c -> channel_size(c)>1,sector.channels),
        maximum_channel_size=maximum(channel_size,sector.channels),
        tower_multiplicity_sectors=tower_mult,
        hden_task_count=sector.hden_task_count,
        hpair_task_count=sector.hpair_base_task_count+2sector.transfer_forward_task_count,
        transfer_forward_task_count=sector.transfer_forward_task_count,
        hden_nnz=length(sector.hden.nzval),
        hpair_base_nnz=length(sector.hpair_base.nzval),
        transfer_forward_nnz=length(sector.transfer_forward.nzval),
        packed_bytes=Base.summarysize(sector),build_seconds=build_seconds,
        matvec_seconds=matvec_seconds,block_truth_seconds=block_seconds,
        eigensolve_seconds=eigensolve_seconds,
        hden_hermiticity=hermden,hpair_hermiticity=hermpair,
        finite_action=all(isfinite,hx),
        density_block_relative_max=maximum(density_errors),
        transfer_block_relative_max=maximum(transfer_errors),
        density_blocks_checked=length(density_errors),
        transfer_blocks_checked=length(transfer_errors),
        selected_tree_norm_max=maximum(tree_norm_errors),
        low_energies=energies,low_residuals=residuals,
        ritz_norm_max=maximum(abs.(vec(sum(abs2,vectors;dims=1)).-1.0)),
        lanczos_iterations=iterations,
    )
end

"""Compare the block-lazy action with the previously accepted implementation.

N=4 and N=6 use the explicit factorized `FourOperator`; N=8 uses the packed
CSC implementation.  Only deterministic vectors are compared, so this gate
does not construct a dense matrix or an m-scheme tree.
"""
function validate_block_lazy_equivalence(N::Int)
    N in (4,6,8) || error("block-lazy equivalence gate is defined for N=4,6,8")
    block_sector=nothing
    block_build_seconds=@elapsed block_sector=build_block_lazy_sector(N)
    reference_sector=nothing
    reference_build_seconds = if N<=6
        @elapsed reference_sector=build_sector(N)
    else
        @elapsed reference_sector=build_packed_sector(N;sample_pairs=0)
    end
    x=[sin(0.173i)+cos(0.097i*i) for i in 1:block_sector.dim]; x./=norm(x)
    block_den=BlockLazyOperator(block_sector,:Hden)*x
    block_pair=BlockLazyOperator(block_sector,:Hpair)*x
    if N<=6
        reference_den=FourOperator(reference_sector,:Hden)*x
        reference_pair=FourOperator(reference_sector,:Hpair)*x
    else
        reference_den=PackedFourOperator(reference_sector,:Hden)*x
        reference_pair=PackedFourOperator(reference_sector,:Hpair)*x
    end
    result=(
        N=N,dimension=block_sector.dim,group_count=length(block_sector.groups),
        hden_block_task_count=length(block_sector.hden_tasks),
        hpair_base_block_task_count=length(block_sector.hpair_base_tasks),
        transfer_forward_block_task_count=length(block_sector.transfer_forward_tasks),
        block_build_seconds=block_build_seconds,
        reference_build_seconds=reference_build_seconds,
        block_bytes=Base.summarysize(block_sector),
        reference_bytes=Base.summarysize(reference_sector),
        hden_relative=norm(block_den-reference_den)/max(norm(reference_den),1.0),
        hpair_relative=norm(block_pair-reference_pair)/max(norm(reference_pair),1.0),
    )
    # The N=8 reference owns about 1 GiB of CSC storage.  Release it before a
    # caller proceeds to the N=9 resource measurement.
    block_sector=nothing; reference_sector=nothing
    block_den=nothing; block_pair=nothing; reference_den=nothing; reference_pair=nothing
    GC.gc()
    result
end

# MSVCRT's clock() has CLOCKS_PER_SEC=1000.  This is intentionally local to the
# Windows Julia 1.10.12 resource runner; wall timings remain the portable
# primary measurements.
process_cpu_seconds()=ccall(:clock,Cint,())/1000.0

"""N=9 additive-q00, L=0 block-lazy resource and low-spectrum regression.

The backend stores compatibility-joined cluster blocks, never channel edges,
packed CSC, a dense Hamiltonian, or Utree.  `Hpair` stores 24->13 transfer once
and applies its algebraic transpose for the reverse direction.
"""
function validate_n9(;nev::Int=4,krylov_dim::Int=120)
    N=9
    preflight=nothing
    preflight_wall_start=time(); preflight_cpu_start=process_cpu_seconds()
    preflight=build_sector(N;build_tasks=false)
    preflight_wall_seconds=time()-preflight_wall_start
    preflight_cpu_seconds=process_cpu_seconds()-preflight_cpu_start

    GC.gc(); build_rss_before=Sys.maxrss()
    sector=nothing
    build_wall_start=time(); build_cpu_start=process_cpu_seconds()
    sector=build_block_lazy_sector(N)
    build_wall_seconds=time()-build_wall_start
    build_cpu_seconds=process_cpu_seconds()-build_cpu_start
    build_peak_rss_bytes=Sys.maxrss()

    denop=BlockLazyOperator(sector,:Hden)
    pairop=BlockLazyOperator(sector,:Hpair)
    hop=BlockLazyOperator(sector,:H)
    x=[sin(0.173i)+cos(0.097i*i) for i in 1:sector.dim]; x./=norm(x)
    z=[cos(0.131i)+sin(0.053i*i) for i in 1:sector.dim]; z./=norm(z)

    # Warm once, then retain wall and process CPU for one steady tuned action.
    hx=hop*x
    matvec_wall_start=time(); matvec_cpu_start=process_cpu_seconds()
    hx=hop*x
    matvec_wall_seconds=time()-matvec_wall_start
    matvec_cpu_seconds=process_cpu_seconds()-matvec_cpu_start
    matvec_peak_rss_bytes=Sys.maxrss()

    dx=denop*x; dz=denop*z; px=pairop*x; pz=pairop*z
    hermden=abs(dot(x,dz)-dot(dx,z))/max(norm(dx)*norm(z),norm(dz)*norm(x),1.0)
    hermpair=abs(dot(x,pz)-dot(px,z))/max(norm(px)*norm(z),norm(pz)*norm(x),1.0)

    energies=Float64[]; vectors=zeros(sector.dim,0)
    residuals=Float64[]; iterations=0
    eig_wall_start=time(); eig_cpu_start=process_cpu_seconds()
    energies,vectors,residuals,iterations =
        lanczos_lowest(hop;nev=nev,krylov_dim=krylov_dim)
    eig_wall_seconds=time()-eig_wall_start
    eig_cpu_seconds=process_cpu_seconds()-eig_cpu_start
    eig_peak_rss_bytes=Sys.maxrss()
    tower_mult=[(n,J,m) for n in 0:N
                for (J,m) in sort(collect(multiplets(preflight.tower,n));by=first)
                if m>1]
    (
        sector=sector,channel_dimension=sector.dim,
        channel_count=length(sector.channels),group_count=length(sector.groups),
        multiplicity_channel_count=count(c -> channel_size(c)>1,sector.channels),
        maximum_channel_size=maximum(channel_size,sector.channels),
        tower_multiplicity_sectors=tower_mult,
        preflight_hden_task_count=length(preflight.hden_tasks),
        preflight_hpair_task_count=length(preflight.hpair_tasks),
        preflight_transfer_task_count=length(preflight.transfer_forward_tasks),
        hden_block_task_count=length(sector.hden_tasks),
        hpair_base_block_task_count=length(sector.hpair_base_tasks),
        transfer_forward_block_task_count=length(sector.transfer_forward_tasks),
        preflight_wall_seconds=preflight_wall_seconds,
        preflight_cpu_seconds=preflight_cpu_seconds,
        build_wall_seconds=build_wall_seconds,build_cpu_seconds=build_cpu_seconds,
        matvec_wall_seconds=matvec_wall_seconds,matvec_cpu_seconds=matvec_cpu_seconds,
        eigensolve_wall_seconds=eig_wall_seconds,eigensolve_cpu_seconds=eig_cpu_seconds,
        block_bytes=Base.summarysize(sector),build_rss_before_bytes=build_rss_before,
        build_peak_rss_bytes=build_peak_rss_bytes,
        matvec_peak_rss_bytes=matvec_peak_rss_bytes,
        eigensolve_peak_rss_bytes=eig_peak_rss_bytes,
        julia_threads=Threads.nthreads(),blas_threads=BLAS.get_num_threads(),
        finite_action=all(isfinite,hx),action_norm=norm(hx),
        hden_hermiticity=hermden,hpair_hermiticity=hermpair,
        low_energies=energies,low_residuals=residuals,
        ritz_norm_max=maximum(abs.(vec(sum(abs2,vectors;dims=1)).-1.0)),
        lanczos_iterations=iterations,
    )
end

end # module

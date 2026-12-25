# Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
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
    # One slot per n1; tuples are unique, so the final sort gives a
    # thread-count-independent channel order.
    slots=[NTuple{14,Int}[] for _ in 0:t.N]
    Threads.@threads :dynamic for n1 in 0:t.N
        acc=slots[n1+1]
        for n3 in 0:t.N, n2 in 0:t.N, n4 in 0:t.N
            n1+n3+n2+n4==2t.N || continue; n1-n3==q1 || continue; n2-n4==q2 || continue
            ms1=multiplets(t,n1); ms3=multiplets(t,n3); ms2=multiplets(t,n2); ms4=multiplets(t,n4)
            for (J1,a1) in sort(collect(ms1);by=first), (J3,a3) in sort(collect(ms3);by=first),
                (J2,a2) in sort(collect(ms2);by=first), (J4,a4) in sort(collect(ms4);by=first)
                for J13 in abs(J1-J3):2:J1+J3, J24 in abs(J2-J4):2:J2+J4
                    triangle(J13,J24,two_L) || continue
                    push!(acc,(n1,n3,n2,n4,J1,J3,J2,J4,J13,J24,a1,a3,a2,a4))
                end
            end
        end
    end
    raw=NTuple{14,Int}[]
    for s in slots; append!(raw,s); end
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

# cluster_pair_create is a pure function of (N,K,cluster keys), but the
# pair-scalar sum re-evaluates each (out,low) pair for every input state --
# tens of millions of redundant kron/ninej evaluations at N=9.  Results are
# shared through sharded global caches (one lock per shard) so parallel table
# builds never serialize on a single dictionary.
const _PAIR_CREATE_SHARDS=[Dict{Any,Union{Nothing,Matrix{Float64}}}() for _ in 1:64]
const _PAIR_CREATE_LOCKS=[ReentrantLock() for _ in 1:64]

function cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na+1 && o.nb==i.nb+1 || return nothing
    triangle(i.Jc,K,o.Jc) || return nothing
    key=(t.N,K,cluster_key(o),cluster_key(i))
    shard=Int(hash(key)%length(_PAIR_CREATE_SHARDS))+1
    # Keep lookup, computation, and insertion in the shard's critical section.
    # clear_atomic_caches! takes the same lock, so it cannot clear midway
    # through an in-flight fill and then have that fill publish stale storage.
    lock(_PAIR_CREATE_LOCKS[shard]) do
      get!(_PAIR_CREATE_SHARDS[shard],key) do
        Ra=rme_create1(t,i.na,o.Ja,i.Ja); Rb=rme_create1(t,i.nb,o.Jb,i.Jb)
        (Ra===nothing || Rb===nothing) && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,t.two_j,t.two_j,K,o.Ja,o.Jb,o.Jc)
        nine==0 && return nothing
        coef=phase(i.na)*sqrt((i.Jc+1.0)*(o.Jc+1.0)*(K+1.0))*nine
        coef*kron(Ra,Rb)
      end
    end
end

function cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)
    Rp=cluster_pair_create(t,top,low,K); Rp===nothing && return nothing
    phase((K+low.Jc-top.Jc)÷2)*Matrix(Rp')
end

function cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na && o.nb==i.nb && o.Jc==i.Jc || return nothing
    key=(t.N,o.na,o.nb,o.Ja,o.Jb,o.Jc,i.Ja,i.Jb,i.Jc,K)
    _cached_compute(t.pair_scalar_cache,key,_PAIR_SCALAR_LOCK) do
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
    # Each lam block is independent; the residual/coefficient accumulation
    # below runs serially in ascending lam order, exactly like the serial code.
    lams=collect(0:2:2j)
    per_lam=Vector{Tuple{Array{Float64,4},Float64,Float64}}(undef,length(lams))
    Threads.@threads :dynamic for li in eachindex(lams)
        lam=lams[li]; Bl=zeros(size(G))
        for mu in -lam:2:lam
            A=t_coefficient_matrix(N,lam,mu); C=t_coefficient_matrix(N,lam,-mu)
            p=phase(mu÷2)
            for i4 in 1:N,i2 in 1:N,i3 in 1:N,i1 in 1:N
                Bl[i1,i3,i2,i4]+=p*A[i1,i3]*C[i2,i4]
            end
        end
        nl=sum(abs2,Bl)
        per_lam[li]=(Bl,nl,nl<1e-14 ? 0.0 : dot(vec(Bl),vec(G))/nl)
    end
    out=Dict{Int,Float64}(); recon=zeros(size(G))
    for (li,lam) in enumerate(lams)
        B,norm2,c=per_lam[li]
        norm2<1e-14 && continue
        abs(c)>1e-14 && (out[lam]=c; recon .+= c.*B)
    end
    residual=maximum(abs,G.-recon); residual<1e-12 || error("Pandya residual $residual")
    out,residual
end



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

function four_channels(t::Tower,two_L::Int,q1::Int,q2::Int;parallel=Threads.nthreads()>1 && t.N>=8)
    multiplet_lists=[sort(collect(multiplets(t,n));by=first) for n in 0:t.N]
    occupations=sort!([(n1,n3,n2,n4) for n1 in 0:t.N for n3 in 0:t.N
        for n2 in 0:t.N for n4 in 0:t.N
        if n1+n3+n2+n4==2t.N && n1-n3==q1 && n2-n4==q2])
    pieces=Vector{Vector{NTuple{14,Int}}}(undef,length(occupations))
    foreach_chunk(length(occupations);workers=parallel ? min(16,Threads.nthreads()) : 1,grain=1) do index
        local n1,n3,n2,n4=occupations[index]
        local raw=NTuple{14,Int}[]
        for (J1,a1) in multiplet_lists[n1+1], (J3,a3) in multiplet_lists[n3+1],
            (J2,a2) in multiplet_lists[n2+1], (J4,a4) in multiplet_lists[n4+1]
            for J13 in abs(J1-J3):2:J1+J3, J24 in abs(J2-J4):2:J2+J4
                triangle(J13,J24,two_L) || continue
                push!(raw,(n1,n3,n2,n4,J1,J3,J2,J4,J13,J24,a1,a3,a2,a4))
            end
        end
        pieces[index]=sort!(raw)
    end
    out=FourChannel[];sizehint!(out,sum(length,pieces;init=0));offset=0
    for piece in pieces,r in piece
        c=FourChannel(r...,offset);push!(out,c);offset+=channel_size(c)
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
        return rmul!(kron(R,Matrix{Float64}(I,i.mb,i.mb)),coef)
    elseif active==:b
        o.Ja==i.Ja && o.ma==i.ma || return nothing
        R=rme_t(t,i.nb,k,o.Jb,i.Jb); R===nothing && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,0,k,k,i.Ja,o.Jb,o.Jc); nine==0 && return nothing
        coef=sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0)*(i.Ja+1.0))*nine
        return rmul!(kron(Matrix{Float64}(I,i.ma,i.ma),R),coef)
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
    rmul!(kron(Ra,Rb),coef)
end

function cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)
    Rp=cluster_pair_create(t,top,low,K); Rp===nothing && return nothing
    rmul!(Matrix(Rp'),phase((K+low.Jc-top.Jc)÷2))
end

function cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int;cache=true)
    o.na==i.na && o.nb==i.nb && o.Jc==i.Jc || return nothing
    key=(t.N,o.na,o.nb,o.Ja,o.Jb,o.Jc,i.Ja,i.Jb,i.Jc,K)
    compute=() -> begin
        total=zeros(o.ma*o.mb,i.ma*i.mb)
        o.na>=1 && o.nb>=1 || return total
        for (Ja,ma) in sort(collect(multiplets(t,o.na-1));by=first),
            (Jb,mb) in sort(collect(multiplets(t,o.nb-1));by=first)
            for Jc in abs(Ja-Jb):2:Ja+Jb
                triangle(Jc,K,o.Jc) || continue
                low=ClusterState(o.na-1,o.nb-1,Ja,Jb,Jc,ma,mb)
                Ro=cluster_pair_create(t,o,low,K); Ri=cluster_pair_create(t,i,low,K)
                (Ro===nothing || Ri===nothing) && continue
                mul!(total,Ro,transpose(Ri),inv(o.Jc+1.0),1.0)
            end
        end
        total
    end
    cache ? get!(compute,t.pair_scalar_cache,key) : compute()
end

# Pandya projection for the four cross-cluster density pairs.
function t_coefficient_matrix(N,lam,mu)
    A=zeros(N,N)
    for (v,ops) in t_terms(N,lam,mu); A[ops[1][2]+1,ops[2][2]+1]+=v; end
    A
end

function pandya_coefficients(N::Int,K::Int;parallel=false)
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
    ranks=collect(0:2:2j)
    width=parallel ? min(4,Threads.nthreads()) : 1
    for first_index in 1:width:length(ranks)
        ids=first_index:min(first_index+width-1,length(ranks))
        pieces=Vector{Array{Float64,4}}(undef,length(ids))
        foreach_chunk(length(ids);workers=width,grain=1) do index
            local lam=ranks[ids[index]]
            local B=zeros(size(G))
            for mu in -lam:2:lam
                local A=t_coefficient_matrix(N,lam,mu)
                local C=t_coefficient_matrix(N,lam,-mu)
                local p=phase(mu÷2)
                for i4 in 1:N,i2 in 1:N,i3 in 1:N,i1 in 1:N
                    B[i1,i3,i2,i4]+=p*A[i1,i3]*C[i2,i4]
                end
            end
            pieces[index]=B
        end
        # Preserve the original rank-order reduction; at most four N^4 buffers.
        for (index,B) in enumerate(pieces)
            norm2=sum(abs2,B); norm2<1e-14 && continue
            c=dot(vec(B),vec(G))/norm2
            abs(c)>1e-14 && (out[ranks[ids[index]]]=c; recon .+= c.*B)
        end
    end
    residual=maximum(abs,G.-recon); residual<1e-12 || error("Pandya residual $residual")
    out,residual
end

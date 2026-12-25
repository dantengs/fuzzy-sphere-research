# Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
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
    build_lock::ReentrantLock
    leaves_ready::Bool
end
Tower(N)=Tower(N,N-1,Dict(),Dict(),Dict(),Dict(),Dict(),Dict(),ReentrantLock(),false)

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

# Populate the small shared leaf data once. Parallel transition workers only
# read these dictionaries and own disjoint output keys.
function prepare_transition_leaves!(t::Tower,ranks=0:2:2(t.N-1))
    t.leaves_ready && return t
    ranks=0:2:2(t.N-1)
    for n in 0:t.N;highest_weights(t,n);end
    for n in 0:t.N
        js=sort!(collect(keys(highest_weights(t,n))))
        for k in ranks,jo in js,ji in js;rme_t(t,n,k,jo,ji);end
        if n<t.N
            for jo in sort!(collect(keys(highest_weights(t,n+1)))),ji in js
                rme_create1(t,n,jo,ji)
            end
        end
    end
    t.leaves_ready=true
    t
end

function prepare_highest_weights!(t::Tower;parallel=false)
    lock(t.build_lock) do
        missing=[n for n in 0:t.N if !haskey(t.hw_cache,n)]
        if !parallel || length(missing)<2
            for n in missing;highest_weights(t,n);end
        else
            pieces=Vector{Tuple{Dict{Int,Vector{Int}},Dict{Int,Matrix{Float64}}}}(undef,length(missing))
            foreach_chunk(length(missing);grain=1) do index
                local n=missing[index]
                local temporary=Tower(t.N)
                local weights=highest_weights(temporary,n)
                pieces[index]=(temporary.blocks_cache[n],weights)
            end
            for (index,n) in enumerate(missing)
                t.blocks_cache[n],t.hw_cache[n]=pieces[index]
            end
        end
    end
    t
end

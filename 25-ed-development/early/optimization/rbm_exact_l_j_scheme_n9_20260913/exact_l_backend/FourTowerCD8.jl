module FourTowerCD8

"""Compact C=P*Ry and D8 actions on the four-tower exact-L basis.

The implementation never changes `FourTowerDQCP.jl`.  It derives each action
from the frozen `(1,3)|(2,4)` channel labels and the cached one-tower
highest-weight gauge.  A generator has one target channel per source channel;
nontrivial one-tower alpha spaces appear only as its small dense leaf block.
"""

using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerDQCP.jl"))
using .FourTowerDQCP

export CompactGenerator, CompactProjector, build_cd8, compact_projector,
       projector_rank, apply_projector, dense_isometry, validate_n4_cd8,
       validate_n6_cd8, validate_n8_cd8, n9_preflight, tree_truth_block,
       OrbitIsometry, orbit_isometry, lift, restrict, CompactOperator, leakage,
       n9_compact_matvec

struct SignedTransform
    perm::Vector{Int}       # zero-based image of a zero-based global mode
    ph::Bool
    fac::Vector{Int}
    vacuum_phase::Int
end

function compose(after::SignedTransform, before::SignedTransform)
    size=length(after.perm)
    perm=[after.perm[before.perm[i]+1] for i in 1:size]
    fac=[before.fac[i]*after.fac[before.perm[i]+1] for i in 1:size]
    # The only particle-hole composition used below is C=P*Ry.  Its missing
    # full-state phase is exactly the census convention.
    inv=sum(after.perm[i]>after.perm[j] for i in 1:size for j in i+1:size)
    rel=(-1)^(inv + count(==(-1),after.fac) + (after.ph ? size*(size-1)÷2 : 0))
    SignedTransform(perm,xor(after.ph,before.ph),fac,
                    after.vacuum_phase*before.vacuum_phase*(before.ph ? rel : 1))
end

function dqcp_generators(N::Int)
    mapflavour(p)=[4k+p[f+1] for k in 0:N-1 for f in 0:3]
    p=SignedTransform(mapflavour([2,3,0,1]),true,
                      [(-1,-1,1,1)[f+1] for _ in 0:N-1 for f in 0:3],1)
    x1=SignedTransform(mapflavour([2,1,0,3]),false,
                       [(-1,1,1,1)[f+1] for _ in 0:N-1 for f in 0:3],1)
    x2=SignedTransform(mapflavour([0,3,2,1]),false,
                       [(1,-1,1,1)[f+1] for _ in 0:N-1 for f in 0:3],1)
    x=SignedTransform(mapflavour([1,0,3,2]),false,ones(Int,4N),1)
    ry=SignedTransform([4*(N-1-k)+f for k in 0:N-1 for f in 0:3],false,
                       [isodd(k) ? -1 : 1 for k in 0:N-1 for _ in 0:3],1)
    (C=compose(p,ry), X1=x1, X2=x2, X=x)
end

function signed_apply(g::SignedTransform,state::Int)
    occupied=[i-1 for i in 1:length(g.perm) if state & (1<<(i-1)) != 0]
    image=[g.perm[i+1] for i in occupied]
    inv=sum((image[i]>image[j] for i in eachindex(image) for j in i+1:length(image));init=0)
    exponent=inv + (g.ph ? sum(image;init=0) : 0) + count(i -> g.fac[i+1]==-1,occupied)
    out=foldl((bits,i)->bits | (1<<i),image;init=0)
    g.ph && (out ⊻= (1<<length(g.perm))-1)
    out,g.vacuum_phase*(-1)^exponent
end

"""The same signed action restricted to a single tower Fock space."""
function local_apply(g::SignedTransform,N::Int,source_flavour::Int,state::Int)
    image=Int[]; fac=Int[]
    for k in 0:N-1
        mode=4k+source_flavour
        push!(image,g.perm[mode+1]÷4); push!(fac,g.fac[mode+1])
    end
    occupied=[k for k in 0:N-1 if state & (1<<k) != 0]
    mapped=[image[k+1] for k in occupied]
    inv=sum((mapped[i]>mapped[j] for i in eachindex(mapped) for j in i+1:length(mapped));init=0)
    exponent=inv + (g.ph ? sum(mapped;init=0) : 0) + count(k -> fac[k+1]==-1,occupied)
    out=foldl((bits,k)->bits | (1<<k),mapped;init=0)
    g.ph && (out ⊻= (1<<N)-1)
    out,(-1)^exponent
end

struct ChannelAction
    out_channel::Int
    coefficient::Float64
    block::Matrix{Float64}
end

struct CompactGenerator <: AbstractMatrix{Float64}
    name::Symbol
    dim::Int
    actions::Vector{ChannelAction} # indexed by input channel
    channels::Vector{FourTowerDQCP.FourChannel}
end
Base.size(A::CompactGenerator)=(A.dim,A.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactGenerator,
                            x::AbstractVector{Float64})
    fill!(y,0.0)
    for (input,action) in enumerate(A.actions)
        ci=A.channels[input]; co=A.channels[action.out_channel]
        xr=@view x[ci.offset+1:ci.offset+FourTowerDQCP.channel_size(ci)]
        yr=@view y[co.offset+1:co.offset+FourTowerDQCP.channel_size(co)]
        yr .+= action.coefficient .* (action.block*xr)
    end
    y
end
Base.:*(A::CompactGenerator,x::AbstractVector{Float64})=mul!(zeros(A.dim),A,x)

struct CompactProjector
    c::CompactGenerator
    x1::CompactGenerator
    x2::CompactGenerator
    x::CompactGenerator
end

"""Block-orbit isometry for C+ W+++ without a global full-by-compact matrix.

`Q` is stored only inside a connected channel orbit (at most the finite
C x D8 orbit of one FourChannel and its alpha block).  Thus `lift` and
`restrict` are exact adjoints but N=9 never materializes a 213944 x 14238
array.  In multiplicity-free orbits Q reduces to the usual index/sign/
normalization coefficients; alpha-bearing orbits retain their necessary small
orthogonal coefficient block.
"""
struct CompactOrbit
    full_ranges::Vector{UnitRange{Int}}
    compact_range::UnitRange{Int}
    q::Matrix{Float64}
end
struct OrbitIsometry
    full_dimension::Int
    compact_dimension::Int
    full_to_compact::Vector{Int} # full channel -> compact orbit number
    orbits::Vector{CompactOrbit}
end

function orbit_isometry(P::CompactProjector)
    generators=(P.c,P.x1,P.x2,P.x); channels=P.c.channels; seen=falses(length(channels))
    owner=zeros(Int,length(channels)); orbits=CompactOrbit[]; compact_offset=0
    for seed in eachindex(channels)
        seen[seed] && continue
        members=Int[]; stack=[seed]; seen[seed]=true
        while !isempty(stack)
            i=pop!(stack); push!(members,i)
            for g in generators
                j=g.actions[i].out_channel
                if !seen[j]; seen[j]=true; push!(stack,j); end
            end
        end
        sort!(members); local_offset=Dict{Int,Int}(); cursor=0; ranges=UnitRange{Int}[]
        for i in members
            c=channels[i]; local_offset[i]=cursor; cursor+=FourTowerDQCP.channel_size(c)
            push!(ranges,c.offset+1:c.offset+FourTowerDQCP.channel_size(c))
        end
        local_generators=Matrix{Float64}[]
        for g in generators
            M=zeros(cursor,cursor)
            for i in members
                e=g.actions[i]; ci=channels[i]; co=channels[e.out_channel]
                ro=local_offset[e.out_channel]+1:local_offset[e.out_channel]+FourTowerDQCP.channel_size(co)
                ri=local_offset[i]+1:local_offset[i]+FourTowerDQCP.channel_size(ci)
                M[ro,ri] .+= e.coefficient.*e.block
            end
            push!(local_generators,M)
        end
        projection=Matrix{Float64}(I,cursor,cursor)
        for g in local_generators; projection=0.5*(projection+g*projection); end
        F=eigen(Symmetric(0.5*(projection+projection')))
        q=F.vectors[:,findall(>(1-1e-10),F.values)]; r=size(q,2)
        cr=compact_offset+1:compact_offset+r; push!(orbits,CompactOrbit(ranges,cr,q))
        for i in members; owner[i]=length(orbits); end
        compact_offset+=r
    end
    OrbitIsometry(P.c.dim,compact_offset,owner,orbits)
end

function lift(U::OrbitIsometry,x::AbstractVector{Float64})
    length(x)==U.compact_dimension || throw(DimensionMismatch())
    y=zeros(U.full_dimension)
    for orbit in U.orbits
        buffer=zeros(size(orbit.q,1)); cursor=0
        for range in orbit.full_ranges
            n=length(range); buffer[cursor+1:cursor+n].=0; cursor+=n
        end
        buffer .= orbit.q*x[orbit.compact_range]; cursor=0
        for range in orbit.full_ranges
            n=length(range); y[range].=buffer[cursor+1:cursor+n]; cursor+=n
        end
    end
    y
end

function restrict(U::OrbitIsometry,x::AbstractVector{Float64})
    length(x)==U.full_dimension || throw(DimensionMismatch())
    y=zeros(U.compact_dimension)
    for orbit in U.orbits
        buffer=zeros(size(orbit.q,1)); cursor=0
        for range in orbit.full_ranges
            n=length(range); buffer[cursor+1:cursor+n].=x[range]; cursor+=n
        end
        y[orbit.compact_range].=orbit.q'*buffer
    end
    y
end

struct CompactOperator{T} <: AbstractMatrix{Float64}
    full::T
    isometry::OrbitIsometry
end
Base.size(A::CompactOperator)=(A.isometry.compact_dimension,A.isometry.compact_dimension)
Base.:*(A::CompactOperator,x::AbstractVector{Float64})=restrict(A.isometry,A.full*lift(A.isometry,x))

function isometry_residual(U::OrbitIsometry,x)
    abs(dot(x,x)-dot(lift(U,x),lift(U,x)))
end
function leakage(A,U::OrbitIsometry,x)
    y=A*lift(U,x); projected=lift(U,restrict(U,y))
    norm(y-projected)/max(norm(y),1.0)
end

function apply_projector(P::CompactProjector,v::AbstractVector{Float64})
    # C and D8 commute; sequential averaging is the exact C+ W+++ projector.
    for g in (P.c,P.x1,P.x2,P.x)
        v=0.5 .* (v + g*v)
    end
    v
end

function Base.:*(P::CompactProjector,v::AbstractVector{Float64})
    apply_projector(P,v)
end

function dense(A::CompactGenerator)
    M=zeros(A.dim,A.dim)
    for (input,action) in enumerate(A.actions)
        ci=A.channels[input]; co=A.channels[action.out_channel]
        M[co.offset+1:co.offset+FourTowerDQCP.channel_size(co),
          ci.offset+1:ci.offset+FourTowerDQCP.channel_size(ci)] .+= action.coefficient.*action.block
    end
    M
end

function word_trace(ops::Tuple{Vararg{CompactGenerator}})
    A=first(ops); total=0.0
    for input in eachindex(A.actions)
        current=input; block=Matrix{Float64}(I,FourTowerDQCP.channel_size(A.channels[input]),
                                              FourTowerDQCP.channel_size(A.channels[input]))
        factor=1.0
        for op in reverse(ops) # trace of the matrix product in written order
            edge=op.actions[current]
            block=edge.block*block; factor*=edge.coefficient; current=edge.out_channel
        end
        current==input && (total += factor*tr(block))
    end
    total
end

function projector_rank(P::CompactProjector)
    g=(P.c,P.x1,P.x2,P.x); numerator=0.0
    for mask in 0:15
        word=Tuple(g[k] for k in 1:4 if mask & (1<<(k-1)) != 0)
        numerator += isempty(word) ? g[1].dim : word_trace(word)
    end
    round(Int,numerator/16)
end

function dense_isometry(P::CompactProjector;limit::Int=5000)
    P.c.dim<=limit || error("dense compact isometry intentionally limited; use matrix-free projector")
    M=Matrix{Float64}(I,P.c.dim,P.c.dim)
    for g in (P.c,P.x1,P.x2,P.x); M=0.5*(M+dense(g)*M); end
    F=eigen(Symmetric(0.5*(M+M')))
    F.vectors[:,findall(>(1-1e-10),F.values)]
end

function leaf_block(t::FourTowerDQCP.Tower,g::SignedTransform,source_f::Int,
                    nin::Int,Jin::Int,nout::Int,Jout::Int)
    bin=get(FourTowerDQCP.blocks(t,nin),Jin,Int[])
    bout=get(FourTowerDQCP.blocks(t,nout),Jout,Int[])
    Vin=get(FourTowerDQCP.highest_weights(t,nin),Jin,nothing)
    Vout=get(FourTowerDQCP.highest_weights(t,nout),Jout,nothing)
    (Vin===nothing || Vout===nothing) && error("missing leaf multiplet")
    index=Dict(s=>i for (i,s) in enumerate(bout)); A=zeros(length(bout),length(bin))
    for (col,state) in enumerate(bin)
        output,sign=local_apply(g,t.N,source_f,state)
        row=get(index,output,0); row==0 || (A[row,col]=sign)
    end
    Vout'*A*Vin
end

const _LEAF_ORDER=(0,2,1,3) # (1,3,2,4)

function channel_labels(c)
    Dict(0=>(c.n1,c.two_J1,c.m1), 2=>(c.n3,c.two_J3,c.m3),
         1=>(c.n2,c.two_J2,c.m2), 3=>(c.n4,c.two_J4,c.m4))
end

function treecg(c,ms,two_L)
    m1,m3,m2,m4=ms
    m13=m1+m3; m24=m2+m4
    FourTowerDQCP.cg(c.two_J1,m1,c.two_J3,m3,c.two_J13,m13) *
    FourTowerDQCP.cg(c.two_J2,m2,c.two_J4,m4,c.two_J24,m24) *
    FourTowerDQCP.cg(c.two_J13,m13,c.two_J24,m24,two_L,two_L)
end

function angular_overlap(source,target,source_for_target,two_L)
    total=0.0
    for m1 in -source.two_J1:2:source.two_J1,
        m3 in -source.two_J3:2:source.two_J3,
        m2 in -source.two_J2:2:source.two_J2,
        m4 in -source.two_J4:2:source.two_J4
        ms=(m1,m3,m2,m4); sum(ms)==two_L || continue
        a=treecg(source,ms,two_L); a==0 && continue
        mt=ntuple(k -> ms[source_for_target[k]],4)
        b=treecg(target,mt,two_L); b==0 || (total+=a*b)
    end
    total
end

function tree_cross_phase(t::FourTowerDQCP.Tower,g::SignedTransform,source)
    labels=channel_labels(source); local_bits=Dict{Int,Int}(); signs=Int[]
    s=Dict(f => (labels[f][1]==0 ? 0 : (1<<labels[f][1])-1) for f in _LEAF_ORDER)
    for f in _LEAF_ORDER
        local_bits[f],sgn=local_apply(g,t.N,f,s[f]); push!(signs,sgn)
    end
    input,inputsgn=FourTowerDQCP.leaf_product_global(t.N,s[0],s[2],s[1],s[3])
    output,globalsgn=signed_apply(g,input)
    dest=Dict{Int,Int}()
    for f in _LEAF_ORDER
        tf=g.perm[f+1]%4; dest[tf]=local_bits[f]
    end
    expected,outputsgn=FourTowerDQCP.leaf_product_global(t.N,dest[0],dest[2],dest[1],dest[3])
    output==expected || error("tree factorization action mismatch")
    inputsgn*globalsgn*outputsgn*prod(signs)
end

function transformed_channel(source,g::SignedTransform,N::Int,lookup)
    label=channel_labels(source); dest=Dict{Int,Tuple{Int,Int,Int}}()
    source_for_target=zeros(Int,4)
    for (position,f) in enumerate(_LEAF_ORDER)
        tf=g.perm[f+1]%4; n,J,m=label[f]
        dest[tf]=(g.ph ? N-n : n,J,m)
        source_for_target[findfirst(==(tf),_LEAF_ORDER)]=position
    end
    # A D8 element either preserves or swaps the two coupled clusters.
    pair13=sort(source_for_target[1:2])
    J13=pair13==[1,2] ? source.two_J13 : source.two_J24
    J24=pair13==[1,2] ? source.two_J24 : source.two_J13
    key=(dest[0][1],dest[2][1],dest[1][1],dest[3][1],
         dest[0][2],dest[2][2],dest[1][2],dest[3][2],J13,J24)
    output=get(lookup,key,0); output==0 && error("missing transformed FourChannel")
    output,source_for_target
end

function local_indices(index::Int,dims)
    z=index-1; out=zeros(Int,4)
    for position in 4:-1:1
        out[position]=z%dims[position]+1; z÷=dims[position]
    end
    Tuple(out)
end

"""Tensor product of routed leaf blocks in the native alpha4-fast layout.

`kron` is only valid when input and output leaves have the same ordering.
The exchange generator moves `(1,3)` past `(2,4)`, so its input alpha index
must be explicitly routed.  This matters first at N=8, where a leaf has more
than one alpha state.
"""
function routed_leaf_block(blocks,source,target,source_for_target)
    source_labels=channel_labels(source); target_labels=channel_labels(target)
    input_dims=[source_labels[f][3] for f in _LEAF_ORDER]
    output_dims=[target_labels[f][3] for f in _LEAF_ORDER]
    result=zeros(prod(output_dims),prod(input_dims))
    for column in axes(result,2)
        input=local_indices(column,input_dims)
        for row in axes(result,1)
            output=local_indices(row,output_dims); value=1.0
            for target_position in 1:4
                value *= blocks[target_position][output[target_position],
                                                  input[source_for_target[target_position]]]
            end
            result[row,column]=value
        end
    end
    result
end

function generator_action(sector,g::SignedTransform,name::Symbol)
    channels=sector.channels; lookup=Dict(FourTowerDQCP.channel_key(c)=>i for (i,c) in enumerate(channels))
    cache=Dict{Tuple{Int,Int,Int,Int,Int},Matrix{Float64}}(); actions=ChannelAction[]
    for source in channels
        outidx,src_for_dst=transformed_channel(source,g,sector.N,lookup); target=channels[outidx]
        slabel=channel_labels(source); tlabel=channel_labels(target)
        blocks=Matrix{Float64}[]
        for target_f in _LEAF_ORDER
            source_pos=src_for_dst[findfirst(==(target_f),_LEAF_ORDER)]
            source_f=_LEAF_ORDER[source_pos]
            nin,Jin,_=slabel[source_f]; nout,Jout,_=tlabel[target_f]
            key=(source_f,nin,Jin,nout,Jout)
            push!(blocks,get!(cache,key) do
                leaf_block(sector.tower,g,source_f,nin,Jin,nout,Jout)
            end)
        end
        angular=angular_overlap(source,target,src_for_dst,sector.two_L)
        cross=tree_cross_phase(sector.tower,g,source)
        push!(actions,ChannelAction(outidx,float(angular*cross),
                                    routed_leaf_block(blocks,source,target,src_for_dst)))
    end
    CompactGenerator(name,sector.dim,actions,channels)
end

function build_cd8(sector)
    g=dqcp_generators(sector.N)
    (C=generator_action(sector,g.C,:C), X1=generator_action(sector,g.X1,:X1),
     X2=generator_action(sector,g.X2,:X2), X=generator_action(sector,g.X,:X))
end
compact_projector(actions)=CompactProjector(actions.C,actions.X1,actions.X2,actions.X)

function reduced_from_utree(g,basis,U)
    row=Dict(s=>i for (i,s) in enumerate(basis)); GU=zeros(size(U))
    for (input,state) in enumerate(basis)
        output,sign=signed_apply(g,state); GU[row[output],:] .+= sign.*@view(U[input,:])
    end
    U'*GU
end

function sparse_transform(amplitudes::Dict{Int,Float64},g::SignedTransform)
    result=Dict{Int,Float64}()
    for (state,value) in amplitudes
        output,sign=signed_apply(g,state)
        result[output]=get(result,output,0.0)+sign*value
    end
    filter!(pair -> abs(last(pair))>1e-14,result)
end

sparse_overlap(a::Dict{Int,Float64},b::Dict{Int,Float64})=
    length(a)<length(b) ? sum(v*get(b,k,0.0) for (k,v) in a) :
                         sum(get(a,k,0.0)*v for (k,v) in b)

"""Independent signed-global-Fock block for a selected compact action edge."""
function tree_truth_block(sector,g::SignedTransform,input::Int)
    actions=generator_action(sector,g,:truth); edge=actions.actions[input]
    source=sector.channels[input]; target=sector.channels[edge.out_channel]
    left=[FourTowerDQCP.tree_channel_column(sector,target,k)
          for k in 1:FourTowerDQCP.channel_size(target)]
    result=zeros(FourTowerDQCP.channel_size(target),FourTowerDQCP.channel_size(source))
    for column in axes(result,2)
        transformed=sparse_transform(FourTowerDQCP.tree_channel_column(sector,source,column),g)
        for row in axes(result,1); result[row,column]=sparse_overlap(left[row],transformed); end
    end
    result
end

function generator_residual(actions,reference)
    maximum(norm(dense(getproperty(actions,name))-getproperty(reference,name)) for name in (:C,:X1,:X2,:X))
end

function group_residual(actions)
    C,X1,X2,X=actions.C,actions.X1,actions.X2,actions.X
    I0=I
    maximum((norm(dense(C)*dense(C)-I0),norm(dense(X1)*dense(X1)-I0),
             norm(dense(X2)*dense(X2)-I0),norm(dense(X)*dense(X)-I0),
             norm(dense(X)*dense(X1)*dense(X)-dense(X2)),
             norm(dense(C)*dense(X1)-dense(X1)*dense(C))))
end

function validate_n4_cd8(terms_path=joinpath(@__DIR__,"..","exact_l_oracle","fuzzified_n4_terms.tsv"))
    base=FourTowerDQCP.validate_n4(terms_path); actions=build_cd8(base.sector); P=compact_projector(actions)
    gens=dqcp_generators(4)
    reference=(C=reduced_from_utree(gens.C,base.basis,base.Utree),
               X1=reduced_from_utree(gens.X1,base.basis,base.Utree),
               X2=reduced_from_utree(gens.X2,base.basis,base.Utree),
               X=reduced_from_utree(gens.X,base.basis,base.Utree))
    matrices=(Hden=base.Hden,Hpair=base.Hpair)
    comm=maximum(norm(M*dense(g)-dense(g)*M)/max(norm(M),1.0) for M in values(matrices) for g in values(actions))
    iso=dense_isometry(P)
    projection=Matrix{Float64}(I,base.sector.dim,base.sector.dim)
    for g in values(actions); projection=0.5*(projection+dense(g)*projection); end
    (dimension=base.sector.dim,target_dimension=projector_rank(P),
     generator_relative=generator_residual(actions,reference),group_residual=group_residual(actions),
     projector_hermiticity=norm(projection-projection'),
     hamiltonian_commutator=comm,isometry_gram=norm(iso'*iso-I),isometry=iso)
end

function validate_n6_cd8()
    base=FourTowerDQCP.validate_n6(samples=1,nev=1); actions=build_cd8(base.sector); P=compact_projector(actions)
    gens=dqcp_generators(6)
    reference=(C=reduced_from_utree(gens.C,base.basis,base.Utree),
               X1=reduced_from_utree(gens.X1,base.basis,base.Utree),
               X2=reduced_from_utree(gens.X2,base.basis,base.Utree),
               X=reduced_from_utree(gens.X,base.basis,base.Utree))
    hden=FourTowerDQCP.dense_component(base.sector,:Hden); hpair=FourTowerDQCP.dense_component(base.sector,:Hpair)
    comm=maximum(norm(H*dense(g)-dense(g)*H)/max(norm(H),1.0) for H in (hden,hpair) for g in values(actions))
    iso=dense_isometry(P)
    (dimension=base.sector.dim,target_dimension=projector_rank(P),
     generator_relative=generator_residual(actions,reference),group_residual=group_residual(actions),
     hamiltonian_commutator=comm,isometry_gram=norm(iso'*iso-I))
end

function validate_n8_cd8(;samples::Int=2)
    sector=FourTowerDQCP.build_packed_sector(8;sample_pairs=samples); actions=build_cd8(sector); P=compact_projector(actions)
    hden=FourTowerDQCP.PackedFourOperator(sector,:Hden); hpair=FourTowerDQCP.PackedFourOperator(sector,:Hpair)
    v=[sin(0.113i)+cos(0.071i*i) for i in 1:sector.dim]; v./=norm(v)
    comm=maximum(norm(H*(g*v)-g*(H*v))/max(norm(H*(g*v)),1.0) for H in (hden,hpair) for g in values(actions))
    idem=norm(P*(P*v)-P*v)
    C,X1,X2,X=actions.C,actions.X1,actions.X2,actions.X
    group=maximum((norm(C*(C*v)-v),norm(X1*(X1*v)-v),norm(X2*(X2*v)-v),
                   norm(X*(X*v)-v),norm(X*(X1*(X*v))-X2*v),norm(C*(X1*v)-X1*(C*v))))
    (dimension=sector.dim,target_dimension=projector_rank(P),group_residual=group,
     hamiltonian_commutator=comm,projector_idempotency=idem,packed_bytes=Base.summarysize(sector))
end

"""N=9 resource preflight; it does not build a Hamiltonian, CSC, or Utree."""
function n9_preflight()
    channel_seconds=@elapsed sector=FourTowerDQCP.build_sector(9;build_tasks=false)
    action_seconds=@elapsed actions=build_cd8(sector)
    P=compact_projector(actions)
    v=ones(sector.dim); apply_seconds=@elapsed apply_projector(P,v)
    (dimension=sector.dim,target_dimension=projector_rank(P),channel_seconds=channel_seconds,
     action_seconds=action_seconds,apply_seconds=apply_seconds,threads=Threads.nthreads(),
     summarysize=Base.summarysize((sector,actions,P)),peak_memory_bytes=Sys.maxrss(),
     matrix_free=true)
end

"""One production-shaped N=9 compact H matvec, with no global Q materialized."""
function n9_compact_matvec()
    block_seconds=@elapsed sector=FourTowerDQCP.build_block_lazy_sector(9)
    action_seconds=@elapsed actions=build_cd8(sector.transition_sector)
    P=compact_projector(actions); isometry_seconds=@elapsed U=orbit_isometry(P)
    U.compact_dimension==14238 || error("N9 compact rank mismatch")
    op=CompactOperator(FourTowerDQCP.BlockLazyOperator(sector,:H),U)
    x=[sin(0.071i)+cos(0.113i*i) for i in 1:U.compact_dimension]; x./=norm(x)
    first_matvec_seconds=@elapsed y=op*x
    steady_matvec_seconds=@elapsed y=op*x
    lanczos_seconds=@elapsed energies,vectors,residuals,iterations =
        FourTowerDQCP.lanczos_lowest(op;nev=4,krylov_dim=120)
    (dimension=sector.dim,compact_dimension=U.compact_dimension,block_seconds=block_seconds,
     action_seconds=action_seconds,isometry_seconds=isometry_seconds,
     first_matvec_seconds=first_matvec_seconds,steady_matvec_seconds=steady_matvec_seconds,
     lanczos_seconds=lanczos_seconds,low_energies=energies,low_residuals=residuals,
     lanczos_iterations=iterations,
     finite=all(isfinite,y),isometry_residual=isometry_residual(U,x),leakage=leakage(op.full,U,x),
     summarysize=Base.summarysize((sector,actions,U,op)),peak_memory_bytes=Sys.maxrss(),
     threads=Threads.nthreads())
end

end # module

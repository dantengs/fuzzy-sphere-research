# Selected finite symmetry and orbit functions from e55410c FourTowerCD8.jl.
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
    channels::Vector{FourChannel}
end
Base.size(A::CompactGenerator)=(A.dim,A.dim)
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
struct OrbitIsometry <: AbstractMatrix{Float64}
    full_dimension::Int
    compact_dimension::Int
    full_to_compact::Vector{Int} # full channel -> compact orbit number
    orbits::Vector{CompactOrbit}
end

# Small independent assembly jobs use bounded chunks rather than launching all
# node threads for each short loop. Outputs belong to an index, never a thread.
function foreach_chunk(f,n;workers=min(16,Threads.nthreads()),grain=128)
    count=min(workers,max(1,cld(n,grain)))
    if count==1
        for i in 1:n;f(i);end
    else
        @sync for w in 1:count
            Threads.@spawn for i in (fld((w-1)*n,count)+1):fld(w*n,count)
                f(i)
            end
        end
    end
    nothing
end

function orbit_isometry(generators::Tuple;parallel=true,workers=min(16,Threads.nthreads()))
    channels=first(generators).channels;seen=falses(length(channels))
    components=Vector{Int}[]
    for seed in eachindex(channels)
        seen[seed] && continue
        members=Int[];stack=[seed];seen[seed]=true
        while !isempty(stack)
            i=pop!(stack);push!(members,i)
            for g in generators
                j=g.actions[i].out_channel
                if !seen[j];seen[j]=true;push!(stack,j);end
            end
        end
        push!(components,sort!(members))
    end
    pieces=Vector{Tuple{Vector{UnitRange{Int}},Matrix{Float64}}}(undef,length(components))
    foreach_chunk(length(components);workers=parallel ? workers : 1,grain=32) do index
        local members=components[index]
        local ranges,q
        local_offset=Dict{Int,Int}(); cursor=0; ranges=UnitRange{Int}[]
        for i in members
            c=channels[i]; local_offset[i]=cursor; cursor+=channel_size(c)
            push!(ranges,c.offset+1:c.offset+channel_size(c))
        end
        local_generators=Matrix{Float64}[]
        for g in generators
            M=zeros(cursor,cursor)
            for i in members
                e=g.actions[i]; ci=channels[i]; co=channels[e.out_channel]
                ro=local_offset[e.out_channel]+1:local_offset[e.out_channel]+channel_size(co)
                ri=local_offset[i]+1:local_offset[i]+channel_size(ci)
                M[ro,ri] .+= e.coefficient.*e.block
            end
            push!(local_generators,M)
        end
        projection=Matrix{Float64}(I,cursor,cursor)
        for g in local_generators; projection=0.5*(projection+g*projection); end
        F=eigen(Symmetric(0.5*(projection+projection')))
        q=F.vectors[:,findall(>(1-1e-10),F.values)]
        pieces[index]=(ranges,q)
    end
    owner=zeros(Int,length(channels));orbits=CompactOrbit[];compact_offset=0
    for (index,members) in enumerate(components)
        ranges,q=pieces[index];r=size(q,2)
        push!(orbits,CompactOrbit(ranges,compact_offset+1:compact_offset+r,q))
        for i in members;owner[i]=index;end
        compact_offset+=r
    end
    OrbitIsometry(first(generators).dim,compact_offset,owner,orbits)
end

function leaf_block(t::Tower,g::SignedTransform,source_f::Int,
                    nin::Int,Jin::Int,nout::Int,Jout::Int)
    bin=get(blocks(t,nin),Jin,Int[])
    bout=get(blocks(t,nout),Jout,Int[])
    Vin=get(highest_weights(t,nin),Jin,nothing)
    Vout=get(highest_weights(t,nout),Jout,nothing)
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
    cg(c.two_J1,m1,c.two_J3,m3,c.two_J13,m13) *
    cg(c.two_J2,m2,c.two_J4,m4,c.two_J24,m24) *
    cg(c.two_J13,m13,c.two_J24,m24,two_L,two_L)
end

function angular_overlap_sum(source,target,source_for_target,two_L)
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

# C x D8 only reverses coupled pairs or exchanges the two pairs. CG
# orthogonality reduces the magnetic-index sum to these exact swap phases.
function angular_overlap(source,target,p,two_L)
    if minmax(p[1],p[2]) == (1,2) && minmax(p[3],p[4]) == (3,4)
        exchange=false
    elseif minmax(p[1],p[2]) == (3,4) && minmax(p[3],p[4]) == (1,2)
        exchange=true
    else
        return angular_overlap_sum(source,target,p,two_L)
    end
    ja,jb=source.two_J13,source.two_J24
    (target.two_J13,target.two_J24)==(exchange ? (jb,ja) : (ja,jb)) || return 0.0
    exponent=exchange ? (ja+jb-two_L)÷2 : 0
    for pair in (1,3)
        if p[pair]>p[pair+1]
            exponent += p[pair]<=2 ? (source.two_J1+source.two_J3-ja)÷2 :
                                               (source.two_J2+source.two_J4-jb)÷2
        end
    end
    isodd(exponent) ? -1.0 : 1.0
end

function tree_cross_phase(t::Tower,g::SignedTransform,source)
    labels=channel_labels(source); local_bits=Dict{Int,Int}(); signs=Int[]
    s=Dict(f => (labels[f][1]==0 ? 0 : (1<<labels[f][1])-1) for f in _LEAF_ORDER)
    for f in _LEAF_ORDER
        local_bits[f],sgn=local_apply(g,t.N,f,s[f]); push!(signs,sgn)
    end
    input,inputsgn=leaf_product_global(t.N,s[0],s[2],s[1],s[3])
    output,globalsgn=signed_apply(g,input)
    dest=Dict{Int,Int}()
    for f in _LEAF_ORDER
        tf=g.perm[f+1]%4; dest[tf]=local_bits[f]
    end
    expected,outputsgn=leaf_product_global(t.N,dest[0],dest[2],dest[1],dest[3])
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

function generator_action(sector,g::SignedTransform,name::Symbol;parallel=true,workers=min(16,Threads.nthreads()))
    channels=sector.channels; lookup=Dict(channel_key(c)=>i for (i,c) in enumerate(channels))
    cache=Dict{Tuple{Int,Int,Int,Int,Int},Matrix{Float64}}()
    # Freeze the small leaf blocks serially, preserving the Tower gauge. Workers
    # only read this cache and write their own channel's result.
    routes=[transformed_channel(source,g,sector.N,lookup) for source in channels]
    leafblocks=Vector{Vector{Matrix{Float64}}}(undef,length(channels))
    for (i,source) in enumerate(channels)
        outidx,src_for_dst=routes[i]; target=channels[outidx]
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
        leafblocks[i]=blocks
    end
    actions=Vector{ChannelAction}(undef,length(channels))
    function assemble(i)
        local source=channels[i]
        local outidx,src_for_dst=routes[i]
        local target=channels[outidx]
        local angular=angular_overlap(source,target,src_for_dst,sector.two_L)
        local cross=tree_cross_phase(sector.tower,g,source)
        actions[i]=ChannelAction(outidx,float(angular*cross),
                                routed_leaf_block(leafblocks[i],source,target,src_for_dst))
    end
    foreach_chunk(assemble,length(channels);workers=parallel ? workers : 1)
    CompactGenerator(name,sector.dim,actions,channels)
end

function build_cd8(sector)
    g=dqcp_generators(sector.N)
    (C=generator_action(sector,g.C,:C), X1=generator_action(sector,g.X1,:X1),
     X2=generator_action(sector,g.X2,:X2), X=generator_action(sector,g.X,:X))
end
compact_projector(actions)=CompactProjector(actions.C,actions.X1,actions.X2,actions.X)

# Generator application uses its channel routing directly, with no temporary products.
function LinearAlgebra.mul!(y::AbstractVector{Float64},g::CompactGenerator,x::AbstractVector{Float64})
    length(x)==length(y)==g.dim || throw(DimensionMismatch())
    Base.mightalias(x,y) && throw(ArgumentError("generator mul! requires disjoint x and y"))
    fill!(y,0)
    for (i,a) in enumerate(g.actions)
        ci=g.channels[i]; co=g.channels[a.out_channel]
        mul!(view(y,co.offset+1:co.offset+channel_size(co)),a.block,
             view(x,ci.offset+1:ci.offset+channel_size(ci)),a.coefficient,1.0)
    end
    y
end
Base.:*(g::CompactGenerator,x::AbstractVector{Float64})=mul!(zeros(g.dim),g,x)

orbit_isometry(P::CompactProjector)=orbit_isometry((P.c,P.x1,P.x2,P.x))



Base.size(U::OrbitIsometry)=(U.full_dimension,U.compact_dimension)
function lift_one_orbit!(y,o,x)
        cursor=0
        for r in o.full_ranges
            for (i,fullrow) in enumerate(r)
                z=zero(eltype(y))
                for (j,col) in enumerate(o.compact_range); z+=o.q[cursor+i,j]*x[col]; end
                y[fullrow]=z
            end
            cursor+=length(r)
        end
    nothing
end
function restrict_one_orbit!(y,o,x)
        for (j,col) in enumerate(o.compact_range)
            z=zero(eltype(y)); cursor=0
            for r in o.full_ranges
                for (i,fullrow) in enumerate(r); z+=o.q[cursor+i,j]*x[fullrow]; end
                cursor+=length(r)
            end
            y[col]=z
        end
    nothing
end
function lift_isometry!(y,U::OrbitIsometry,x;parallel=U.full_dimension>=32768,workers=min(16,Threads.nthreads()))
    length(y)==U.full_dimension && length(x)==U.compact_dimension || throw(DimensionMismatch())
    Base.mightalias(x,y) && throw(ArgumentError("isometry mul! requires disjoint vectors"))
    foreach_chunk(length(U.orbits);workers=parallel ? workers : 1) do i
        lift_one_orbit!(y,U.orbits[i],x)
    end
    y
end
function restrict_isometry!(y,U::OrbitIsometry,x;parallel=U.full_dimension>=32768,workers=min(16,Threads.nthreads()))
    length(x)==U.full_dimension && length(y)==U.compact_dimension || throw(DimensionMismatch())
    Base.mightalias(x,y) && throw(ArgumentError("isometry mul! requires disjoint vectors"))
    foreach_chunk(length(U.orbits);workers=parallel ? workers : 1) do i
        restrict_one_orbit!(y,U.orbits[i],x)
    end
    y
end
LinearAlgebra.mul!(y::AbstractVector,U::OrbitIsometry,x::AbstractVector)=lift_isometry!(y,U,x)
LinearAlgebra.mul!(y::AbstractVector,A::Adjoint{Float64,OrbitIsometry},x::AbstractVector)=restrict_isometry!(y,parent(A),x)
Base.:*(U::OrbitIsometry,x::AbstractVector)=mul!(zeros(promote_type(eltype(U),eltype(x)),size(U,1)),U,x)
Base.:*(U::Adjoint{Float64,OrbitIsometry},x::AbstractVector)=mul!(zeros(promote_type(eltype(U),eltype(x)),size(U,1)),U,x)

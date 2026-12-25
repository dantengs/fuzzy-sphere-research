using Test, LinearAlgebra, Random
using .XNode

function synthetic_owner_fixture(::Type{T}=Float64) where T
    rng = MersenneTwister(4109)
    m1,m2 = [3,2,4],[5,2,3]
    seg(dims) = (ptr_st=[vcat(1,1 .+ cumsum(dims))],
                 l_lookup=[Dict(k=>k for k in eachindex(dims))])
    chs = [[reshape([k,0,k,0],2,2) for k in 1:3]]
    ptr = vcat(1,1 .+ cumsum(m1.*m2))
    cp = (np=2,idsec=ones(Int,2,1),sgsp=[seg(m1),seg(m2)],chs=chs,ptr_st=[ptr],dim=ptr[end]-1)
    a1 = [randn(rng,T,m1[i],m1[j]) for i in 1:3,j in 1:3]
    a2 = [randn(rng,T,m2[i],m2[j]) for i in 1:3,j in 1:3]
    # Cross-part identity sharing and duplicate terms exercise exact slice dedup.
    a2[2,2] = a1[2,2]
    s1,s2 = (elmat=[a1],),(elmat=[a2],)
    sgop = Matrix{Any}(undef,2,2)
    sgop[:,1] = [s1,s2]; sgop[:,2] = [s1,s2]
    m9 = randn(rng,3,3); m9[3,:] .= 0
    coeff = T[0.7,-0.18]
    T <: Complex && (coeff[2] += T(0.31im))
    op = (cpspf=cp,cpspd=cp,wklist=[(1,1,1),(1,2,1)],rowid=[[1],[1]],
          idel=[ones(Int,2,1),ones(Int,2,1)],mat9j=[[m9],[0.6m9]],coeff=coeff,sgop=sgop)
    dense = zeros(T,cp.dim,cp.dim)
    for d in 1:2,i in 1:3,j in 1:3
        dest = ptr[i]:ptr[i+1]-1; src = ptr[j]:ptr[j+1]-1
        dense[dest,src] .+= coeff[d]*op.mat9j[d][1][i,j]*kron(a1[i,j],a2[i,j])
    end
    op,dense,(a1,a2)
end

@testset "owner-computes rectangular tiles" begin
    for T in (Float64,ComplexF64)
        op,dense,originals = synthetic_owner_fixture(T)
        x = randn(MersenneTwister(9),T,size(dense,2))
        for mode in (:row1,:row2),nranks in (1,2,5,40)
            part = XNode.owner_partition(op;ranks=nranks,mode)
            other = XNode.owner_partition(op;ranks=nranks,mode)
            @test part.costs == other.costs
            @test sum(length,part.layouts)==length(x)
            @test [[(t.channel,t.rows,t.cols,t.local_offset) for t in l.tiles] for l in part.layouts] ==
                  [[(t.channel,t.rows,t.cols,t.local_offset) for t in l.tiles] for l in other.layouts]
            packed_roundtrip = fill(T(NaN),length(x))
            y = zeros(T,length(x)); coverage = zeros(Int,length(x))
            for rank in 1:nranks
                layout = part.layouts[rank]
                localx = Vector{T}(undef,length(layout))
                XNode.pack_owned!(localx,layout,x)
                XNode.unpack_owned!(packed_roundtrip,layout,localx)
                XNode.unpack_owned!(coverage,layout,ones(Int,length(layout));add=true)
                rop = XNode.compile_rank(op,part,rank;workers=2,krylov_vectors=7)
                @test XNode.memory_report(rop) == XNode.compile_rank(op,part,rank;workers=2,krylov_vectors=7,dry_run=true)
                @test XNode.memory_report(rop).operator_bytes == sum(sizeof,rop.matrices;init=0)
                @test XNode.memory_report(rop).replicated_input_bytes == 2length(x)*sizeof(T)
                @test XNode.memory_report(rop).krylov_bytes == 7length(layout)*sizeof(T)
                @test all(A -> all(orig -> A !== orig,(originals[1]...,originals[2]...)),rop.matrices)
                scratch = XNode.rank_scratch(rop)
                localy = fill(T(NaN),length(layout))
                XNode.local_mul!(localy,rop,x;scratch)
                @test localy ≈ XNode.pack_owned!(similar(localy),layout,dense*x) rtol=4e-14 atol=3e-14
                XNode.unpack_owned!(y,layout,localy)
                first_result = copy(localy)
                XNode.local_mul!(localy,rop,x;scratch,workers=1)
                @test localy == first_result
                bytes = XNode.memory_report(rop).total_bytes
                @test_throws ArgumentError XNode.compile_rank(op,part,rank;workers=2,krylov_vectors=7,memory_budget_bytes=bytes-1)
            end
            @test coverage == ones(Int,length(x))
            @test packed_roundtrip == x
            @test y ≈ dense*x rtol=4e-14 atol=3e-14
            @test all(iszero,view(y,op.cpspf.ptr_st[1][3]:op.cpspf.dim))
        end
        # After compilation all original operator arrays can change without changing action.
        part = XNode.owner_partition(op;ranks=1)
        rop = XNode.compile_rank(op,part,1;workers=1)
        @test rop.memory.unique_slices < 2sum(length,rop.terms)
        for A in (originals[1]...,originals[2]...); fill!(A,zero(T)); end
        fill!(op.coeff,zero(T))
        @test XNode.local_mul!(zeros(T,length(x)),rop,x) ≈ dense*x rtol=4e-14 atol=3e-14
    end
end

@testset "partition edge conditions and real cost model" begin
    op,_,_ = synthetic_owner_fixture()
    chs = XNode.channel_specs(op.cpspf)
    for mode in (:row1,:row2)
        costs = XNode.channel_costs(op,chs;mode)
        @test costs[3] == 0
        expected = zeros(3)
        for d in 1:2,i in 1:2,j in 1:3
            m1,m2,n1,n2 = chs[i].m1,chs[i].m2,chs[j].m1,chs[j].m2
            expected[i] += mode==:row1 ? n2*n1*m1 + m2*n2*m1 : m2*n2*n1 + m2*n1*m1
        end
        @test costs == expected
    end
    @test XNode.channel_costs(op;mode=:row1) != XNode.channel_costs(op;mode=:row2)
    allzero = XNode.partition_channels(chs,zeros(length(chs));ranks=8,mode=:row2,global_length=op.cpspf.dim)
    @test sum(length,allzero.layouts) == op.cpspf.dim
    @test all(iszero,allzero.costs)
    @test_throws ArgumentError XNode.owner_partition(op;ranks=2,symmetry_reduced=true)
    @test_throws ArgumentError XNode.owner_partition(op;ranks=0)
    @test_throws ArgumentError XNode.owner_partition(op;ranks=2,mode=:invalid)
    @test_throws ArgumentError XNode.compile_rank(op,allzero,0)
    @test_throws ArgumentError XNode.compile_rank(op,allzero,9)
    complexop,_,_ = synthetic_owner_fixture(ComplexF64)
    # A real coefficient container does not make complex segment blocks real,
    # including on empty owners that inspect no individual matrix values.
    complexop = merge(complexop,(coeff=real.(complexop.coeff),))
    complexpart = XNode.owner_partition(complexop;ranks=40)
    emptyrank = findfirst(l->isempty(l.tiles),complexpart.layouts)
    @test emptyrank !== nothing
    @test eltype(XNode.compile_rank(complexop,complexpart,emptyrank)) == ComplexF64
    empty = XNode.partition_channels(XNode.ChannelSpec[],Float64[];ranks=2,global_length=0)
    @test all(iszero,length.(empty.layouts))
    for mode in (:row1,:row2)
        p = XNode.owner_partition(op;ranks=1,mode)
        r = XNode.compile_rank(op,p,1;workers=1)
        x = randn(op.cpspf.dim); y = zeros(length(x))
        @test_throws DimensionMismatch XNode.local_mul!(y[1:end-1],r,x)
        @test_throws ArgumentError XNode.local_mul!(x,r,x)
        @test_throws ArgumentError XNode.local_mul!(y,r,x;workers=2)
        @test_throws DimensionMismatch XNode.local_mul!(y,r,x;scratch=[Float64[]])
        @test_throws ArgumentError XNode.pack_owned!(x,p.layouts[1],x)
    end
end

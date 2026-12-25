# Execution plans own all mutable buffers. Sharing a sector is safe after construction;
# concurrent calls must use separate actions. Output groups have unique writers.
struct Contraction
    input::Int
    coefficient::Float64
    left::Matrix{Float64}
    right::Matrix{Float64}
    scratch::Matrix{Float64}
end

# A reverse transfer uses concrete matrices on the BLAS path. Reuse the
# transposed Matrix by the identity of its source matrix within one action
# plan; this cache is deliberately local to construction, not process-global.
function _reverse_transpose!(cache::IdDict{Matrix{Float64},Matrix{Float64}},
                             matrix::Matrix{Float64})
    get!(cache, matrix) do
        Matrix(transpose(matrix))
    end
end

# Scheduling-only knobs: gates below decide which traversals run threaded; they
# never change the computed values, and the serial paths are untouched.
const DEFAULT_LAYOUT_PARALLEL_DIM = 2048
const DEFAULT_ORBIT_PARALLEL_WORK = 2048
# Largest-cost-first bins are constructed once, outside the hot action.
function action_bins(costs, count=Threads.nthreads())
    bins=[Int[] for _ in 1:min(count,length(costs))]
    loads=zeros(Float64,length(bins))
    for i in sortperm(costs;rev=true)
        b=argmin(loads); push!(bins[b],i); loads[b]+=costs[i]
    end
    bins
end
struct OwnerTile
    group::Int
    rows::UnitRange{Int}
end
struct BlockAction <: AbstractMatrix{Float64}
    sector::BlockLazySector
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    owners::Vector{Vector{Contraction}}
    parallel::Bool
    tiles::Vector{OwnerTile}
    contractions::Vector{Vector{Int}}
    layouts::Vector{Vector{Int}}
    layout_parallel_dim::Int
    BlockAction(sector,inputs,outputs,owners,parallel,tiles,contractions,layouts;
                layout_parallel_dim=DEFAULT_LAYOUT_PARALLEL_DIM)=
        new(sector,inputs,outputs,owners,parallel,tiles,contractions,layouts,layout_parallel_dim)
end
Base.size(A::BlockAction)=(A.sector.dim,A.sector.dim)
LinearAlgebra.issymmetric(::BlockAction)=true
LinearAlgebra.ishermitian(::BlockAction)=true
function BlockAction(s,X,Y,owners,parallel::Bool;tiles_per_worker=1,
                     layout_parallel_dim=DEFAULT_LAYOUT_PARALLEL_DIM)
    costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+
                2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0)
           for ts in owners]
    # Avoid fragmenting the tiny BLAS calls in N4/N6; a few tiles per worker
    # is a scheduling target, not extra scratch allocation.
    target=max(262144.0,sum(costs)/max(1,tiles_per_worker*Threads.nthreads()))
    tiles=OwnerTile[]; tilecost=Float64[]
    for gi in eachindex(owners)
        nr=size(Y[gi],1)
        parts=parallel ? min(nr,max(1,ceil(Int,costs[gi]/target))) : 1
        for p in 1:parts
            rows=(fld((p-1)*nr,parts)+1):fld(p*nr,parts)
            push!(tiles,OwnerTile(gi,rows)); push!(tilecost,costs[gi]*length(rows)/max(1,nr))
        end
    end
    layoutcost=[sum(channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0)
                for g in s.groups]
    BlockAction(s,X,Y,owners,parallel,tiles,action_bins(tilecost),action_bins(layoutcost);
                layout_parallel_dim)
end
function BlockAction(s::BlockLazySector,den::Real,pair::Real;parallel=false,tiles_per_worker=1,
                     layout_parallel_dim=DEFAULT_LAYOUT_PARALLEL_DIM)
    X=[zeros(g.dim24,g.dim13) for g in s.groups]; Y=deepcopy(X)
    owners=[Contraction[] for g in s.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in s.groups]
    reverse_transposes=IdDict{Matrix{Float64},Matrix{Float64}}()
    function add(t,coef,reverse=false)
        iszero(coef) && return
        oi,ii=reverse ? (t.in_group,t.out_group) : (t.out_group,t.in_group)
        left=reverse ? _reverse_transpose!(reverse_transposes,t.R24) : t.R24
        right=reverse ? _reverse_transpose!(reverse_transposes,t.R13) : t.R13
        push!(owners[oi],Contraction(ii,Float64(coef*t.coefficient),left,right,
                                     get!(() -> zeros(size(left,1),size(right,2)),scratch[oi],(size(left,1),size(right,2)))))
    end
    for t in s.hden_tasks; add(t,den); end
    for t in s.hpair_base_tasks; add(t,pair); end
    for t in s.transfer_forward_tasks; add(t,pair); add(t,pair,true); end
    BlockAction(s,X,Y,owners,parallel;tiles_per_worker,layout_parallel_dim)
end
gather!(A::BlockAction,x)=gather_layout!(A.inputs,A.sector,x)
function gather_layout!(matrices,sector,x,groups=eachindex(sector.groups))
    for gi in groups, (ci,r,c) in sector.groups[gi].placements
        ch=sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            matrices[gi][r+i,c+j]=x[ch.offset+(j-1)*nr+i]
        end
    end
end
function contract_owner!(A,gi)
    Y=A.outputs[gi]; fill!(Y,0)
    for t in A.owners[gi]
        mul!(t.scratch,t.left,A.inputs[t.input])
        mul!(Y,t.scratch,transpose(t.right),t.coefficient,1.0)
    end
end
 # Tiles of one owner use disjoint rows of every shared scratch matrix.
function contract_tile!(A,tile::OwnerTile)
    gi=tile.group; rows=tile.rows
    length(rows)==size(A.outputs[gi],1) && return contract_owner!(A,gi)
    Y=view(A.outputs[gi],rows,:); fill!(Y,0)
    for t in A.owners[gi]
        scratch=view(t.scratch,rows,:)
        mul!(scratch,view(t.left,rows,:),A.inputs[t.input])
        mul!(Y,scratch,transpose(t.right),t.coefficient,1.0)
    end
end
function LinearAlgebra.mul!(y::AbstractVector{ComplexF64},A::BlockAction,x::AbstractVector{ComplexF64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    # Ordinary calls use two task-owned real planes. Preserve the original
    # complex input only in the uncommon overlapping input/output case.
    source = Base.mightalias(y,x) ? copy(x) : x
    FuzzySphereCore.MemoryGovernance.with_workspace(A,
            () -> (zeros(Float64,size(A,1)),zeros(Float64,size(A,1)))) do buffers
        input,output = buffers
        @. input = real(source)
        LinearAlgebra.mul!(output,A,input)
        @. y = complex(output,0.0)
        @. input = imag(source)
        LinearAlgebra.mul!(output,A,input)
        @. y = complex(real(y),output)
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    if A.parallel && Threads.nthreads()>1
        if A.sector.dim>=A.layout_parallel_dim
            Threads.@threads :dynamic for b in eachindex(A.layouts)
                gather_layout!(A.inputs,A.sector,x,A.layouts[b])
            end
        else
            gather!(A,x)
        end
        Threads.@threads :dynamic for b in eachindex(A.contractions)
            for ti in A.contractions[b]; contract_tile!(A,A.tiles[ti]); end
        end
        if A.sector.dim>=A.layout_parallel_dim
            Threads.@threads :dynamic for b in eachindex(A.layouts)
                scatter_layout!(y,A.sector,A.outputs,A.layouts[b])
            end
        else
            scatter_layout!(y,A.sector,A.outputs)
        end
    else
        gather!(A,x)
        for gi in eachindex(A.owners); contract_owner!(A,gi); end
        scatter_layout!(y,A.sector,A.outputs)
    end
    y
end
function scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups))
    for gi in groups, (ci,r,c) in sector.groups[gi].placements
        ch=sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            y[ch.offset+(j-1)*nr+i]=matrices[gi][r+i,c+j]
        end
    end
    y
end
Base.:*(A::BlockAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)

struct CompactAction <: AbstractMatrix{Float64}
    full::BlockAction
    isometry::OrbitIsometry
    input::Vector{Float64}
    output::Vector{Float64}
    buffers::Vector{Vector{Float64}}
    orbit_bins::Vector{Vector{Int}}
    parallel_orbits::Bool
    orbit_parallel_work::Int
    CompactAction(full::BlockAction,isometry::OrbitIsometry,input,output,buffers,
                  orbit_bins,parallel_orbits;
                  orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)=
        new(full,isometry,input,output,buffers,orbit_bins,parallel_orbits,orbit_parallel_work)
end
function CompactAction(A::BlockAction,U::OrbitIsometry;orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)
    work=sum(length(o.q)+size(o.q,1) for o in U.orbits;init=0)
    CompactAction(A,U,zeros(U.full_dimension),zeros(U.full_dimension),
                  [zeros(size(o.q,1)) for o in U.orbits],
                  action_bins([length(o.q)+size(o.q,1) for o in U.orbits]),
                  work>=orbit_parallel_work;orbit_parallel_work)
end
Base.size(A::CompactAction)=(A.isometry.compact_dimension,A.isometry.compact_dimension)
LinearAlgebra.issymmetric(::CompactAction)=true
LinearAlgebra.ishermitian(::CompactAction)=true
function lift_orbit!(A,x,oi)
    o=A.isometry.orbits[oi]; b=A.buffers[oi]
    mul!(b,o.q,view(x,o.compact_range)); cursor=0
    for r in o.full_ranges
        copyto!(A.input,first(r),b,cursor+1,length(r)); cursor+=length(r)
    end
end
function restrict_orbit!(y,A,oi)
    o=A.isometry.orbits[oi]; b=A.buffers[oi]; cursor=0
    for r in o.full_ranges
        copyto!(b,cursor+1,A.output,first(r),length(r)); cursor+=length(r)
    end
    mul!(view(y,o.compact_range),transpose(o.q),b)
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    if A.full.parallel && A.parallel_orbits && Threads.nthreads()>1
        Threads.@threads :dynamic for b in eachindex(A.orbit_bins)
            for oi in A.orbit_bins[b]; lift_orbit!(A,x,oi); end
        end
    else
        for oi in eachindex(A.buffers); lift_orbit!(A,x,oi); end
    end
    mul!(A.output,A.full,A.input)
    if A.full.parallel && A.parallel_orbits && Threads.nthreads()>1
        Threads.@threads :dynamic for b in eachindex(A.orbit_bins)
            for oi in A.orbit_bins[b]; restrict_orbit!(y,A,oi); end
        end
    else
        for oi in eachindex(A.buffers); restrict_orbit!(y,A,oi); end
    end
    y
end
Base.:*(A::CompactAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
"""Four flavours, Ne=2N, H(V0)=Hden+V0*Hpair; general exact L, optional selected charge-stabilizer projection."""
function hamiltonian(s::BlockLazySector,V0::Real;compact=false,parallel=false,isometry=nothing,
                     layout_parallel_dim=DEFAULT_LAYOUT_PARALLEL_DIM,
                     orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK,tiles_per_worker=1)
    A=BlockAction(s,1.0,V0;parallel,tiles_per_worker,layout_parallel_dim)
    compact ? CompactAction(A,isometry===nothing ? compact_isometry(s) : isometry;
                            orbit_parallel_work) : A
end

struct DQCPFamily{T,U,F}
    sector::BlockLazySector
    isometry::U
    terms::T
    coefficients::F
    parallel::Bool
end
"""
Prepare Hden/Hpair once; at(f,V0) fuses their contraction and layout traversals.

Set `materialize_terms=false` for callers that only use `at`: the family then
stores `terms=nothing` and allocates no unused Hden/Hpair execution workspaces.
Keep the default for reduced-basis consumers that access `family.terms`.
"""
function affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing,
                       materialize_terms::Bool=true)
    U=compact ? (isometry===nothing ? compact_isometry(s) : isometry) : nothing
    terms=if materialize_terms
        d=BlockAction(s,1,0;parallel); p=BlockAction(s,0,1;parallel)
        compact ? (CompactAction(d,U),CompactAction(p,U)) : (d,p)
    else
        nothing
    end
    DQCPFamily(s,U,terms,V0->(1.0,Float64(V0)),parallel)
end
function at(f::DQCPFamily,V0)
    hamiltonian(f.sector,V0;compact=f.isometry!==nothing,parallel=f.parallel,isometry=f.isometry)
end
function action_workspace(A::BlockAction)
    buffers=IdDict{Matrix{Float64},Matrix{Float64}}()
    BlockAction(A.sector,[zeros(size(x)) for x in A.inputs],[similar(y) for y in A.outputs],
      [[Contraction(t.input,t.coefficient,t.left,t.right,get!(() -> similar(t.scratch),buffers,t.scratch)) for t in ts] for ts in A.owners],A.parallel;
      layout_parallel_dim=A.layout_parallel_dim)
end
action_workspace(A::CompactAction)=CompactAction(action_workspace(A.full),A.isometry)

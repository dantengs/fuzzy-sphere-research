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
    f!=g || return _density_reduced_plan(source,target,k,ntuple(a->Float64(a==f),4),scale,parallel)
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
    _tensor_plan_from_blocks(source,target,bs;two_rank=k,parallel)
end

"""Complex linear combination of native real actions, retaining all flavour phases."""
mutable struct ObservableWorkspace
    bx::Vector{Float64}
    by::Vector{Float64}
    task::Task
    function ObservableWorkspace(bx::Vector{Float64}=Float64[], by::Vector{Float64}=Float64[], task::Task=current_task())
        new(bx, by, task)
    end
end

"""Read-only contraction descriptor; execution scratch is allocated by `action_workspace`."""
struct DensityContractionPlan
    input::Int
    coefficient::Float64
    left::Matrix{Float64}
    right::Matrix{Float64}
end

"""Read-only density-tensor plan with no input, output, or contraction scratch buffers."""
struct DensityTensorPlan <: AbstractMatrix{Float64}
    source::BlockLazySector
    target::BlockLazySector
    two_rank::Int
    owners::Tuple
    parallel::Bool
end

function DensityTensorPlan(A::DensityTensor)
    owners = Tuple(
        Tuple(DensityContractionPlan(t.input, t.coefficient, t.left, t.right) for t in ts)
        for ts in A.owners
    )
    DensityTensorPlan(A.source, A.target, A.two_rank, owners, A.parallel)
end

function _density_tensor_plan_from_factors(source,target,two_rank,factor_owners,parallel)
    owners=Tuple(
        Tuple(DensityContractionPlan(t.input,t.coefficient,t.left,t.right) for t in ts)
        for ts in factor_owners
    )
    DensityTensorPlan(source,target,two_rank,owners,parallel)
end

function _density_reduced_plan(source,target,two_rank,weights,scale,parallel)
    lock(BUILD_LOCK) do
        factors=_density_reduced_factors(source,target,two_rank,weights,scale)
        _density_tensor_plan_from_factors(source,target,two_rank,factors,parallel)
    end
end

function _density_tensor_plan(source,target;two_rank::Int,
                              flavour_weights=(1.0,1.0,1.0,1.0),
                              two_M_source::Int=source.two_L,
                              two_M_target::Int=target.two_L,parallel=false)
    abs(two_M_source)<=source.two_L && iseven(source.two_L-two_M_source) ||
        throw(ArgumentError("invalid source M"))
    abs(two_M_target)<=target.two_L && iseven(target.two_L-two_M_target) ||
        throw(ArgumentError("invalid target M"))
    scale=cg(source.two_L,two_M_source,two_rank,
        two_M_target-two_M_source,target.two_L,two_M_target)/sqrt(target.two_L+1.0)
    _density_reduced_plan(source,target,two_rank,flavour_weights,scale,parallel)
end

function _tensor_plan_from_blocks(source,target,blocks;two_rank::Int,parallel=false)
    factors=_density_tensor_factors_from_blocks(source,target,blocks)
    _density_tensor_plan_from_factors(source,target,two_rank,factors,parallel)
end

Base.size(A::DensityTensorPlan) = (A.target.dim, A.source.dim)
Base.size(A::DensityTensorPlan, d::Int) = d <= 2 ? size(A)[d] : 1

function action_workspace(A::DensityTensorPlan)
    inputs = [zeros(g.dim24, g.dim13) for g in A.source.groups]
    outputs = [zeros(g.dim24, g.dim13) for g in A.target.groups]
    owners = Vector{Vector{Contraction}}(undef, length(A.owners))
    for oi in eachindex(A.owners)
        scratch = Dict{Tuple{Int,Int},Matrix{Float64}}()
        terms = Contraction[]
        for t in A.owners[oi]
            dims = (size(t.left, 1), size(t.right, 2))
            scratch_buf = get!(scratch, dims) do
                zeros(Float64, dims...)
            end
            push!(terms, Contraction(t.input, t.coefficient, t.left, t.right, scratch_buf))
        end
        owners[oi] = terms
    end
    DensityTensor(A.source, A.target, A.two_rank, inputs, outputs, owners, A.parallel)
end

struct ObservableSum <: AbstractMatrix{ComplexF64}
    dims::Tuple{Int,Int}
    terms::Tuple
    ws::Union{Nothing,ObservableWorkspace}
    function ObservableSum(dims::Tuple{Integer,Integer}, terms::AbstractVector,
                           ws::Union{Nothing,ObservableWorkspace}=nothing; plan_terms::Bool=true)
        converted = Tuple{ComplexF64,Any}[
            (ComplexF64(c), (plan_terms && B isa DensityTensor) ? DensityTensorPlan(B) : B)
            for (c, B) in terms
        ]
        new((Int(dims[1]), Int(dims[2])), Tuple(converted), ws)
    end
end
Base.size(A::ObservableSum) = A.dims

"""Scratch requirements for the SO(5) owner-row matrix-element path.

`packed_source_elements` is the sum of source owner-layout elements. The source
layouts are gathered once per RHS batch and reused by every target tile. The
tile scratch contains one selected-row contraction buffer, the target action
tile, and bounded flat-row/owner maps. Caller-owned Ritz blocks, factor
matrices, and the returned small matrix are not part of this temporary budget.
"""
struct ObservableRowTileContext
    source::BlockLazySector
    target::BlockLazySector
    packed_source_elements::Int128
    max_input_dim13::Int
    has_active_terms::Bool
end

_observable_matrix_element_terms(A::ObservableSum) = A.terms
_observable_matrix_element_terms(A::DensityTensorPlan) = ((1.0, A),)

function _observable_row_tile_context(A)
    terms = _observable_matrix_element_terms(A)
    isempty(terms) && return nothing
    first_plan = last(first(terms))
    first_plan isa DensityTensorPlan || throw(ArgumentError(
        "SO5 row-tiled matrix_elements supports read-only DensityTensorPlan terms; " *
        "$(typeof(first_plan)) has no selected-target-row action"))
    source = first_plan.source
    target = first_plan.target
    size(A) == (target.dim, source.dim) ||
        throw(DimensionMismatch("SO5 observable plan dimensions do not match its sectors"))

    for (coefficient, plan) in terms
        plan isa DensityTensorPlan || throw(ArgumentError(
            "SO5 row-tiled matrix_elements supports read-only DensityTensorPlan terms; " *
            "$(typeof(plan)) has no selected-target-row action"))
        (plan.source === source && plan.target === target) || throw(ArgumentError(
            "SO5 ObservableSum terms must share the same source and target sector layouts"))
        length(plan.owners) == length(target.groups) ||
            throw(DimensionMismatch("density-tensor target owner count"))
    end

    source_offset = 0
    for channel in source.channels
        channel.offset == source_offset ||
            throw(ArgumentError("source sector channels are not a contiguous flat layout"))
        source_offset += channel_size(channel)
    end
    source_offset == source.dim ||
        throw(DimensionMismatch("source channel layout does not match source dimension"))
    target_offset = 0
    for channel in target.channels
        channel.offset == target_offset ||
            throw(ArgumentError("target sector channels are not a contiguous flat layout"))
        target_offset += channel_size(channel)
    end
    target_offset == target.dim ||
        throw(DimensionMismatch("target channel layout does not match target dimension"))

    packed_source_elements = sum((Int128(g.dim24) * Int128(g.dim13)
        for g in source.groups); init=Int128(0))
    max_input_dim13 = 0
    has_active_terms = false
    for (sum_coefficient, plan) in terms
        iszero(sum_coefficient) && continue
        for owner in eachindex(plan.owners), contraction in plan.owners[owner]
            input = contraction.input
            1 <= input <= length(source.groups) ||
                throw(BoundsError(source.groups, input))
            output_group = target.groups[owner]
            input_group = source.groups[input]
            size(contraction.left) == (output_group.dim24, input_group.dim24) ||
                throw(DimensionMismatch("density-tensor left owner factor"))
            size(contraction.right) == (output_group.dim13, input_group.dim13) ||
                throw(DimensionMismatch("density-tensor right owner factor"))
            max_input_dim13 = max(max_input_dim13, input_group.dim13)
            has_active_terms = true
        end
    end
    return ObservableRowTileContext(source, target, packed_source_elements,
        max_input_dim13, has_active_terms)
end

function _observable_row_tile_working_bytes(context::ObservableRowTileContext,
        tile_rows::Int, rhs_count::Int, scalar_bytes::Int)
    groups = length(context.source.groups)
    channels = length(context.target.channels)
    gathered_source_bytes = context.packed_source_elements * rhs_count * scalar_bytes +
        Int128(groups) * (sizeof(Int) + 64)
    channel_owner_bytes = Int128(channels) * 3 * sizeof(Int) + 64
    row_metadata_bytes = Int128(tile_rows) * 7 * sizeof(Int) + 3 * 64
    contraction_bytes = Int128(tile_rows) * context.max_input_dim13 * rhs_count * scalar_bytes + 64
    target_tile_bytes = Int128(tile_rows) * rhs_count * scalar_bytes + 64
    return gathered_source_bytes + channel_owner_bytes + row_metadata_bytes +
        contraction_bytes + target_tile_bytes
end

function _observable_row_tile_plan(context::ObservableRowTileContext,
        target_dim::Int, rhs_requested::Int, scalar_bytes::Int,
        requested_rows::Int, budget_bytes::Int)
    rhs_count = rhs_requested
    while rhs_count >= 1
        tile_rows = min(requested_rows, target_dim)
        while tile_rows >= 1 && _observable_row_tile_working_bytes(context,
                tile_rows, rhs_count, scalar_bytes) > budget_bytes
            tile_rows -= 1
        end
        tile_rows >= 1 && return tile_rows, rhs_count
        rhs_count == 1 && break
        rhs_count = max(1, div(rhs_count, 2))
    end
    throw(ArgumentError("one target row and one RHS exceed the $(budget_bytes)-byte " *
        "SO5 owner-row matrix-element budget"))
end

function _observable_target_channel_owners(target::BlockLazySector)
    owners = fill((0, 0, 0), length(target.channels))
    for (owner, group) in enumerate(target.groups)
        for (channel_index, row_offset, column_offset) in group.placements
            1 <= channel_index <= length(target.channels) ||
                throw(BoundsError(target.channels, channel_index))
            owners[channel_index][1] == 0 ||
                throw(ArgumentError("target channel belongs to more than one owner group"))
            owners[channel_index] = (owner, row_offset, column_offset)
        end
    end
    any(owner -> owner[1] == 0, owners) &&
        throw(ArgumentError("a target channel has no owner group"))
    return owners
end

function _observable_source_layout_buffers(sector::BlockLazySector,
        rhs_capacity::Int, ::Type{T}) where T
    packed = Vector{Matrix{T}}(undef, length(sector.groups))
    for (gi, group) in enumerate(sector.groups)
        packed[gi] = zeros(T, group.dim24, group.dim13 * rhs_capacity)
    end
    return packed
end

function _observable_pack_source_batch!(packed::Vector{Matrix{T}},
        sector::BlockLazySector, V::AbstractMatrix,
        rhs_columns::UnitRange{Int}) where T
    rhs_count = length(rhs_columns)
    for X in packed
        fill!(X, zero(T))
    end
    for (gi, group) in enumerate(sector.groups)
        X = packed[gi]
        for (channel_index, row_offset, column_offset) in group.placements
            channel = sector.channels[channel_index]
            nrows = m24(channel)
            ncols = m13(channel)
            for rhs in 1:rhs_count, j in 1:ncols, i in 1:nrows
                flat_row = channel.offset + (j - 1) * nrows + i
                packed_column = (rhs - 1) * group.dim13 + column_offset + j
                X[row_offset + i, packed_column] = V[flat_row, first(rhs_columns) + rhs - 1]
            end
        end
    end
    return packed
end

function _observable_map_target_rows!(row_map::Vector{NTuple{4,Int}},
        unique_rows::Vector{Tuple{Int,Int}}, owners_in_tile::Vector{Int},
        rows::UnitRange{Int}, target::BlockLazySector,
        channel_owners::Vector{NTuple{3,Int}}, channel_cursor::Int)
    unique_count = 0
    owner_count = 0
    for tile_row in eachindex(rows)
        flat_row = first(rows) + tile_row - 1
        flat_zero = flat_row - 1
        while channel_cursor <= length(target.channels)
            channel = target.channels[channel_cursor]
            flat_zero < channel.offset + channel_size(channel) && break
            channel_cursor += 1
        end
        channel_cursor <= length(target.channels) ||
            throw(BoundsError(target.channels, channel_cursor))
        channel = target.channels[channel_cursor]
        flat_zero >= channel.offset ||
            throw(ArgumentError("target flat-row map found a gap between channels"))
        local_zero = flat_zero - channel.offset
        nrows = m24(channel)
        nrows > 0 || throw(ArgumentError("target channel has no owner rows"))
        owner, row_offset, column_offset = channel_owners[channel_cursor]
        layout_row = row_offset + mod(local_zero, nrows) + 1
        layout_column = column_offset + div(local_zero, nrows) + 1

        slot = 0
        for candidate in 1:unique_count
            if unique_rows[candidate] == (owner, layout_row)
                slot = candidate
                break
            end
        end
        if slot == 0
            unique_count += 1
            slot = unique_count
            unique_rows[slot] = (owner, layout_row)
        end
        row_map[tile_row] = (owner, layout_row, layout_column, slot)

        found_owner = false
        for candidate in 1:owner_count
            if owners_in_tile[candidate] == owner
                found_owner = true
                break
            end
        end
        if !found_owner
            owner_count += 1
            owners_in_tile[owner_count] = owner
        end
    end
    return unique_count, owner_count, channel_cursor
end

function _observable_apply_owner_tile!(Z::AbstractMatrix{T}, A,
        row_map::Vector{NTuple{4,Int}}, unique_rows::Vector{Tuple{Int,Int}},
        unique_count::Int, owners_in_tile::Vector{Int}, owner_count::Int,
        packed_source::Vector{Matrix{T}}, temp::Matrix{T}, rhs_count::Int,
        context::ObservableRowTileContext) where T
    fill!(Z, zero(T))
    terms = _observable_matrix_element_terms(A)
    for owner_index in 1:owner_count
        owner = owners_in_tile[owner_index]
        for (sum_coefficient, plan) in terms
            iszero(sum_coefficient) && continue
            for contraction in plan.owners[owner]
                iszero(contraction.coefficient) && continue
                input_group = context.source.groups[contraction.input]
                source_layout_capacity = packed_source[contraction.input]
                source_layout = view(source_layout_capacity, :,
                    1:input_group.dim13 * rhs_count)
                packed_columns = size(source_layout, 2)
                for slot in 1:unique_count
                    row_owner, layout_row = unique_rows[slot]
                    row_owner == owner || continue
                    mul!(view(temp, slot:slot, 1:packed_columns),
                         view(contraction.left, layout_row:layout_row, :),
                         source_layout)
                end
                weight = sum_coefficient * contraction.coefficient
                for tile_row in axes(Z, 1)
                    row_owner, _, layout_column, slot = row_map[tile_row]
                    row_owner == owner || continue
                    right_row = view(contraction.right, layout_column, :)
                    for rhs in 1:rhs_count
                        column_offset = (rhs - 1) * input_group.dim13
                        value = zero(T)
                        @inbounds for column in 1:input_group.dim13
                            value += temp[slot, column_offset + column] * right_row[column]
                        end
                        Z[tile_row, rhs] += weight * value
                    end
                end
            end
        end
    end
    return Z
end

"""Compute SO(5) observable matrix elements with target owner-row tiles.

Source flat sector vectors are gathered into owner layouts once per RHS batch,
then reused across all target tiles. Each tile maps its flat target rows through
the channel offsets and `(owner, row, column)` placements, contracts only the
selected owner rows, and never builds a full target action output. The budget
includes packed source layouts, the target tile, selected-row contraction
scratch, channel-owner metadata, and bounded row maps. Unsupported mutable or
matrix-free term types fail closed. This dedicated Core `matrix_elements`
specialization owns the RHS-outer loop because the generic tile-block loop would
re-gather the source layouts for every target tile.
"""
function _observable_matrix_elements(A, source, target;
        target_tile_rows::Int=256, rhs_block::Int=64,
        tile_budget_bytes::Int=FuzzySphereCore.MATRIX_ELEMENT_TILE_BUDGET_BYTES)
    target_tile_rows >= 1 || throw(ArgumentError("target_tile_rows must be positive"))
    rhs_block >= 1 || throw(ArgumentError("rhs_block must be positive"))
    tile_budget_bytes >= 1 || throw(ArgumentError("tile_budget_bytes must be positive"))
    hasproperty(source, :V) || throw(ArgumentError("source states must expose a V matrix"))
    hasproperty(target, :V) || throw(ArgumentError("target states must expose a V matrix"))
    Vs = source.V
    Vt = target.V
    size(A, 2) == size(Vs, 1) ||
        throw(DimensionMismatch("operator source dimension does not match source.V"))
    size(A, 1) == size(Vt, 1) ||
        throw(DimensionMismatch("operator target dimension does not match target.V"))
    T = promote_type(eltype(A), eltype(Vs), eltype(Vt))
    (isconcretetype(T) && isbitstype(T)) ||
        throw(ArgumentError("SO5 tiled matrix_elements requires a concrete isbits state element type"))
    M = zeros(T, size(Vt, 2), size(Vs, 2))
    (size(Vt, 2) == 0 || size(Vs, 2) == 0 || size(A, 1) == 0) && return M

    context = _observable_row_tile_context(A)
    context === nothing && return M
    context.has_active_terms || return M
    all(term -> last(term) isa DensityTensorPlan,
        _observable_matrix_element_terms(A)) || throw(ArgumentError(
            "SO5 observable has no selected-target-row action for one or more terms"))

    rhs_requested = min(rhs_block, size(Vs, 2))
    max_tile_rows, rhs_count = _observable_row_tile_plan(context, size(A, 1),
        rhs_requested, sizeof(T), target_tile_rows, tile_budget_bytes)
    channel_owners = _observable_target_channel_owners(context.target)
    row_map = Vector{NTuple{4,Int}}(undef, max_tile_rows)
    unique_rows = Vector{Tuple{Int,Int}}(undef, max_tile_rows)
    owners_in_tile = Vector{Int}(undef, max_tile_rows)
    Z = Matrix{T}(undef, max_tile_rows, rhs_count)
    planned_working_bytes = _observable_row_tile_working_bytes(context,
        max_tile_rows, rhs_count, sizeof(T))
    packed_source = _observable_source_layout_buffers(context.source, rhs_count, T)
    temp = Matrix{T}(undef, max_tile_rows,
        context.max_input_dim13 * rhs_count)
    rhs_batches = cld(size(Vs, 2), rhs_count)
    target_tiles = cld(size(A, 1), max_tile_rows)
    source_logical_bytes = Int128(length(Vs)) * sizeof(eltype(Vs))
    target_logical_bytes = Int128(length(Vt)) * sizeof(eltype(Vt)) * rhs_batches
    @info "SO5 owner-row matrix-element contraction" operator_type=string(typeof(A)) target_tile_count=target_tiles target_tile_rows=max_tile_rows rhs_block=rhs_count tile_budget_bytes=tile_budget_bytes planned_working_bytes=planned_working_bytes source_access_pass_count=rhs_batches target_access_pass_count=(target_tiles * rhs_batches) source_access_bytes=source_logical_bytes target_access_bytes=target_logical_bytes source_access_semantics="one grouped gather per RHS batch, reused by all target tiles; logical view-scan estimate"

    for first_rhs in 1:rhs_count:size(Vs, 2)
        last_rhs = min(size(Vs, 2), first_rhs + rhs_count - 1)
        rhs_columns = first_rhs:last_rhs
        batch_rhs_count = length(rhs_columns)
        _observable_pack_source_batch!(packed_source, context.source, Vs,
            rhs_columns)
        channel_cursor = 1
        for first_row in 1:max_tile_rows:size(A, 1)
            last_row = min(size(A, 1), first_row + max_tile_rows - 1)
            rows = first_row:last_row
            tile_rows = length(rows)
            unique_count, owner_count, channel_cursor = _observable_map_target_rows!(
                row_map, unique_rows, owners_in_tile, rows, context.target,
                channel_owners, channel_cursor)
            Ztile = view(Z, 1:tile_rows, 1:batch_rhs_count)
            _observable_apply_owner_tile!(Ztile, A, row_map, unique_rows,
                unique_count, owners_in_tile, owner_count, packed_source, temp,
                batch_rhs_count, context)
            Wt_tile = view(Vt, rows, :)
            mul!(view(M, :, rhs_columns), adjoint(Wt_tile), Ztile,
                 one(T), one(T))
        end
    end
    @info "SO5 owner-row matrix-element contraction complete" source_group_gather_count=rhs_batches target_tile_count=target_tiles peak_working_bytes=planned_working_bytes tile_budget_bytes=tile_budget_bytes
    return M
end

matrix_elements(A::ObservableSum, source, target; kwargs...) =
    _observable_matrix_elements(A, source, target; kwargs...)
matrix_elements(A::DensityTensorPlan, source, target; kwargs...) =
    _observable_matrix_elements(A, source, target; kwargs...)

function matrix_elements(A::Adjoint{<:Any,<:ObservableSum}, source, target; kwargs...)
    return adjoint(matrix_elements(parent(A), target, source; kwargs...))
end
function matrix_elements(A::Adjoint{<:Any,<:DensityTensorPlan}, source, target; kwargs...)
    return adjoint(matrix_elements(parent(A), target, source; kwargs...))
end

# An ObservableSum is a read-only plan. Its child density tensors keep only
# their shared contraction matrices; action_workspace materializes an executor.
function action_workspace(A::ObservableSum)
    terms_ws = Tuple{ComplexF64,Any}[(c, action_workspace(B)) for (c, B) in A.terms]
    bx = zeros(Float64, A.dims[2])
    by = zeros(Float64, A.dims[1])
    ws = ObservableWorkspace(bx, by, current_task())
    ObservableSum(A.dims, terms_ws, ws; plan_terms=false)
end

function _with_task_workspace(f::Function, A::ObservableSum)
    FuzzySphereCore.MemoryGovernance.with_workspace(
        f, A, () -> action_workspace(A))
end

function _mul_with_workspace!(y::AbstractVector{T}, A::ObservableSum, x::AbstractVector{T}, ws::ObservableWorkspace) where T<:Real
    fill!(y, zero(T))
    m, n = A.dims
    if length(ws.bx) != n
        ws.bx = zeros(Float64, n)
    end
    if length(ws.by) != m
        ws.by = zeros(Float64, m)
    end
    bx = ws.bx
    by = ws.by
    copyto!(bx, x)
    for (c, B) in A.terms
        if !iszero(imag(c))
            throw(ArgumentError("ObservableSum has non-zero imaginary phase in real mul! - use ComplexF64 output"))
        end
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

# High-performance zero-allocation real-vector action
function LinearAlgebra.mul!(y::AbstractVector{T}, A::ObservableSum, x::AbstractVector{T}) where T<:Real
    if A.ws !== nothing && A.ws.task === current_task()
        return _mul_with_workspace!(y, A, x, A.ws)
    else
        return _with_task_workspace(A) do act
            _mul_with_workspace!(y, act, x, act.ws)
        end
    end
end

function _mul_with_workspace!(y::AbstractVector{ComplexF64}, A::ObservableSum, x::AbstractVector{T}, ws::ObservableWorkspace) where T<:Real
    fill!(y, zero(ComplexF64))
    m, n = A.dims
    if length(ws.bx) != n
        ws.bx = zeros(Float64, n)
    end
    if length(ws.by) != m
        ws.by = zeros(Float64, m)
    end
    bx = ws.bx
    by = ws.by
    copyto!(bx, x)
    for (c, B) in A.terms
        mul!(by, B, bx)
        @inbounds for i in 1:m
            y[i] += c * by[i]
        end
    end
    y
end

# Zero-allocation mixed real-to-complex action
function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}, A::ObservableSum, x::AbstractVector{T}) where T<:Real
    if A.ws !== nothing && A.ws.task === current_task()
        return _mul_with_workspace!(y, A, x, A.ws)
    else
        return _with_task_workspace(A) do act
            _mul_with_workspace!(y, act, x, act.ws)
        end
    end
end

function _mul_with_workspace!(y::AbstractVector{ComplexF64}, A::ObservableSum, x::AbstractVector{ComplexF64}, ws::ObservableWorkspace)
    fill!(y, zero(ComplexF64))
    m, n = A.dims
    if length(ws.bx) != n
        ws.bx = zeros(Float64, n)
    end
    if length(ws.by) != m
        ws.by = zeros(Float64, m)
    end
    bx = ws.bx
    by = ws.by
    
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

# Fallback for complex vectors
function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}, A::ObservableSum, x::AbstractVector{ComplexF64})
    if A.ws !== nothing && A.ws.task === current_task()
        return _mul_with_workspace!(y, A, x, A.ws)
    else
        return _with_task_workspace(A) do act
            _mul_with_workspace!(y, act, x, act.ws)
        end
    end
end

Base.:*(A::ObservableSum, x::AbstractVector) = mul!(zeros(ComplexF64, size(A, 1)), A, x)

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
    temp_k::Vector{ComplexF64}
    term_n::Vector{ComplexF64}
    task::Task
    function SO5CasimirWorkspace(temp_k::Vector{ComplexF64}=ComplexF64[], term_n::Vector{ComplexF64}=ComplexF64[], task::Task=current_task())
        new(temp_k, term_n, task)
    end
end

struct SO5Casimir <: AbstractMatrix{ComplexF64}
    dimension::Int
    terms::Tuple
    ws::Union{Nothing,SO5CasimirWorkspace}
    function SO5Casimir(dim::Integer, terms::AbstractVector, ws::Union{Nothing,SO5CasimirWorkspace}=nothing)
        converted = Tuple{Any,Any}[(f, b) for (f, b) in terms]
        new(Int(dim), Tuple(converted), ws)
    end
end
Base.size(A::SO5Casimir) = (A.dimension, A.dimension)
LinearAlgebra.ishermitian(::SO5Casimir) = true

function action_workspace(A::SO5Casimir)
    terms_ws = Tuple{Any,Any}[(action_workspace(f), action_workspace(b)) for (f, b) in A.terms]
    max_k = 0
    for idx in 1:length(terms_ws)
        forward, _ = terms_ws[idx]
        if forward !== nothing
            max_k = max(max_k, size(forward, 1))
        end
    end
    ws = SO5CasimirWorkspace(zeros(ComplexF64, max_k), zeros(ComplexF64, A.dimension), current_task())
    SO5Casimir(A.dimension, terms_ws, ws)
end

function _with_task_workspace(f::Function, A::SO5Casimir)
    FuzzySphereCore.MemoryGovernance.with_workspace(
        f, A, () -> action_workspace(A))
end

function _mul_with_workspace!(y::AbstractVector{T}, A::SO5Casimir, x::AbstractVector{T}, ws::SO5CasimirWorkspace) where T<:Real
    fill!(y, zero(T))
    n = A.dimension
    num_terms = length(A.terms)
    num_terms == 0 && return y

    # Find maximum intermediate dimension across all generator terms
    max_k = 0
    for idx in 1:num_terms
        forward, _ = A.terms[idx]
        if forward !== nothing
            max_k = max(max_k, size(forward, 1))
        end
    end
    if length(ws.temp_k) < max_k
        ws.temp_k = zeros(ComplexF64, max_k)
    end
    if length(ws.term_n) != n
        ws.term_n = zeros(ComplexF64, n)
    end

    temp_k = ws.temp_k
    term_n = ws.term_n

    # Inner-threaded sequential term contraction:
    # Frees all 256 physical threads to parallelize EACH generator's tensor tiles completely!
    # Slashes memory by 10x (1 shared buffer instead of 10) and eliminates outer-loop 10-core ceiling.
    for idx in 1:num_terms
        forward, backward = A.terms[idx]
        k = size(forward, 1)
        sub_temp_k = view(temp_k, 1:k)
        
        # Forward pass (in-place, 256-threads inside DensityTensor)
        mul!(sub_temp_k, forward, x)
        # Backward pass (in-place, 256-threads inside DensityTensor)
        mul!(term_n, backward, sub_temp_k)
        
        @inbounds for i in 1:n
            y[i] += real(term_n[i])
        end
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector{T}, A::SO5Casimir, x::AbstractVector{T}) where T<:Real
    if A.ws !== nothing && A.ws.task === current_task()
        return _mul_with_workspace!(y, A, x, A.ws)
    else
        return _with_task_workspace(A) do act
            _mul_with_workspace!(y, act, x, act.ws)
        end
    end
end

function _mul_with_workspace!(y::AbstractVector{ComplexF64}, A::SO5Casimir, x::AbstractVector{ComplexF64}, ws::SO5CasimirWorkspace)
    fill!(y, zero(ComplexF64))
    n = A.dimension
    num_terms = length(A.terms)
    num_terms == 0 && return y

    max_k = 0
    for idx in 1:num_terms
        forward, _ = A.terms[idx]
        if forward !== nothing
            max_k = max(max_k, size(forward, 1))
        end
    end
    if length(ws.temp_k) < max_k
        ws.temp_k = zeros(ComplexF64, max_k)
    end
    if length(ws.term_n) != n
        ws.term_n = zeros(ComplexF64, n)
    end

    temp_k = ws.temp_k
    term_n = ws.term_n

    for idx in 1:num_terms
        forward, backward = A.terms[idx]
        k = size(forward, 1)
        sub_temp_k = view(temp_k, 1:k)
        mul!(sub_temp_k, forward, x)
        mul!(term_n, backward, sub_temp_k)
        @inbounds for i in 1:n
            y[i] += term_n[i]
        end
    end
    y
end

function LinearAlgebra.mul!(y::AbstractVector{ComplexF64}, A::SO5Casimir, x::AbstractVector{ComplexF64})
    if A.ws !== nothing && A.ws.task === current_task()
        return _mul_with_workspace!(y, A, x, A.ws)
    else
        return _with_task_workspace(A) do act
            _mul_with_workspace!(y, act, x, act.ws)
        end
    end
end

Base.:*(A::SO5Casimir, x::AbstractVector{T}) where T<:Real = mul!(zeros(Float64, size(A, 1)), A, x)
Base.:*(A::SO5Casimir, x::AbstractVector{ComplexF64}) = mul!(zeros(ComplexF64, size(A, 1)), A, x)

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

"""Run a verification phase with one reusable complete-Casimir executor.

The caller retains only the source sector between phases. Companion sectors,
operator plans and execution buffers are built here, reused for all vectors in
`f`, and are not inserted into the task's long-lived fallback workspace arena.
Return numerical results from `f`, not the executor, to end its lifetime here.
"""
function with_so5_casimir_workspace(f::Function,source::BlockLazySector;parallel=false)
    FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
        executor=action_workspace(so5_casimir(source;parallel))
        f(executor)
    end
end

# Keep each pair's executor references in a separate frame so that optional
# collection after this call cannot retain the previous pair through loop locals.
Base.@noinline function _casimir_apply_streamed_pair!(Y, forward, backward, X,
                                                     input, intermediate, output)
    FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
        f = action_workspace(forward)
        b = action_workspace(backward)
        work = view(intermediate, 1:size(forward, 1))
        for j in axes(X, 2)
            copyto!(input, view(X, :, j))
            mul!(work, f, input)
            mul!(output, b, work)
            for i in axes(Y, 1)
                Y[i, j] += output[i]
            end
        end
    end
    nothing
end

"""
    so5_casimir_apply_streamed!(Y, plan::SO5Casimir, X; purge_terms=false)

Apply the full Casimir to a matrix of real or complex vectors. Only one
forward/backward execution pair is materialized at a time and is reused across
all columns of X. Y is ComplexF64, preserving any imaginary residual. Read-only
plans remain reusable between energy clusters; no full executor is cached.
`purge_terms=true` collects unreachable pair buffers between terms, trading GC
time for a bounded live workspace. It does not guarantee RSS is returned to OS.
X and Y must not alias. Pass a read-only plan (not an already materialized
executor) to obtain the memory reduction.
"""
function so5_casimir_apply_streamed!(Y::AbstractMatrix{ComplexF64},
        A::SO5Casimir, X::AbstractMatrix; purge_terms::Bool=false)
    size(Y) == size(X) && size(X, 1) == A.dimension || throw(DimensionMismatch())
    Base.mightalias(Y, X) && throw(ArgumentError("Casimir input/output must not alias"))
    eltype(X) <: Union{Real,Complex} || throw(ArgumentError("numeric Casimir input required"))
    A.ws === nothing || throw(ArgumentError("streamed Casimir requires a read-only plan"))
    fill!(Y, 0)
    isempty(X) && return Y
    input = zeros(ComplexF64, A.dimension)
    output = similar(input)
    max_k = maximum((size(f, 1) for (f, _) in A.terms); init=0)
    intermediate = zeros(ComplexF64, max_k)
    for (forward, backward) in A.terms
        _casimir_apply_streamed_pair!(Y, forward, backward, X,
                                     input, intermediate, output)
        purge_terms && GC.gc(true)
    end
    Y
end

function so5_casimir_apply_streamed!(Y::AbstractMatrix{ComplexF64},
        source::BlockLazySector, X::AbstractMatrix; parallel=false, purge_terms::Bool=false)
    so5_casimir_apply_streamed!(Y, so5_casimir(source; parallel), X; purge_terms)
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

function _contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false,plan=false)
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
    if plan
        _tensor_plan_from_blocks(source,target,bs;two_rank=2,parallel)
    else
        tensor_from_blocks(source,target,bs;two_rank=2,parallel)
    end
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
        den=_contact_moment(source,target,:density;two_M_source,two_M_target,parallel,plan=true)
        pair=_contact_moment(source,target,:pair;two_M_source,two_M_target,parallel,plan=true)
        # Projected-field contraction rho² = :rho²: + N rho/(4π).
        # Density t_10 is proportional to total orbital J; this term vanishes
        # between distinct L sectors but is retained for the general API.
        D=t_coefficient_matrix(source.N,2,0)
        orbital=collect(0:source.N-1).-((source.N-1)/2)
        conversion=dot(diag(D),orbital)/sum(abs2,D)/(0.5(source.N+1))
        one=_density_tensor_plan(source,target;two_rank=2,two_M_source,two_M_target,parallel)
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




function Base.Matrix(A::SO5Casimir)
    n = A.dimension
    M = zeros(Float64, n, n)
    v = zeros(Float64, n)
    for j in 1:n
        v[j] = 1.0
        mul!(view(M, :, j), A, v)
        v[j] = 0.0
    end
    M
end


"""
    project_so5_casimir_subspace(source::BlockLazySector, V::AbstractMatrix{T};
                                 parallel::Bool=true, cleanup_mode::Symbol=:standalone) where {T<:Union{Float64,ComplexF64}}

Streaming channel projection of SO(5) Casimir C2 onto the subspace spanned by columns of V.
Computes the Hermitian matrix M_C2 = V' * C2 * V without ever holding all companion
sectors simultaneously in memory. Complex columns retain their relative phase through
the real/imaginary cross terms in the channel Gram matrix. Target-action tiles and the
batched left-product scratch share a 64 MiB working budget. The budget excludes the
once-gathered packed source RHS layouts, the O(m^2) Gram matrices and reduction scratch,
and operator plans. A target tile is rejected if even one row exceeds the budget.
`:standalone` performs a memory purge on return or error; `:deferred` leaves cleanup to
an owning solve scope.
"""
function _with_casimir_projection_cleanup(f::Function, cleanup_mode::Symbol,
        stage_name::String, cleanup_fn::Function=sync_purge_memory!)
    cleanup_mode in (:standalone,:deferred) ||
        throw(ArgumentError("cleanup_mode must be :standalone or :deferred"))
    try
        return f()
    finally
        cleanup_mode===:standalone && cleanup_fn(stage_name;verbose=false)
    end
end

function project_so5_casimir_subspace(source::BlockLazySector, V::AbstractMatrix{T};
                                     parallel::Bool=true,cleanup_mode::Symbol=:standalone) where {T<:Union{Float64,ComplexF64}}
    n, m = size(V)
    source.dim == n || throw(DimensionMismatch("V column dimension $n != sector dim $(source.dim)"))
    _with_casimir_projection_cleanup(cleanup_mode,"Casimir Streaming Complete") do
        _project_so5_casimir_subspace(source,V,parallel)
    end
end

const SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES = 64 * 1024^2
const SO5_CASIMIR_RHS_BATCH_SIZE = 16

"""Gather every RHS once into the source owner's dense layout, shared by all target tiles."""
function _gather_casimir_projection_inputs(source::BlockLazySector, V::AbstractMatrix{T}) where {T<:Union{Float64,ComplexF64}}
    rhs_count = size(V, 2)
    real_inputs = [zeros(Float64, g.dim24, g.dim13 * rhs_count) for g in source.groups]
    imag_inputs = T === ComplexF64 ?
        [zeros(Float64, g.dim24, g.dim13 * rhs_count) for g in source.groups] : nothing

    for (gi, group) in enumerate(source.groups)
        for (ci, row_offset, col_offset) in group.placements
            channel = source.channels[ci]
            nrow = m24(channel)
            ncol = m13(channel)
            for rhs in 1:rhs_count
                rhs_col_offset = (rhs - 1) * group.dim13
                for col in 1:ncol, row in 1:nrow
                    source_row = channel.offset + (col - 1) * nrow + row
                    target_row = row_offset + row
                    target_col = rhs_col_offset + col_offset + col
                    value = V[source_row, rhs]
                    real_inputs[gi][target_row, target_col] = real(value)
                    if imag_inputs !== nothing
                        imag_inputs[gi][target_row, target_col] = imag(value)
                    end
                end
            end
        end
    end
    return real_inputs, imag_inputs
end

function _casimir_projection_tile_rows(group::CoupledGroup, source::BlockLazySector,
                                       rhs_count::Int, rhs_batch_size::Int,
                                       complex_input::Bool)
    max_source_cols = maximum((g.dim13 for g in source.groups); init=0)
    output_bytes_per_row = Int128(2 * sizeof(Float64)) * Int128(group.dim13) * Int128(rhs_count)
    scratch_bytes_per_row = Int128(sizeof(Float64)) * Int128(max_source_cols) *
        Int128(rhs_batch_size) * (complex_input ? 2 : 1)
    bytes_per_row = max(Int128(1), output_bytes_per_row + scratch_bytes_per_row)
    if bytes_per_row > SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES
        throw(ArgumentError("one Casimir target row for group $(group.key) requires " *
            "$(bytes_per_row) bytes, exceeding the $(SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES)-byte tile budget"))
    end
    tile_capacity = Int(div(SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES, bytes_per_row))
    return max(1, min(group.dim24, tile_capacity))
end

"""Add one real-factor density block to a complex target tile over batched RHS columns."""
function _add_casimir_density_block_tile!(tile_real::Array{Float64,3},
        tile_imag::Array{Float64,3}, scratch_real::Matrix{Float64},
        scratch_imag, term_coefficient::ComplexF64, term::DensityContractionPlan,
        group_rows::UnitRange{Int}, real_inputs, imag_inputs;
        parallel::Bool, rhs_batch_size::Int)
    tile_row_count = length(group_rows)
    source_real = real_inputs[term.input]
    source_imag = imag_inputs === nothing ? nothing : imag_inputs[term.input]
    source_group_cols = size(source_real, 1) == 0 ? 0 :
        div(size(source_real, 2), size(tile_real, 3))
    rhs_count = size(tile_real, 3)
    coefficient = term.coefficient * term_coefficient
    coefficient_real = real(coefficient)
    coefficient_imag = imag(coefficient)
    (iszero(coefficient_real) && iszero(coefficient_imag)) && return nothing

    left_tile = view(term.left, group_rows, :)
    right_transpose = transpose(term.right)
    for rhs_first in 1:rhs_batch_size:rhs_count
        rhs_last = min(rhs_count, rhs_first + rhs_batch_size - 1)
        batch_count = rhs_last - rhs_first + 1
        source_cols = ((rhs_first - 1) * source_group_cols + 1):(rhs_last * source_group_cols)
        scratch_cols = 1:(batch_count * source_group_cols)
        scratch_real_batch = view(scratch_real, 1:tile_row_count, scratch_cols)
        mul!(scratch_real_batch, left_tile, view(source_real, :, source_cols))
        if source_imag !== nothing
            scratch_imag_batch = view(scratch_imag, 1:tile_row_count, scratch_cols)
            mul!(scratch_imag_batch, left_tile, view(source_imag, :, source_cols))
        end

        function add_rhs!(batch_offset::Int)
            rhs = rhs_first + batch_offset - 1
            block_cols = ((batch_offset - 1) * source_group_cols + 1):(batch_offset * source_group_cols)
            tmp_real = view(scratch_real, 1:tile_row_count, block_cols)
            out_real = view(tile_real, 1:tile_row_count, :, rhs)
            out_imag = view(tile_imag, 1:tile_row_count, :, rhs)
            if !iszero(coefficient_real)
                mul!(out_real, tmp_real, right_transpose, coefficient_real, 1.0)
                mul!(out_imag, tmp_real, right_transpose, coefficient_imag, 1.0)
            elseif !iszero(coefficient_imag)
                mul!(out_imag, tmp_real, right_transpose, coefficient_imag, 1.0)
            end
            if source_imag !== nothing
                tmp_imag = view(scratch_imag, 1:tile_row_count, block_cols)
                if !iszero(coefficient_imag)
                    mul!(out_real, tmp_imag, right_transpose, -coefficient_imag, 1.0)
                end
                if !iszero(coefficient_real)
                    mul!(out_imag, tmp_imag, right_transpose, coefficient_real, 1.0)
                end
            end
            nothing
        end

        if parallel && Threads.nthreads() > 1
            Threads.@threads :static for batch_offset in 1:batch_count
                add_rhs!(batch_offset)
            end
        else
            for batch_offset in 1:batch_count
                add_rhs!(batch_offset)
            end
        end
    end
    return nothing
end

function _add_real_gram_to_complex!(destination::Matrix{ComplexF64},
        left::AbstractMatrix{Float64}, right::AbstractMatrix{Float64},
        factor::ComplexF64)
    gram = parallel_matrix_inner_product(left, right)
    @inbounds for j in axes(gram, 2), i in axes(gram, 1)
        destination[i, j] += factor * gram[i, j]
    end
    return nothing
end

function _accumulate_casimir_tile_gram!(M_C2::Matrix{ComplexF64},
        tile_real::Array{Float64,3}, tile_imag::Array{Float64,3},
        target::BlockLazySector, group::CoupledGroup,
        tile_first::Int, tile_last::Int)
    rhs_count = size(tile_real, 3)
    for (ci, row_offset, col_offset) in group.placements
        channel = target.channels[ci]
        nrow = m24(channel)
        ncol = m13(channel)
        block_first = max(tile_first, row_offset + 1)
        block_last = min(tile_last, row_offset + nrow)
        block_first <= block_last || continue
        tile_rows = (block_first - tile_first + 1):(block_last - tile_first + 1)
        tile_cols = (col_offset + 1):(col_offset + ncol)
        block_rows = length(tile_rows) * ncol
        U_real = reshape(view(tile_real, tile_rows, tile_cols, :), block_rows, rhs_count)
        U_imag = reshape(view(tile_imag, tile_rows, tile_cols, :), block_rows, rhs_count)
        # Accumulate one reduction at a time so four m×m Gram temporaries are
        # never live together. The cross terms retain every complex phase.
        _add_real_gram_to_complex!(M_C2, U_real, U_real, 1.0 + 0.0im)
        _add_real_gram_to_complex!(M_C2, U_imag, U_imag, 1.0 + 0.0im)
        _add_real_gram_to_complex!(M_C2, U_real, U_imag, 0.0 + 1.0im)
        _add_real_gram_to_complex!(M_C2, U_imag, U_real, 0.0 - 1.0im)
    end
    return M_C2
end

function _project_so5_casimir_subspace(source::BlockLazySector, V::AbstractMatrix{T}, parallel::Bool) where {T<:Union{Float64,ComplexF64}}
    n, rhs_count = size(V)
    rhs_count == 0 && return zeros(T, 0, 0)
    generators = [-im * (SO5_GAMMAS[a] * SO5_GAMMAS[b] - SO5_GAMMAS[b] * SO5_GAMMAS[a]) / (4sqrt(2)) for a in 1:5 for b in a+1:5]
    shifts = unique([SO5_CHARGES[f] .- SO5_CHARGES[g] for f in 1:4 for g in 1:4])
    rhs_batch_size = min(SO5_CASIMIR_RHS_BATCH_SIZE, rhs_count)
    real_inputs, imag_inputs = _gather_casimir_projection_inputs(source, V)
    source_layout_elements = sum(Int128(g.dim24) * Int128(g.dim13) for g in source.groups; init=Int128(0))
    source_input_bytes = source_layout_elements * rhs_count * sizeof(Float64) * (T === ComplexF64 ? 2 : 1)
    gram_bytes = Int128(rhs_count) * Int128(rhs_count) * sizeof(ComplexF64)
    reduction_workspace_bytes = Int128(rhs_count) * Int128(rhs_count) * sizeof(Float64) * (Threads.nthreads() + 1)
    println("[CASIMIR STREAMING] Source RHS layouts gathered once: $(source_input_bytes) bytes; " *
        "target tile plus left scratch budget=$(SO5_CASIMIR_GRAM_TILE_BUDGET_BYTES) bytes; " *
        "persistent Gram=$(gram_bytes) bytes; one real reduction workspace up to " *
        "$(reduction_workspace_bytes) bytes (excluding operator plans).")
    flush(stdout)

    M_C2 = zeros(ComplexF64, rhs_count, rhs_count)
    println("[CASIMIR STREAMING] Starting target-tiled channel projection on $(rhs_count)-dim subspace...")
    flush(stdout)
    channel_count = 0
    for dq in shifts
        parts = [vec([SO5_CHARGES[f] .- SO5_CHARGES[g] == dq ? generator[f,g] : 0im for f in 1:4, g in 1:4]) for generator in generators]
        V_gram = Matrix{ComplexF64}(hcat(parts...))
        ev = eigen(Hermitian(V_gram * V_gram'))
        maximum(real.(ev.values); init=0.0) > 1e-13 || continue

        target = (dq[1] == 0 && dq[2] == 0) ? source : observable_sector(source; q1=source.q1 + dq[1], q2=source.q2 + dq[2])
        target.dim == 0 && continue
        channel_count += 1
        max_source_cols = maximum((g.dim13 for g in source.groups); init=1)
        for a in eachindex(real.(ev.values))
            value = real(ev.values[a])
            value > 1e-13 || continue
            F = reshape(sqrt(value) .* ev.vectors[:, a], 4, 4)
            charge = flavour_charge(source, target, F; parallel=parallel)
            size(charge) == (target.dim, source.dim) || throw(DimensionMismatch("flavour charge plan has unexpected dimensions"))
            for (_, plan) in charge.terms
                plan isa DensityTensorPlan || throw(ArgumentError("Casimir tiled projection requires DensityTensorPlan flavour terms"))
                plan.source === source && plan.target === target ||
                    throw(ArgumentError("flavour term source/target identity does not match Casimir projection"))
            end

            for group_index in eachindex(target.groups)
                group = target.groups[group_index]
                tile_rows = _casimir_projection_tile_rows(group, source, rhs_count,
                    rhs_batch_size, T === ComplexF64)
                tile_real = zeros(Float64, tile_rows, group.dim13, rhs_count)
                tile_imag = zeros(Float64, tile_rows, group.dim13, rhs_count)
                scratch_real = zeros(Float64, tile_rows, max_source_cols * rhs_batch_size)
                scratch_imag = T === ComplexF64 ?
                    zeros(Float64, tile_rows, max_source_cols * rhs_batch_size) : nothing
                for tile_first in 1:tile_rows:group.dim24
                    tile_last = min(group.dim24, tile_first + tile_rows - 1)
                    group_rows = tile_first:tile_last
                    fill!(tile_real, 0.0)
                    fill!(tile_imag, 0.0)
                    # The root action is outside the RHS loop; every flavour block
                    # is accumulated into this tile before its Gram contribution.
                    for (flavour_coefficient, plan) in charge.terms
                        owner_blocks = plan.owners[group_index]
                        for block in owner_blocks
                            _add_casimir_density_block_tile!(tile_real, tile_imag,
                                scratch_real, scratch_imag, flavour_coefficient,
                                block, group_rows, real_inputs, imag_inputs;
                                parallel, rhs_batch_size)
                        end
                    end
                    _accumulate_casimir_tile_gram!(M_C2, tile_real, tile_imag,
                        target, group, tile_first, tile_last)
                end
                tile_real = nothing
                tile_imag = nothing
                scratch_real = nothing
                scratch_imag = nothing
            end
            charge = nothing
        end
        if target !== source
            target = nothing
        end
        GC.gc(false)
    end

    M_C2 .= (M_C2 .+ M_C2') ./ 2.0
    println("[CASIMIR STREAMING] Target-tiled channel projection complete ($channel_count channels processed).")
    flush(stdout)
    return T === Float64 ? Matrix{Float64}(real.(M_C2)) : M_C2
end


"""
    apply_so5_casimir_streamed!(y, source::BlockLazySector, x; parallel::Bool=true)

Apply the complete SO(5) Casimir action. Real and ComplexF64 vectors are
supported; each ephemeral root operator runs in a short-lived workspace arena.
"""
function apply_so5_casimir_streamed!(y::AbstractVector{T}, source::BlockLazySector,
                                     x::AbstractVector{S}; parallel::Bool=true) where {T<:Number,S<:Number}
    (T === Float64 || T === ComplexF64) || throw(ArgumentError("C2 action output must be Float64 or ComplexF64"))
    (S === Float64 || S === ComplexF64) || throw(ArgumentError("C2 action input must be Float64 or ComplexF64"))
    T === Float64 && S === ComplexF64 && throw(ArgumentError("complex C2 input requires a complex output"))
    length(x) == source.dim && length(y) == source.dim || throw(DimensionMismatch("C2 action vector length"))
    return FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
        _apply_so5_casimir_streamed!(y, source, x; parallel=parallel)
    end
end

function _apply_so5_casimir_streamed!(y::AbstractVector{T}, source::BlockLazySector,
                                      x::AbstractVector{S}; parallel::Bool=true) where {T<:Number,S<:Number}
    fill!(y, zero(T))
    n = source.dim
    generators = [-im * (SO5_GAMMAS[a] * SO5_GAMMAS[b] - SO5_GAMMAS[b] * SO5_GAMMAS[a]) / (4sqrt(2)) for a in 1:5 for b in a+1:5]
    shifts = unique([SO5_CHARGES[f] .- SO5_CHARGES[g] for f in 1:4 for g in 1:4])
    for dq in shifts
        parts = [vec([
            SO5_CHARGES[f] .- SO5_CHARGES[g] == dq ?
                getindex(generator_matrix, f, g) : zero(eltype(generator_matrix))
            for f in 1:4, g in 1:4
        ]) for generator_matrix in generators]
        V_gram = Matrix{ComplexF64}(hcat(parts...))
        ev = eigen(Hermitian(V_gram * adjoint(V_gram)))
        maximum(real.(ev.values); init=0.0) > 1e-13 || continue
        target = (dq[1] == 0 && dq[2] == 0) ? source : observable_sector(source; q1=source.q1 + dq[1], q2=source.q2 + dq[2])
        target.dim == 0 && continue
        u_complex = zeros(ComplexF64, target.dim)
        w_complex = zeros(ComplexF64, n)
        for a in eachindex(real.(ev.values))
            val = real.(ev.values)[a]
            val > 1e-13 || continue
            F = reshape(sqrt(val) .* ev.vectors[:, a], 4, 4)
            fwd = flavour_charge(source, target, F; parallel=parallel)
            bwd = flavour_charge(target, source, adjoint(F); parallel=parallel)
            # Each root action owns a short-lived executor arena. This keeps
            # transient companion plans out of a long-lived task cache.
            FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
                mul!(u_complex, fwd, x)
                mul!(w_complex, bwd, u_complex)
            end
            if T <: Real
                @inbounds @simd for i in 1:n
                    y[i] += real(w_complex[i])
                end
            else
                @inbounds @simd for i in 1:n
                    y[i] += w_complex[i]
                end
            end
            fwd = nothing; bwd = nothing
        end
        if target !== source; target = nothing; end
        u_complex = nothing; w_complex = nothing; GC.gc(false)
    end
    return y
end

"""
    purify_casimir_seed!(v::Vector{Float64}, s::BlockLazySector; target_casimir::Real=0.0, parallel::Bool=true, n_steps::Int=25)

Disabled legacy heuristic. Its finite polynomial iteration does not certify a
full-operator Casimir residual, so it must not return a vector presented as a
purified target-sector seed. Pass the original seed through
`solve_dqcp_sector(...; v_initial=v)` instead; that path checks the final
returned vectors with the full streamed Casimir action.
"""
function purify_casimir_seed!(v::Vector{Float64}, s::BlockLazySector; target_casimir::Real=0.0, parallel::Bool=true, n_steps::Int=25)
    throw(ArgumentError("purify_casimir_seed! is disabled: the legacy finite-step filter does not certify a full Casimir residual; pass the unmodified seed as v_initial to solve_dqcp_sector"))
end

export apply_so5_casimir_streamed!, purify_casimir_seed!

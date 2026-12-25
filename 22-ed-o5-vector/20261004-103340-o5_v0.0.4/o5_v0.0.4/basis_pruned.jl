module O5PrunedBasis

using FuzzifiED
using FuzzifiED.SO3lver

# Read the frozen v2 quantum-number conventions; do not modify its code/runtime.
include(joinpath(@__DIR__,"..","o5_v0.0.2","basis_222.jl"))
const Baseline = O5Basis222

export build_pruned_segments, build_pruned_space, prune_existing_segments

function _multiplet_payload(space)
    sum(sizeof,space.sts;init=0) +
        sum((sizeof(space.sts1[i]) for i in eachindex(space.sts1)
             if isassigned(space.sts1,i));init=0)
end

"""Copy only reachable multiplet COLUMNS; keep every local Fock row.

The new SegSpace has its own sector/angular metadata and column arrays, so the
input remains unchanged. Basis/Confs objects are shared read-only. No projection
is inserted between factors of a Hamiltonian operator.
"""
function _prune_segment(space::SegSpace{T},n::Int,L::Int;
                        required_Ne_parity::Union{Nothing,Int}=nothing) where T
    old_sectors=Int[]
    kept_l_indices=Vector{Int}[]
    kept_column_indices=Vector{Int}[]
    details=NamedTuple[]
    for sector in axes(space.sec,2)
        k=space.sec[1,sector]
        0<=k<=n || throw(ArgumentError("local Ne lies outside total Ne=n"))
        parity_ok=required_Ne_parity===nothing || mod(k,2)==mod(required_Ne_parity,2)
        cap2=2L+(n-k)*(n-1)
        angular=parity_ok ? findall(j2->j2<=cap2,space.l_rng[sector]) : Int[]
        columns=Int[]
        base=space.ptr_st[sector][1]
        for index in angular
            append!(columns,(space.ptr_st[sector][index]-base+1):
                            (space.ptr_st[sector][index+1]-base))
        end
        push!(details,(old_sector=sector,Ne=k,twice_M=space.sec[2,sector],
            parity_reachable=parity_ok,twice_L_cap=cap2,
            old_multiplets=size(space.sts[sector],2),kept_multiplets=length(columns),
            old_twice_L=copy(space.l_rng[sector]),kept_twice_L=space.l_rng[sector][angular],
            fixed_M_parent_rows=size(space.sts[sector],1)))
        isempty(columns) && continue
        push!(old_sectors,sector);push!(kept_l_indices,angular);push!(kept_column_indices,columns)
    end
    isempty(old_sectors) && throw(ArgumentError("no local multiplets can reach target L=$L"))
    count=length(old_sectors)
    sec=space.sec[:,old_sectors]
    l_rng=Vector{Int64}[]
    l_lookup=Dict{Int64,Int64}[]
    ptr_st=Vector{Int64}[]
    bs=Vector{Basis}(undef,count);bs1=Vector{Basis}(undef,count)
    sts=Vector{Matrix{T}}(undef,count);sts1=Vector{Matrix{T}}(undef,count)
    offset=1
    for new in 1:count
        old=old_sectors[new];indices=kept_l_indices[new];columns=kept_column_indices[new]
        angular=copy(space.l_rng[old][indices])
        push!(l_rng,angular)
        push!(l_lookup,Dict(j2=>j for (j,j2) in enumerate(angular)))
        pointers=Int64[offset]
        for j in indices
            offset+=space.ptr_st[old][j+1]-space.ptr_st[old][j]
            push!(pointers,offset)
        end
        push!(ptr_st,pointers)
        bs[new]=space.bs[old]
        sts[new]=space.sts[old][:,columns]
        if isassigned(space.bs1,old)
            bs1[new]=space.bs1[old]
        end
        if isassigned(space.sts1,old)
            sts1[new]=space.sts1[old][:,columns]
        end
        size(sts[new],2)==last(pointers)-first(pointers) || error("local pointer/column mismatch")
        if sec[2,new]==0
            isassigned(sts1,new) && isassigned(bs1,new) || error("missing M=1 auxiliary components")
            size(sts1[new],2)==size(sts[new],2) || error("auxiliary column mismatch")
        end
    end
    pruned=SegSpace{T}(sec,copy(space.sec_modul),l_rng,l_lookup,ptr_st,bs,bs1,sts,sts1)
    diagnostics=(sectors_before=size(space.sec,2),sectors_after=count,
        multiplets_before=sum(size(a,2) for a in space.sts),multiplets_after=offset-1,
        original_sector_indices=old_sectors,
        multiplet_array_bytes_before=_multiplet_payload(space),
        multiplet_array_bytes_after=_multiplet_payload(pruned),
        all_Fock_rows_retained=true,source_unmodified=true,sector_details=details)
    return pruned,diagnostics
end

function _package(n,L,q1,q2,parity,spaces,ident_seg,diagnostics,origin)
    unique_parts=unique(ident_seg)
    representative_parts=[findfirst(==(i),ident_seg) for i in unique_parts]
    pruning=(mode="exact_Ne_parity_and_target_L_necessary_bound",origin=origin,target_L=L,
        total_Ne=n,C_required_Ne_parity=mod(n-q1-q2,2),
        condition="2*l_segment <= 2*L_target + (n-k)*(n-1)",
        operator_intermediate_projection_inserted=false,
        full_local_L2_diagonalization_still_used=true,
        unique_shared_parts=representative_parts,
        retained_unique_multiplet_array_bytes=sum(_multiplet_payload(spaces[p]) for p in representative_parts),
        parts=diagnostics)
    return (;n,q1,q2,parity,spaces,ident_seg,target_L=L,pruning)
end

"""Prune existing v2 segment spaces without changing their basis coordinates.

Useful for exact legacy/action comparisons: each retained column is copied from
the input, rather than diagonalizing a degenerate L2 eigenspace a second time.
"""
function prune_existing_segments(segments;L::Int=0)
    L>=0 || throw(ArgumentError("target L must be nonnegative"))
    n,q1,q2,parity=segments.n,segments.q1,segments.q2,segments.parity
    spaces=SegSpace{Float64}[];diagnostics=Any[]
    for p in 1:3
        if p==2 && segments.spaces[2]===segments.spaces[1]
            push!(spaces,spaces[1]);push!(diagnostics,(shared_with_part=1,))
            continue
        end
        required=p==3 ? mod(n-q1-q2,2) : nothing
        pruned,report=_prune_segment(segments.spaces[p],n,L;required_Ne_parity=required)
        push!(spaces,pruned);push!(diagnostics,report)
    end
    return _package(n,L,q1,q2,parity,spaces,copy(segments.ident_seg),diagnostics,"existing_v2_spaces")
end

# A separate helper scope lets the old full eigenvector array become unreachable
# before an optional collection and construction of the next independent segment.
function _build_one(n,L,part,sec,num_th)
    raw=BuildSegSpace(2n,sec,Baseline.segment_qns(n,part),GetLzLpTerms(n,2),
                     zero(Terms),[0.0],Baseline.MODUL;eltype=Float64,num_th,disp_std=false)
    return _prune_segment(raw,n,L)
end

"""Construct v2-compatible segments for one exact target (L,Q1,Q2,Pv).

C particle-number parity is filtered BEFORE local diagonalization. The orbital
bound is applied AFTER each full local diagonalization, before any segment
operators are generated. This reduces retained columns and operator projection
sizes, but does not remove the full-parent local diagonalization bottleneck.
"""
function build_pruned_segments(n::Int;L::Int=0,q1::Int=0,q2::Int=0,
                               parity::Int=0,num_th::Int=1,collect_after_segment::Bool=true)
    n>=3 || throw(ArgumentError("Norb>=3 required"))
    L>=0 || throw(ArgumentError("target L must be nonnegative"))
    parity in (0,1) || throw(ArgumentError("parity must be Nv modulo2"))
    num_th>=1 || throw(ArgumentError("num_th>=1 required"))
    spaces=SegSpace{Float64}[];diagnostics=Any[]
    ident_seg=q1==q2==0 ? [1,1,2] : [1,2,3]
    for part in 1:3
        if part==2 && ident_seg[2]==ident_seg[1]
            push!(spaces,spaces[1]);push!(diagnostics,(shared_with_part=1,))
            continue
        end
        original_sec=Baseline.segment_sectors(n,part,q1,q2,parity)
        keep=part==3 ? findall(k->mod(k,2)==mod(n-q1-q2,2),vec(original_sec[1,:])) : collect(axes(original_sec,2))
        isempty(keep) && throw(ArgumentError("no reachable particle-number sectors"))
        sec=original_sec[:,keep]
        pruned,report=_build_one(n,L,part,sec,num_th)
        report=merge(report,(particle_sectors_before_construction_filter=size(original_sec,2),
              removed_Ne_before_construction=collect(original_sec[1,setdiff(axes(original_sec,2),keep)])))
        push!(spaces,pruned);push!(diagnostics,report)
        collect_after_segment && GC.gc()
    end
    return _package(n,L,q1,q2,parity,spaces,ident_seg,diagnostics,"C_parity_filtered_before_construction")
end

function build_pruned_space(segments,L::Int=segments.target_L)
    L==segments.target_L || throw(ArgumentError("segments were pruned for L=$(segments.target_L), not L=$L"))
    return BuildCompSpace(segments.spaces,Int64[segments.n,0,segments.q1,segments.q2,segments.parity],2L;disp_std=false)
end

end # module

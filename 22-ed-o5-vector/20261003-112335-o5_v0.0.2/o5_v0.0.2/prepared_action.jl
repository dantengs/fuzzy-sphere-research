module O5PreparedAction

using FuzzifiED.SO3lver
using LinearAlgebra

export PreparedAction, prepare_action, action_stats

struct TensorTask{T}
    destination::UnitRange{Int}
    source::UnitRange{Int}
    coefficient::T
    factors::UInt8
    a::Matrix{T}
    b::Matrix{T}
    c::Matrix{T}
end

"""Prepared, serial tensor action sharing the original reduced matrices.

No complete Hamiltonian or Kronecker block is materialized. Preparation resolves
the original connectivity, angular lookup and 9j factors once. Exactly scalar
1x1 segment factors are folded into the coefficient; scalar-to-scalar tasks may
be coalesced. Matrix factors remain references to the source operator, so they
must not subsequently be modified. Internal scratch makes a single action NOT
safe for concurrent/reentrant calls. Use one prepared action per concurrent call.
"""
struct PreparedAction{T}
    destination_dimension::Int
    source_dimension::Int
    tasks::Vector{TensorTask{T}}
    scalar_destination::Vector{Int}
    scalar_source::Vector{Int}
    scalar_coefficient::Vector{T}
    work1::Vector{T}
    work2::Vector{T}
    work3::Vector{T}
    original_task_count::Int
    original_scalar_count::Int
    coalesced_scalars::Bool
    recoupling_cutoff::Float64
end

Base.size(a::PreparedAction)=(a.destination_dimension,a.source_dimension)
Base.size(a::PreparedAction,d::Integer)=d==1 ? a.destination_dimension : d==2 ? a.source_dimension : 1
Base.eltype(::PreparedAction{T}) where T=T

function prepare_action(op::CompOperator{T};coalesce_scalars::Bool=true) where T
    op.cpspd.np==op.cpspf.np==3 || throw(ArgumentError("prepared action requires exactly three segments"))
    tasks=TensorTask{T}[]
    scalar_i=Int[];scalar_j=Int[];scalar_v=T[]
    scalar_sum=Dict{Tuple{Int,Int},T}()
    empty=zeros(T,0,0)
    max1=max2=max3=0
    original_count=scalar_count=0
    cutoff=sqrt(eps(Float64)) # identical to the frozen vendor matvec
    for (jsec,d,e) in op.wklist
        isec=op.rowid[d][e]
        idseci=view(op.cpspf.idsec,:,isec)
        idsecj=view(op.cpspd.idsec,:,jsec)
        idel=view(op.idel[d],:,e)
        for jch in eachindex(op.cpspd.chs[jsec])
            jrange=op.cpspd.ptr_st[jsec][jch]:op.cpspd.ptr_st[jsec][jch+1]-1
            isempty(jrange) && continue
            jl=ntuple(p->op.cpspd.sgsp[p].l_lookup[idsecj[p]][op.cpspd.chs[jsec][jch][1,p]],3)
            for ich in eachindex(op.cpspf.chs[isec])
                f9=op.mat9j[d][e][ich,jch]
                abs(f9)<cutoff && continue
                irange=op.cpspf.ptr_st[isec][ich]:op.cpspf.ptr_st[isec][ich+1]-1
                isempty(irange) && continue
                coefficient=op.coeff[d]*f9
                coefficient==0 && continue
                il=ntuple(p->op.cpspf.sgsp[p].l_lookup[idseci[p]][op.cpspf.chs[isec][ich][1,p]],3)
                matrices=ntuple(p->op.sgop[p,d].elmat[idel[p]][il[p],jl[p]],3)
                prod(size(a,1) for a in matrices)==length(irange) || error("destination tensor dimensions mismatch")
                prod(size(a,2) for a in matrices)==length(jrange) || error("source tensor dimensions mismatch")
                any(a->all(iszero,a),matrices) && continue
                original_count+=1
                nontrivial=Matrix{T}[]
                for a in matrices
                    if size(a)==(1,1)
                        coefficient*=a[1,1]
                    else
                        push!(nontrivial,a)
                    end
                end
                coefficient==0 && continue
                count=length(nontrivial)
                if count==0
                    scalar_count+=1
                    i,j=first(irange),first(jrange)
                    if coalesce_scalars
                        key=(i,j);scalar_sum[key]=get(scalar_sum,key,zero(T))+coefficient
                    else
                        push!(scalar_i,i);push!(scalar_j,j);push!(scalar_v,coefficient)
                    end
                    continue
                end
                a=nontrivial[1];b=count>=2 ? nontrivial[2] : empty;c=count==3 ? nontrivial[3] : empty
                push!(tasks,TensorTask{T}(irange,jrange,coefficient,UInt8(count),a,b,c))
                max3=max(max3,length(irange))
                if count==2
                    max1=max(max1,size(b,1)*size(a,2))
                elseif count==3
                    max1=max(max1,size(c,1)*size(b,2)*size(a,2))
                    max2=max(max2,size(c,1)*size(b,1)*size(a,2))
                end
            end
        end
    end
    if coalesce_scalars
        for ((i,j),value) in sort!(collect(scalar_sum);by=first)
            value==0 && continue
            push!(scalar_i,i);push!(scalar_j,j);push!(scalar_v,value)
        end
    end
    return PreparedAction{T}(op.cpspf.dim,op.cpspd.dim,tasks,scalar_i,scalar_j,scalar_v,
                             Vector{T}(undef,max1),Vector{T}(undef,max2),Vector{T}(undef,max3),
                             original_count,scalar_count,coalesce_scalars,cutoff)
end

@inline function apply_tensor!(y,task::TensorTask{T},x,w1,w2,w3) where T
    source=view(x,task.source)
    result=view(w3,1:length(task.destination))
    if task.factors==1
        mul!(result,task.a,source)
    elseif task.factors==2
        m1,n1=size(task.a);m2,n2=size(task.b)
        xmat=reshape(source,n2,n1)
        intermediate=reshape(view(w1,1:m2*n1),m2,n1)
        mul!(intermediate,task.b,xmat)
        mul!(reshape(result,m2,m1),intermediate,transpose(task.a))
    else
        m1,n1=size(task.a);m2,n2=size(task.b);m3,n3=size(task.c)
        firststage=reshape(view(w1,1:m3*n2*n1),m3,n2*n1)
        mul!(firststage,task.c,reshape(source,n3,n2*n1))
        secondstage=reshape(view(w2,1:m3*m2*n1),m3,m2,n1)
        for col in 1:n1
            sourceplane=view(firststage,:,(col-1)*n2+1:col*n2)
            destinationplane=view(secondstage,:,:,col)
            mul!(destinationplane,sourceplane,transpose(task.b))
        end
        mul!(reshape(result,m3*m2,m1),reshape(secondstage,m3*m2,n1),transpose(task.a))
    end
    offset=first(task.destination)-1
    @inbounds for k in eachindex(result)
        y[offset+k]+=task.coefficient*result[k]
    end
    return nothing
end

function LinearAlgebra.mul!(y::AbstractVector{T},action::PreparedAction{T},x::AbstractVector{T}) where T
    length(x)==action.source_dimension || throw(DimensionMismatch("source vector dimension"))
    length(y)==action.destination_dimension || throw(DimensionMismatch("destination vector dimension"))
    Base.mightalias(x,y) && throw(ArgumentError("prepared mul! requires disjoint input/output"))
    fill!(y,zero(T))
    @inbounds for k in eachindex(action.scalar_coefficient)
        y[action.scalar_destination[k]]+=action.scalar_coefficient[k]*x[action.scalar_source[k]]
    end
    for task in action.tasks
        apply_tensor!(y,task,x,action.work1,action.work2,action.work3)
    end
    return y
end

function Base.:*(action::PreparedAction{T},x::AbstractVector{T}) where T
    y=Vector{T}(undef,action.destination_dimension)
    return mul!(y,action,x)
end
(action::PreparedAction)(x::AbstractVector)=action*x

function action_stats(action::PreparedAction;original=nothing)
    counts=[count(t->t.factors==i,action.tasks) for i in 1:3]
    result=Dict{String,Any}(
        "mode"=>"prepared_serial_tensor_action",
        "source_dimension"=>action.source_dimension,"destination_dimension"=>action.destination_dimension,
        "original_nonzero_tasks"=>action.original_task_count,
        "original_scalar_tasks"=>action.original_scalar_count,
        "retained_scalar_entries"=>length(action.scalar_coefficient),
        "tensor_tasks_by_factor_count"=>counts,
        "coalesced_scalars"=>action.coalesced_scalars,
        "scratch_payload_bytes"=>sizeof(action.work1)+sizeof(action.work2)+sizeof(action.work3),
        "action_reachable_summarysize_bytes"=>Base.summarysize(action),
        "source_matrix_blocks_shared"=>true,"full_H_materialized"=>false,
        "reentrant"=>false,"recoupling_cutoff_matches_vendor"=>action.recoupling_cutoff)
    if original!==nothing
        source_bytes=Base.summarysize(original)
        joint_bytes=Base.summarysize((original,action))
        result["original_operator_summarysize_bytes"]=source_bytes
        result["joint_operator_action_summarysize_bytes"]=joint_bytes
        result["incremental_joint_summarysize_bytes"]=joint_bytes-source_bytes
    end
    return result
end

end # module

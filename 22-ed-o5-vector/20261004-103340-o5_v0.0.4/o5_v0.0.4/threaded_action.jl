module O5ThreadedAction
using LinearAlgebra
using ..O5PreparedAction
export ThreadedAction, thread_action

"""Prepared tensor action with disjoint destination ranges owned by workers.
Each worker has small private tensor scratch, never a full private output vector.
A single instance is not reentrant. Segment matrices are shared read-only.
"""
struct ThreadedAction{T}
    prepared::PreparedAction{T}
    groups::Vector{UnitRange{Int}}
    scratch::Vector{NTuple{3,Vector{T}}}
end

function thread_action(action::PreparedAction{T};workers::Int=Threads.nthreads()) where T
    1<=workers<=Threads.nthreads() || error("invalid worker count")
    BLAS.get_num_threads()==1 || error("set BLAS threads to1 before creating the threaded action")
    # Stable sorting preserves the order of summands for each output coordinate.
    sort!(action.tasks;by=t->(first(t.destination),last(t.destination)),alg=MergeSort)
    groups=UnitRange{Int}[];firsttask=1;previous_end=0
    while firsttask<=length(action.tasks)
        destination=action.tasks[firsttask].destination
        first(destination)>previous_end || error("overlapping destination groups")
        lasttask=firsttask
        while lasttask<length(action.tasks) && action.tasks[lasttask+1].destination==destination
            lasttask+=1
        end
        push!(groups,firsttask:lasttask)
        previous_end=last(destination);firsttask=lasttask+1
    end
    scratch=[(similar(action.work1),similar(action.work2),similar(action.work3)) for _ in 1:workers]
    ThreadedAction(action,groups,scratch)
end
Base.size(action::ThreadedAction)=size(action.prepared)
Base.size(action::ThreadedAction,k::Int)=size(action.prepared,k)
Base.eltype(::ThreadedAction{T}) where T=T

function LinearAlgebra.mul!(y::AbstractVector{T},action::ThreadedAction{T},x::AbstractVector{T}) where T
    a=action.prepared
    length(x)==a.source_dimension && length(y)==a.destination_dimension || throw(DimensionMismatch())
    Base.mightalias(y,x) && error("input and output must be disjoint")
    fill!(y,zero(T))
    @inbounds for i in eachindex(a.scalar_coefficient)
        y[a.scalar_destination[i]]+=a.scalar_coefficient[i]*x[a.scalar_source[i]]
    end
    next=Threads.Atomic{Int}(0)
    @sync for worker in eachindex(action.scratch)
        Threads.@spawn begin
            w1,w2,w3=action.scratch[worker]
            while true
                group=Threads.atomic_add!(next,1)+1
                group>length(action.groups) && break
                for index in action.groups[group]
                    O5PreparedAction.apply_tensor!(y,a.tasks[index],x,w1,w2,w3)
                end
            end
        end
    end
    y
end
function Base.:*(action::ThreadedAction{T},x::AbstractVector{T}) where T
    mul!(Vector{T}(undef,size(action,1)),action,x)
end
(action::ThreadedAction)(x::AbstractVector)=action*x
end

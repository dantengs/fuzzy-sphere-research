"""Continuously replenish a bounded queue; f owns its mutable action/solver workspace.

Results retain input order. With onerror=:return, unrelated successes survive a
failed calculation and the failed slot contains its exception.
"""
function bounded_map(f, jobs; workers=Threads.nthreads(), onerror=:throw)
    items = collect(jobs)
    isempty(items) && return Any[]
    workers >= 1 || throw(ArgumentError("workers must be positive"))
    queue = Channel{Int}(length(items))
    foreach(i -> put!(queue,i), eachindex(items))
    close(queue)
    results = Vector{Any}(undef,length(items))
    @sync for _ in 1:min(workers,length(items))
        Threads.@spawn for i in queue
            results[i] = try
                f(items[i])
            catch err
                err
            end
        end
    end
    if onerror == :throw
        failed = findfirst(x -> x isa Exception,results)
        isnothing(failed) || throw(results[failed])
    end
    results
end

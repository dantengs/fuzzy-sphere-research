using FuzzySphereCore.AngularMomentum: phase, triangle, logfact, wigner3j, cg, sixj, scalar_coef

import FuzzySphereCore.AngularMomentum
# Repeated occupations reuse identical recoupling coefficients. The cache belongs
# to one assembly call and is released when that call returns, never to a Tower.
with_recoupling_cache(f)=task_local_storage(f,:dqcp_assembly_ninej,Dict{NTuple{9,Int},Float64}())
function ninej(args::Vararg{Int,9})
    cache=get(task_local_storage(),:dqcp_assembly_ninej,nothing)
    cache===nothing && return AngularMomentum.ninej(args...)
    get!(cache,args) do
        AngularMomentum.ninej(args...)
    end
end

function assembly_chunks(f,n;parallel=true)
    count=parallel ? min(16,Threads.nthreads(),max(1,n)) : 1
    if count==1
        serial=()->foreach(f,1:n)
        haskey(task_local_storage(),:dqcp_assembly_ninej) ? serial() : with_recoupling_cache(serial)
    else
        @sync for w in 1:count
            Threads.@spawn with_recoupling_cache() do
                for i in (fld((w-1)*n,count)+1):fld(w*n,count);f(i);end
            end
        end
    end
    nothing
end
assembly_blocks()=(dicts=ntuple(_->Dict{Any,Matrix{Float64}}(),32),locks=ntuple(_->ReentrantLock(),32))
function assembly_block!(f::F,cache,key) where {F}
    shard=Int(mod(hash(key),UInt(32)))+1
    dictionary=cache.dicts[shard];mutex=cache.locks[shard]
    lock(() -> get!(f,dictionary,key),mutex)
end

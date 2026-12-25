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

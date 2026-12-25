# Same independent physical jobs, fixed waves versus continuously replenished queue.
include(joinpath(@__DIR__,"..","scripts","load.jl"))
using FuzzySphereCore, SO5DQCP, LinearAlgebra, Statistics, TOML
BLAS.set_num_threads(1)
workers=min(4,Threads.nthreads())
families=Dict(N=>affine_family(build_sector(N);compact=true) for N in (6,8))
# Unequal sector dimensions make completion times differ without artificial sleeps.
jobs=[(N=N,V0=V0) for V0 in (-1.02,-.915,-.81) for N in (8,6,6,6)]
solve_job(j)=lowest_states(at(families[j.N],j.V0);nev=3,tol=1e-8)
function waves(jobs)
    results=Any[]
    for start in 1:workers:length(jobs)
        tasks=[Threads.@spawn solve_job(jobs[i]) for i in start:min(start+workers-1,length(jobs))]
        append!(results,fetch.(tasks))
    end
    results
end
dynamic(jobs)=bounded_map(solve_job,jobs;workers)
# Compile both paths before the repeated comparison.
warm=dynamic(jobs)
wave_times=Float64[]; pool_times=Float64[]; errors=Float64[]
for trial in 1:3
    # Alternate execution order to reduce systematic warm-cache/order effects.
    if isodd(trial)
        tw=@elapsed rw=waves(jobs)
        tp=@elapsed rp=dynamic(jobs)
    else
        tp=@elapsed rp=dynamic(jobs)
        tw=@elapsed rw=waves(jobs)
    end
    push!(wave_times,tw);push!(pool_times,tp)
    push!(errors,maximum(maximum(abs.(a.E-b.E)) for (a,b) in zip(rw,rp)))
end
report=Dict("workers"=>workers,"blas_threads"=>1,"jobs"=>length(jobs),
    "wave_seconds"=>wave_times,"pool_seconds"=>pool_times,
    "median_speedup"=>median(wave_times)/median(pool_times),
    "energy_differences"=>errors,"maximum_residual"=>maximum(maximum(s.residuals) for s in warm),
    "scope"=>"local CPU, DQCP N6/N8 mixed independent sectors/parameters; prepared bases excluded equally")
mkpath(joinpath(@__DIR__,"..","results"))
open(joinpath(@__DIR__,"..","results","task_pool.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println(report)

using LinearAlgebra, Profile, TOML
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function profile_assembly(N,out)
    mkpath(out);stats=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads(),"scope"=>"First-call phase profile including compilation; timings include profiler overhead")
    function phase(f,name)
        Profile.clear();println((phase=name,event="start"));flush(stdout)
        t=@timed Profile.@profile f()
        stats[name]=Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime)
        open(joinpath(out,name*"_profile.txt"),"w") do io
            Profile.print(io;format=:flat,sortedby=:count,mincount=5)
        end
        open(joinpath(out,"phases.toml"),"w") do io;TOML.print(io,stats;sorted=true);end
        println((phase=name,event="complete",seconds=t.time,allocated=t.bytes));flush(stdout)
        t.value
    end
    s=phase(()->SO5DQCP.build_sector(N),"hamiltonian_sector")
    U=phase(()->SO5DQCP.compact_isometry(s),"compact_isometry")
    family=phase(()->SO5DQCP.affine_family(s;compact=true,isometry=U,parallel=true),"affine_family")
    C=phase(()->SO5DQCP.so5_casimir(s;parallel=true),"full_casimir")
    stats["dimensions"]=Dict("full"=>s.dim,"compact"=>size(U,2))
    stats["retained_graph_bytes"]=Base.summarysize((s,U,family,C))
    open(joinpath(out,"phases.toml"),"w") do io;TOML.print(io,stats;sorted=true);end
end
profile_assembly(parse(Int,ARGS[1]),ARGS[2])

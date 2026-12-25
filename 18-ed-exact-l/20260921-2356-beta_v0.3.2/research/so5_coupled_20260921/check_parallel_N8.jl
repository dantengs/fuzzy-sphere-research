include(joinpath(@__DIR__,"proof.jl"))
include(joinpath(@__DIR__,"parallel_helpers.jl"))
N=8;A=pairmultiplet(N,3);B=pairmultiplet(N,1)
serial=couple(A,3,B,1,4);parallel=couple_parallel(A,3,B,1,4)
err=maximum(abs(get(serial[M],s,0.)-get(parallel[M],s,0.)) for M in -4:4 for s in union(keys(serial[M]),keys(parallel[M])))
@assert err<1e-13
x=serial[2];forward=Dict{Int,Float64}()
for (s,v) in x,m in 0:6,f in 0:3
    t,sign=fermions(s,((true,4(m+1)+f),(false,4m+f)))
    sign==0 || (forward[t]=get(forward,t,0.)+sign*sqrt((7-m)*(m+1))*v)
end
gather=Dict{Int,Float64}()
for t in keys(forward)
    value=0.
    for m in 0:6,f in 0:3
        s,sign=fermions(t,((true,4m+f),(false,4(m+1)+f)))
        sign==0 || (value+=sign*sqrt((7-m)*(m+1))*get(x,s,0.))
    end
    gather[t]=value
end
raising_error=maximum(abs(forward[t]-gather[t]) for t in keys(forward))
@assert raising_error<2e-8
record=Dict("N"=>8,"scope"=>"N8 single-particle shell, four-particle coupled-component implementation check; not half-filling spectrum", "threads"=>Threads.nthreads(),"coupled_component_error"=>err,"raising_gather_error"=>raising_error)
open(ARGS[1],"w") do io;TOML.print(io,record);end
println(record)

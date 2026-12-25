using LinearAlgebra, Random, TOML, Statistics
pushfirst!(LOAD_PATH,joinpath(ARGS[1],"packages"));pushfirst!(LOAD_PATH,joinpath(ARGS[1],"models"))
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function check(out)
    mkpath(out);s=SO5DQCP.build_sector(8);U=SO5DQCP.compact_isometry(s)
    r=Dict{String,Any}("N"=>8,"threads"=>Threads.nthreads(),"source"=>ARGS[1])
    for parallel in (false,true)
        A=SO5DQCP.hamiltonian(s,-0.8904;compact=true,isometry=U,parallel)
        x=randn(MersenneTwister(8),size(A,1));x/=norm(x);y=similar(x)
        X=complex.(hcat(x,x),hcat(x,-x));Y=similar(X)
        mul!(y,A,x);apply!(Y,A,X)
        prefix=parallel ? "parallel_" : "serial_"
        r[prefix*"mul_allocated"]=minimum(@allocated(mul!(y,A,x)) for _ in 1:3)
        r[prefix*"apply_complex_allocated"]=minimum(@allocated(apply!(Y,A,X)) for _ in 1:3)
        r[prefix*"mul_median_seconds"]=median([@elapsed(mul!(y,A,x)) for _ in 1:7])
        r[prefix*"norm_Hx"]=norm(y)
        r[prefix*"retained_bytes"]=Base.summarysize(A)
    end
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
end
check(ARGS[2])

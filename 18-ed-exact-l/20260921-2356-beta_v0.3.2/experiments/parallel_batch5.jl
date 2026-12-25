using LinearAlgebra,Random,Statistics,Serialization,TOML,Test
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function run(N,out)
    mkpath(out);s=SO5DQCP.build_sector(N);H=SO5DQCP.hamiltonian(s,-.8904;parallel=true)
    x=randn(MersenneTwister(99),s.dim);reference=H*x
    samples=zeros(length(H.contractions),5)
    SO5DQCP.gather!(H,x)
    for repeat in 1:5
        Threads.@threads :dynamic for b in eachindex(H.contractions)
            started=time_ns()
            for ti in H.contractions[b];SO5DQCP.contract_tile!(H,H.tiles[ti]);end
            samples[b,repeat]=(time_ns()-started)*1e-9
        end
    end
    y=similar(x);SO5DQCP.scatter_layout!(y,s,H.outputs)
    @test y==reference
    medians=[median(view(samples,i,:)) for i in axes(samples,1)]
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),"full_physics_executed"=>false,
      "P10"=>Dict("action_exact"=>true,"tiles"=>length(H.tiles),"bins"=>length(H.contractions),
        "bin_median_seconds"=>medians,"maximum_over_mean"=>maximum(medians)/mean(medians),
        "decision"=>"Retain current cost bins pending repeat target measurements; timings include OS/GC scheduling noise"))
    open(io->TOML.print(io,r;sorted=true),joinpath(out,"batch5.toml"),"w")
    println("BATCH5_KERNEL_COMPLETE")
end
run(parse(Int,ARGS[1]),ARGS[2])

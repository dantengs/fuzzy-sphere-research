include(joinpath(@__DIR__,"..","scripts","load.jl"))
using FuzzySphereCore, SO5DQCP, LinearAlgebra, Random, Statistics, TOML, Dates
BLAS.set_num_threads(1)
function measure(A,x;repeats=7)
    y=similar(x); mul!(y,A,x)
    bytes=@allocated mul!(y,A,x)
    times=[@elapsed(mul!(y,A,x)) for _ in 1:repeats]
    (median_seconds=median(times),min_seconds=minimum(times),bytes=bytes)
end
Ns=isempty(ARGS) ? [4,6] : parse.(Int,ARGS)
if haskey(ENV,"DQCP_DONOR_DIR")
    include(joinpath(ENV["DQCP_DONOR_DIR"],"FourTowerCD8.jl"))
end
reports=Dict{String,Any}[]
for N in Ns
    buildtime=@elapsed s=build_sector(N)
    isotime=@elapsed U=compact_isometry(s)
    N==9 && @assert U.compact_dimension==14238
    H=hamiltonian(s,-0.915;compact=true,isometry=U)
    P=hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
    x=randn(MersenneTwister(N),size(H,1)); x/=norm(x)
    serial=measure(H,x); parallel=measure(P,x)
    y=H*x; full_y=copy(H.output); iso_error=abs(norm(H.input)-norm(x)); H*y
    leakage=norm(H.input-full_y)/max(norm(full_y),1)
    @assert leakage<1e-10
    println((N=N,full=s.dim,compact=size(H,1),build_seconds=buildtime,isometry_seconds=isotime,
      serial=serial,parallel=parallel,threads=Threads.nthreads(),action_workspace_bytes=Base.summarysize(H),
      parallel_error=norm(H*x-P*x)))
    row=Dict{String,Any}("N"=>N,"full_dimension"=>s.dim,"compact_dimension"=>size(H,1),"build_seconds"=>buildtime,"isometry_seconds"=>isotime,"serial_seconds"=>serial.median_seconds,"parallel_seconds"=>parallel.median_seconds,"serial_bytes"=>serial.bytes,"parallel_bytes"=>parallel.bytes,"threads"=>Threads.nthreads(),"parallel_error"=>norm(H*x-P*x),"retained_bytes"=>Base.summarysize(H),"isometry_error"=>iso_error,"leakage"=>leakage)
    if haskey(ENV,"DQCP_DONOR_DIR")
        D=FourTowerCD8.FourTowerDQCP
        old=D.build_block_lazy_sector(N)
        oldU=FourTowerCD8.orbit_isometry(FourTowerCD8.compact_projector(FourTowerCD8.build_cd8(old.transition_sector)))
        oldH=FourTowerCD8.CompactOperator(D.BlockLazyOperator(old,:H),oldU)
        # Legacy compact action exposes only *, and includes output allocation.
        oldH*x
        bytes=@allocated oldH*x
        times=[@elapsed(oldH*x) for _ in 1:7]
        merge!(row,Dict("donor_seconds"=>median(times),"donor_bytes"=>bytes,"donor_action_error"=>norm(H*x-oldH*x)))
        println((N=N,donor_seconds=median(times),donor_bytes=bytes,
          compact_action_error=norm(H*x-oldH*x)))
    end
    push!(reports,row)
end
open(joinpath(@__DIR__,"dqcp_action_results.toml"),"w") do io
    TOML.print(io,Dict("created"=>string(now()),"blas_threads"=>1,"julia_version"=>string(VERSION),"trials"=>7,"metric"=>"median warmed single action wall time; donor * includes output allocation", "measurements"=>reports))
end




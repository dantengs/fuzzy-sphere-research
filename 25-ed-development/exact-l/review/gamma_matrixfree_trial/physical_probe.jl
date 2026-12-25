# Small physical integration test. Not a single SO5 irrep backend.
using FuzzifiED, LinearAlgebra, Random, TOML
include("callback_arpack.jl")
include("../../beta_v0.3.3/research/so5_local_exactl_20260921/basis.jl")
include("../../beta_v0.3.3/research/so5_local_exactl_20260921/action.jl")
using .LocalExactL, .LocalFactorActions
BLAS.set_num_threads(1)
function main()
    prep=@elapsed begin
        source=LocalExactL.D.build_sector(4;two_L=0)
        basis=build_local_basis(source;C=nothing,X=nothing)
        H=LocalFactorAction(basis,-0.8904;parallel=false)
    end
    n=size(H,1);nev=min(3,n-2);ncv=min(n,20)
    rng=MersenneTwister(20260922);v0=randn(rng,n)
    action! = (y,x)->mul!(y,H,x)
    seconds=@elapsed r=CallbackARPACK.solve(action!,n,nev;ncv,tol=1e-11,v0)
    # Fresh applications of the factor action, outside the ARPACK workspace.
    residuals=[norm(H*r.vectors[:,i]-r.values[i]*r.vectors[:,i]) for i in 1:nev]
    ortho=norm(r.vectors'*r.vectors-I)
    x=randn(rng,n);y=randn(rng,n)
    symerr=abs(dot(x,H*y)-dot(H*x,y))/(norm(x)*norm(y))
    passed=maximum(residuals)<1e-8 && ortho<1e-8 && symerr<1e-10
    report=Dict("status"=>passed ? "PASS_PHYSICAL_ACTION_INTEGRATION_ONLY" : "FAIL",
      "scope"=>"N4 L0 SO4-singlet block containing multiple SO5 irreps; no single-R or complete-spectrum acceptance",
      "N"=>4,"L"=>0,"g"=>-0.8904,"dimension"=>n,"nev"=>nev,"ncv"=>ncv,
      "eigenvalues"=>r.values,"residuals"=>residuals,"orthogonality_error"=>ortho,
      "bilinear_symmetry_error"=>symerr,"matvecs"=>r.matvecs,"iterations"=>r.iterations,
      "prepare_seconds_including_compilation"=>prep,"solve_seconds_including_compilation"=>seconds,
      "action_metrics"=>action_metrics(H),"arpack_library"=>string(CallbackARPACK.libarpack),
      "performance_comparison"=>"not measured; compilation included; not an N8/N10 benchmark")
    open(joinpath(@__DIR__,"physical_result.toml"),"w") do io;TOML.print(io,report);end
    println(report)
    passed || error("physical callback integration failed")
end
main()

using FuzzifiED, LinearAlgebra, Random, TOML, SHA
include("callback_arpack.jl")
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=1
BLAS.set_num_threads(1)
function lap!(y,x)
    for i in eachindex(x)
        y[i]=2x[i]-(i>1 ? x[i-1] : 0.0)-(i<length(x) ? x[i+1] : 0.0)
    end
    y
end
function main()
    n=64; nev=4; ncv=24; tol=1e-11
    seed=randn(MersenneTwister(20260922),n)
    r=CallbackARPACK.solve(lap!,n,nev;ncv,tol,v0=seed)
    analytic=[2-2cos(k*pi/(n+1)) for k in 1:nev]
    cp=Int64[1]; ri=Int64[]; ev=Float64[]
    for j in 1:n
        push!(ri,j);push!(ev,2.0)
        if j<n;push!(ri,j+1);push!(ev,-1.0);end
        push!(cp,length(ev)+1)
    end
    # Sparse reference ONLY: not used by callback solve.
    ref=OpMat{Float64}(Int64(n),Int64(n),Int64(1),Int64(length(ev)),cp,ri,ev)
    e,v=GetEigensystem(ref,nev;ncv,tol,initvec=copy(seed),num_th=1,disp_std=false)
    p=sortperm(e);e=e[p];v=v[:,p]
    residual=[norm(ref*r.vectors[:,i]-r.values[i]*r.vectors[:,i]) for i in 1:nev]
    err=maximum(abs.(r.values-analytic)); delta=maximum(abs.(r.values-e))
    overlap=minimum(svdvals(v'*r.vectors))
    passed=err<1e-9 && delta<1e-9 && maximum(residual)<1e-9 && overlap>1-1e-8
    report=Dict("status"=>passed ? "PASS_INTERFACE_ONLY" : "FAIL",
        "scope"=>"Analytic Laplacian; no SO5 physics or target-space backend claim",
        "dimension"=>n,"nev"=>nev,"ncv"=>ncv,"tolerance"=>tol,
        "callback_matrix_assembled"=>false,"arpack_library"=>string(CallbackARPACK.libarpack),
        "FuzzifiED_version"=>string(pkgversion(FuzzifiED)),"eigenvalues"=>r.values,
        "analytic_max_error"=>err,"old_interface_max_difference"=>delta,
        "independent_sparse_residuals"=>residual,"subspace_min_singular_value"=>overlap,
        "matvecs"=>r.matvecs,"iterations"=>r.iterations,"nconv"=>r.nconv)
    open(joinpath(@__DIR__,"interface_result.toml"),"w") do io; TOML.print(io,report); end
    println(report)
    passed || error("callback interface failed")
end
main()

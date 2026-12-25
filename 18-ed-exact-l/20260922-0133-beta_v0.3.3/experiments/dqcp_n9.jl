# One N9 low-spectrum solve: no donor code or serialized model dependency.
include(joinpath(@__DIR__,"..","scripts","load.jl"))
using LinearAlgebra, Random, TOML, Dates, FuzzySphereCore, SO5DQCP

function main()
    BLAS.set_num_threads(1)
    start=time(); N=9; V0=-0.915
    println("Building N9 L=0, q1=q2=0 sector"); flush(stdout)
    build_seconds=@elapsed sector=build_sector(N)
    isometry_seconds=@elapsed U=compact_isometry(sector)
    @assert sector.dim==213944 && U.compact_dimension==14238
    action_seconds=@elapsed H=hamiltonian(sector,V0;compact=true,isometry=U,parallel=true)
    println((stage="solve",dimension=size(H,1),build_seconds=build_seconds,isometry_seconds=isometry_seconds)); flush(stdout)
    solve_seconds=@elapsed states=lowest_states(H;nev=3,tol=1e-8,atol=1e-7,
      method=:iterative,maxspace=96,maxiter=500,rng=MersenneTwister(42))
    # Frozen e55410c exact_l_backend/CD8_STATUS.md, independently corroborated by
    # rbm/results/exact_l_n9_compact_ec/summary.toml and query.csv.
    donor=[12.48294773182338,14.903393854580436,17.220290692214462]
    error=maximum(abs,states.E-donor)
    report=Dict("model"=>"four-flavour DQCP; Ne=2N; Hden+V0 Hpair", "N"=>N,"Ne"=>18,
      "V0"=>V0,"two_L"=>0,"q1"=>0,"q2"=>0,"discrete_sector"=>"C+ W+++",
      "full_dimension"=>sector.dim,"compact_dimension"=>size(H,1),"energies"=>states.E,
      "relative_residuals"=>states.residuals,"absolute_residuals"=>states.info.absolute_residuals,
      "iterations"=>states.info.iterations,"matvecs"=>states.info.matvecs,
      "solver"=>string(states.info.method),"maxspace"=>96,"blocksize"=>5,"tol"=>1e-8,"atol"=>1e-7,
      "multiplicity_evidence"=>string(states.info.multiplicity_evidence),
      "complete_spectrum"=>states.info.complete,"donor_energies"=>donor,
      "donor_max_energy_difference"=>error,"donor_commit"=>"e55410c",
      "donor_source"=>"optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/CD8_STATUS.md",
      "build_seconds"=>build_seconds,"isometry_seconds"=>isometry_seconds,
      "action_setup_seconds"=>action_seconds,"solve_seconds"=>solve_seconds,
      "total_seconds"=>time()-start,"julia_threads"=>Threads.nthreads(),"blas_threads"=>1,
      "julia_version"=>string(VERSION),"created"=>string(now()),
      "limitations"=>"Lowest three block Ritz states agree with independent donor; no full-sector completeness or SO(5) Casimir labelling claim.")
    mkpath(joinpath(@__DIR__,"..","results"))
    path=joinpath(@__DIR__,"..","results","dqcp_n9.toml")
    temporary=path*".tmp"
    open(io->TOML.print(io,report),temporary,"w")
    mv(temporary,path;force=true)
    @assert error<1e-7
    @assert maximum(states.residuals)<=1e-8
    @assert maximum(states.info.absolute_residuals)<=1e-7
    println((energies=states.E,residuals=states.residuals,absolute=states.info.absolute_residuals,
      donor_error=error,solve_seconds=solve_seconds,matvecs=states.info.matvecs,report=path))
end
main()


using Serialization, FuzzySphereCore, SparseArrays, LinearAlgebra, Random, TOML, Dates

# Fixed two-dimensional coverage chosen before this run. No validation point is
# a snapshot. The first four points are prior repair diagnostics; the last two
# are new verification points, not used in selecting the coverage geometry.
function main()
    BLAS.set_num_threads(1)
    root=normpath(joinpath(@__DIR__,".."))
    input=joinpath(root,"results","n8_o5_pilot","arrays.jls")
    p=deserialize(input)
    family=AffineFamily((p.density,p.gradient,p.field),t->(1.,-t.U1,t.h1))
    center=(U1=0.197,h1=-0.0985)
    point(u,h)=(U1=center.U1+u,h1=center.h1+h)
    offsets=vcat([(u,h) for u in (-.003,0.,.003) for h in (-.003,0.,.003)],
                 [(.0018,0.),(0.,.0018)])
    checks=[(.001,-.001),(-.001,.001),(.0014,-.0008),(-.0013,.0006),
            (.0007,.0011),(-.0017,-.0012)]
    @assert isempty(intersect(offsets,checks))
    train=[point(u,h) for (u,h) in offsets]
    validation=[point(u,h) for (u,h) in checks]
    snapshots=StateSet[];training_rows=Dict{String,Any}[]
    for (index,t) in enumerate(train)
        sec=@elapsed s=lowest_states(at(family,t);nev=6,tol=1e-8,atol=1e-7,
            maxiter=1200,maxspace=160,rng=MersenneTwister(42))
        push!(snapshots,s)
        push!(training_rows,Dict("U1"=>t.U1,"h1"=>t.h1,
            "absolute_residuals"=>s.info.absolute_residuals,"relative_residuals"=>s.residuals,
            "iterations"=>s.info.iterations,"matvecs"=>s.info.matvecs,"seconds"=>sec))
    end
    reduction_seconds=@elapsed rb=reduced_basis(family,snapshots;drop_tol=1e-10)
    rows=Dict{String,Any}[]
    for (i,t) in enumerate(validation)
        exact_seconds=@elapsed exact=lowest_states(at(family,t);nev=4,tol=1e-8,atol=1e-7,
            maxiter=1200,maxspace=160,rng=MersenneTwister(20260915))
        reduced_seconds=@elapsed approx=reduced_states(rb,t;nev=3)
        # This independent action directly checks the cached-image residual.
        direct=norm.(eachcol(apply(at(family,t),approx.V)-approx.V*Diagonal(approx.E)))
        overlap=svdvals(exact.V[:,1:3]'*approx.V)
        err=maximum(abs.(approx.E-exact.E[1:3]))
        gap=exact.E[4]-exact.E[3]
        accepted=maximum(approx.residuals)<=1e-8 && maximum(direct)<=1e-7 &&
            err<=2e-7 && gap>5e-7
        row=Dict{String,Any}("U1"=>t.U1,"h1"=>t.h1,
            "validation_role"=>i<=4 ? "prior diagnostic, excluded from snapshots" : "new verification point",
            "exact_energies"=>exact.E,"reduced_energies"=>approx.E,
            "exact_residuals_absolute"=>exact.info.absolute_residuals,
            "reduced_residuals_absolute"=>approx.info.absolute_residuals,
            "reduced_residuals_relative"=>approx.residuals,
            "direct_residuals_absolute"=>direct,"max_energy_error_absolute"=>err,
            "exact_boundary_gap"=>gap,"principal_overlaps"=>overlap,
            "subspace_fidelity"=>minimum(abs2,overlap),"accepted"=>accepted,
            "exact_seconds"=>exact_seconds,"reduced_seconds"=>reduced_seconds)
        push!(rows,row)
        println((point=i,U1=t.U1,h1=t.h1,rank=size(rb.Q,2),residual=maximum(direct),error=err,accepted))
    end
    report=Dict{String,Any}("created"=>string(now()),"input_arrays"=>input,
        "model"=>"six-flavour O5 filling-one native Exact-L","N"=>p.N,"L"=>p.L,
        "q1"=>p.q1,"q2"=>p.q2,"parity"=>p.parity,"dimension"=>size(rb.Q,1),
        "reduced_rank"=>size(rb.Q,2),"snapshot_nev"=>6,"nev"=>3,"guard"=>1,
        "tol"=>1e-8,"atol"=>1e-7,"drop_tol"=>1e-10,"blas_threads"=>BLAS.get_num_threads(),
        "julia_threads"=>Threads.nthreads(),"affine_coefficients"=>"[1,-U1,h1]",
        "training_geometry"=>"3x3 Cartesian grid offsets {-0.003,0,0.003}^2 plus (0.0018,0),(0,0.0018)",
        "geometry_rationale"=>"Off-center axes distinguish cubic u^3,h^3 from linear terms on the three-point grid. No validation points used as snapshots.",
        "training_seed"=>42,"validation_seed"=>20260915,
        "training"=>training_rows,"holdouts"=>rows,"reduction_seconds"=>reduction_seconds,
        "all_accepted"=>all(r["accepted"] for r in rows),
        "scope"=>"Scalar fixed-sector spectral RB coverage only. Original four validation points were observed in prior diagnostic runs; two additional points are new verification. No continuum, OPE, full-spectrum or performance-speedup assertion.")
    output=joinpath(root,"results","o5_n8_rbm_fixed_coverage_review.toml")
    open(io->TOML.print(io,report;sorted=true),output,"w")
    println((report=output,all_accepted=report["all_accepted"]))
end
main()

# Refine spectral RB coverage from saved matrices or a cluster-native L0 build.
include("n8_pipeline.jl")
using SparseArrays

function refine_o5_rbm(input,output)
    mkpath(output); BLAS.set_num_threads(1); started=time()
    theta=(U1=.197,h1=-.0985)
    p=if input=="native"
        println((stage="prepare_native_L0",event="start"));flush(stdout)
        native=O5Vector.prepare_exact_l(8;L=0)
        reference=lowest_states(at(native.family,theta);nev=6,tol=1e-8,atol=1e-7,maxiter=1200,maxspace=160)
        println((stage="prepare_native_L0",event="done",energies=reference.E));flush(stdout)
        (N=8,L=0,q1=0,q2=0,parity=0,E=reference.E,V=reference.V,
         density=native.family.terms[1],gradient=native.family.terms[2],field=native.family.terms[3])
    else
        deserialize(input)
    end
    (p.N,p.L,p.q1,p.q2,p.parity)==(8,0,0,0,0) || error("expected native O5 N8 neutral L0 matrices")
    terms=Threads.nthreads()>1 ? [RowSparseAction(A;parallel=true) for A in (p.density,p.gradient,p.field)] :
        [p.density,p.gradient,p.field]
    family=AffineFamily(terms,t->(1.,-t.U1,t.h1))
    pilot_residuals=norm.(eachcol(apply(at(family,theta),p.V)-p.V*Diagonal(p.E)))
    maximum(pilot_residuals)<1e-7 || error("saved native matrices do not reproduce the N8 pilot")
    # Fixed coverage, including off-center axes to distinguish cubic directions.
    offsets=vcat([(u,h) for u in (-.003,0.,.003) for h in (-.003,0.,.003)],[(.0018,0.),(0.,.0018)])
    checks=[(.001,-.001),(-.001,.001),(.0014,-.0008),(-.0013,.0006),(.0007,.0011),(-.0017,-.0012)]
    point(u,h)=(U1=theta.U1+u,h1=theta.h1+h)
    training=[point(u,h) for (u,h) in offsets]; holdouts=[point(u,h) for (u,h) in checks]
    println((stage="fixed_coverage_RBM",event="start",training_points=length(training)));flush(stdout)
    result=exercise_reuse(family,training,holdouts;nev=3,snapshot_nev=6,tol=1e-8,atol=1e-7,
        maxiter=1200,maxspace=160)
    for (i,h) in enumerate(result.measurement["holdouts"])
        a=result.reduced_states[i]
        direct=norm.(eachcol(apply(at(family,holdouts[i]),a.V)-a.V*Diagonal(a.E)))
        h["direct_residuals_absolute"]=direct
        h["validation_role"]=i<=4 ? "prior diagnostic, excluded from snapshots" : "additional verification point"
        h["accepted"]=maximum(direct)<=1e-7 && maximum(h["reduced_residuals_relative"])<=1e-8 &&
            maximum(h["exact_residuals_absolute"])<=1e-7 && h["max_energy_error_absolute"]<=2e-7 &&
            h["exact_boundary_gap"]>5e-7
        println((point=i,residual=maximum(direct),energy_error=h["max_energy_error_absolute"],accepted=h["accepted"]))
    end
    summary=Dict("model"=>"o5","N"=>8,"input_arrays"=>input=="native" ? "native cluster L0 preparation" : abspath(input),"created"=>string(now()),
        "reference_energies"=>p.E,"reference_absolute_residuals"=>pilot_residuals,
        "RBM"=>result.measurement,"all_accepted"=>all(h["accepted"] for h in result.measurement["holdouts"]),
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "total_wall_seconds"=>time()-started,
        "scope"=>"N8 neutral L0 spectral RB coverage repair. Input native builds L0 on the execution host; a saved-array input reuses local matrices. Original four-corner measurements retained separately; no other sectors rerun. Timings are single observations.")
    open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
    open(joinpath(output,"holdout_states.jls"),"w") do io
        serialize(io,(training,holdouts,exact=result.exact_states,reduced=result.reduced_states))
    end
    summary["all_accepted"] || error("fixed-coverage RBM has a failed physical holdout; diagnostics saved")
    println((stage="complete",output));summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("usage: o5_n8_rbm_refine.jl native|NATIVE_ARRAYS OUTPUT")
    refine_o5_rbm(ARGS[1],ARGS[2])
end

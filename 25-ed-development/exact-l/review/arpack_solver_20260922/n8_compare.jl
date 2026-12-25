using LinearAlgebra, Serialization, TOML, Random, SHA, Statistics
const CODE=ARGS[1]
pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore
include(joinpath(CODE,"research/so5_exactl_reduction_20260921/action.jl"))
include(joinpath(CODE,"research/so5_exactl_reduction_20260921/arpack_adapter.jl"))
using .ExactLReducedAction, .ReducedArpackSolver
const SOURCE=ARGS[2]
const OUT=ARGS[3]
mkpath(OUT)
BLAS.set_num_threads(4)

function solve_case(H,kind,nev,capacity)
    if kind=="block_ritz"
        lowest_states(H;nev,method=:iterative,tol=1e-9,atol=2e-8,
            maxiter=1200,maxspace=capacity,orthogonalization=:block,rng=MersenneTwister(42))
    else
        lowest_arpack(H;nev,tol=1e-9,atol=2e-8,ncv=capacity,maxiter=1200,rng=MersenneTwister(42))
    end
end

function main()
    rows=Dict{String,Any}[]
    metadata=Dict{String,Any}()
    for name in ("singlet","vector","tensor")
        path=joinpath(SOURCE,name,"reduced.jls")
        load_seconds=@elapsed p=deserialize(path)
        ref=TOML.parsefile(joinpath(SOURCE,name,"report.toml"))
        A=ReducedAction(p.Hd,p.Hp,ref["coupling"])
        assembly_seconds=@elapsed M=dense_matrix(A)
        defect=norm(M-M')/max(norm(M),1)
        defect<1e-12 || error("Hermitian defect $defect")
        ishermitian(A) || error("Saved components must be exactly symmetric for this adapter")
        x=randn(MersenneTwister(7),size(A,1))
        action_error=norm(M*x-A*x)/max(norm(A*x),1)
        action_error<1e-12 || error("Merged matrix changed action")
        oracle_seconds=@elapsed oracle=eigen(Symmetric(M))
        maximum(abs.(oracle.values[1:6]-ref["target_energies"]))<=2e-8 || error("Oracle/reference mismatch")
        metadata[name]=Dict("dimension"=>size(A,1),"payload_sha256"=>bytes2hex(open(sha256,path)),
            "load_seconds"=>load_seconds,"merge_seconds"=>assembly_seconds,
            "dense_oracle_seconds"=>oracle_seconds,"coupling"=>ref["coupling"],
            "hermitian_defect"=>defect,"merged_action_relative_error"=>action_error,
            "Hd_Hp_bytes"=>sizeof(p.Hd)+sizeof(p.Hp),"merged_bytes"=>sizeof(M))
        for nev in (8,48)
            capacity=nev==8 ? 160 : 416
            # Warm each path on the real operator; these times are reported separately.
            cases=[("block_ritz",A),("arpack",A),("arpack_merged",M)]
            for (kind,H) in cases
                warm_seconds=@elapsed solve_case(ReducedArpackSolver.CountedHermitian(H),kind,nev,capacity)
                metadata[name]["warm_$(kind)_$(nev)_seconds"]=warm_seconds
            end
            for rep in 1:3
                for index in circshift(collect(1:3),rep-1)
                    kind,H=cases[index]
                    # Same vector-level action wrapper for both algorithms.
                    counted=ReducedArpackSolver.CountedHermitian(H)
                    GC.gc()
                    elapsed=@elapsed s=solve_case(counted,kind,nev,capacity)
                    err=maximum(abs.(s.E-oracle.values[1:nev]))
                    err<=2e-8 || error("Energy error $name $kind $nev: $err")
                    r=maximum(s.info.absolute_residuals)
                    r<=2e-8 || error("Residual failed")
                    orth=norm(s.V's.V-I)
                    orth<=1e-8 || error("Orthogonality failed")
                    # Compare a complete low-energy cluster to the dense oracle.
                    q=nev
                    while q>0 && abs(oracle.values[q+1]-oracle.values[q])<2e-8
                        q-=1
                    end
                    overlap=q==0 ? 0.0 : minimum(svdvals(oracle.vectors[:,1:q]'*s.V[:,1:q]))
                    q==0 || overlap>=1-1e-7 || error("Invariant subspace mismatch")
                    push!(rows,Dict("target"=>name,"solver"=>kind,"nev"=>nev,"repeat"=>rep,
                        "seconds"=>elapsed,"matvecs_with_validation"=>counted.count,
                        "action_seconds_with_validation"=>counted.seconds,
                        "reported_matvecs"=>s.info.matvecs,"iterations"=>s.info.iterations,
                        "max_absolute_residual"=>r,"energy_error"=>err,
                        "orthogonality_error"=>orth,"complete_cluster_states"=>q,
                        "min_subspace_singular_value"=>overlap))
                    println((target=name,solver=kind,nev,rep,seconds=elapsed,actions=counted.count,residual=r));flush(stdout)
                    open(joinpath(OUT,"comparison.toml"),"w") do io
                        TOML.print(io,Dict("status"=>"IN_PROGRESS","metadata"=>metadata,"runs"=>rows))
                    end
                end
            end
        end
    end
    open(joinpath(OUT,"comparison.toml"),"w") do io
        TOML.print(io,Dict("status"=>"PASS_N8_SOLVER_COMPARISON","blas_threads"=>BLAS.get_num_threads(),
            "julia_threads"=>Threads.nthreads(),"metadata"=>metadata,"runs"=>rows,
            "scope"=>"Saved N8 target matrices only; does not certify target-basis completeness"))
    end
end
main()

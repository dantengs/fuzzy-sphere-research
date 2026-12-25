include("basis.jl");using .ExactLReduction
include("action.jl");using .ExactLReducedAction
using LinearAlgebra, TOML, Random
using FuzzySphereCore
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","4")))
function main(out)
    start=time();p=build_reduced(8;allow_n8_dense=true)
    p.report["status"]="BUILT_PENDING_DIMENSION_AND_SOLVER_CHECK"
    save_reduced(out,p)
    p.report["singlet_dimension"]==991 || error("Independent expected N8 singlet count 991 disagrees with C2 kernel")
    A=ReducedAction(p.Hd,p.Hp,-0.8904)
    seconds=@elapsed states=lowest_states(A;nev=8,method=:iterative,tol=1e-9,atol=2e-8,maxiter=1200,maxspace=160,orthogonalization=:block)
    p.report["solve_seconds"]=seconds
    p.report["target_energies"]=states.E[1:6]
    p.report["guard_energies"]=states.E[7:end]
    p.report["iterations"]=states.info.iterations
    p.report["matvecs"]=states.info.matvecs
    p.report["absolute_residuals"]=states.info.absolute_residuals
    p.report["physics_wall_seconds"]=time()-start
    x=randn(MersenneTwister(9),size(A,1));y=similar(x);mul!(y,A,x)
    p.report["warm_Hv_seconds"]=(@elapsed for i=1:200;mul!(y,A,x);end)/200
    p.report["status"]="PASS_N8_REDUCED_LOW_SPECTRUM_PENDING_BASELINE_COMPARISON"
    save_reduced(out,p)
    println("N8 target energies=",states.E[1:6]);println("physics_wall_seconds=",p.report["physics_wall_seconds"])
end
main(ARGS[1])

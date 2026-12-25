using LinearAlgebra, Random, FuzzySphereCore
BLAS.set_num_threads(1)
println("Julia=", VERSION, " threads=", Threads.nthreads(), " BLAS=", BLAS.get_num_threads())
println("Source=", pathof(FuzzySphereCore))

function run_case(name,H,C; target=0.0, kwargs...)
    println("\nCASE ",name," n=",size(H,1))
    result=solve_nullspace_projected(H,C;target_casimir=target,kwargs...)
    actual=[norm(C*result.vectors[:,j]-target*result.vectors[:,j]) for j in axes(result.vectors,2)]
    println("status=",result.status," count=",length(result.values)," null_dim=",result.null_dim)
    println("values=",result.values)
    println("reported_casimir_residuals=",result.casimir_residuals)
    println("full_casimir_residuals=",actual)
    println("H_residuals=",result.residuals)
    println("orthogonality_defect=",norm(result.vectors'*result.vectors-I))
    (result,actual)
end

n=80
v=zeros(n);v[1]=v[3]=inv(sqrt(2.0))
C=Diagonal(vcat(0.0,2.0,4.0,fill(4.0,n-3)))
r,actual=run_case("interior_target_false_acceptance",zeros(n,n),C;target=2.0,
    nev=1,block_seeds=1,v_initial=v,tol=1e-10,tol_null=1e-8)
@assert r.status==:converged && maximum(actual)>1.9
println("EXPECTED: reject returned vector; true target vector e2 exists; full residual=2 > 1e-8")

seeds=zeros(n,4)
for j in 1:4
    seeds[2j-1,j]=seeds[2j,j]=inv(sqrt(2.0))
end
C=Diagonal(vcat(repeat([0.0,4.0],4),2.0,fill(4.0,n-9)))
r,actual=run_case("interior_target_default_block_false_acceptance",zeros(n,n),C;target=2.0,
    nev=3,v_initial=seeds,tol=1e-10,tol_null=1e-8)
@assert r.status==:converged && minimum(actual)>1.9
println("EXPECTED: reject all returned vectors; full residual=2 for all; exact target eigenspace has dimension one, not reported four")

v=zeros(n);v[1]=sqrt(0.999);v[2]=sqrt(0.001)
C=Diagonal(vcat(0.0,fill(20.0,n-1)))
r,actual=run_case("PSD_zero_target_false_acceptance",zeros(n,n),C;
    nev=1,block_seeds=1,v_initial=v,tol=1e-10,tol_null=0.05)
@assert r.status==:converged && maximum(actual)>0.6
println("EXPECTED: reject returned vector; full residual=sqrt(0.001)*20 > 0.05")

r,actual=run_case("degenerate_target_dimension_misclassification",Matrix{Float64}(I,n,n),zeros(n,n);
    nev=6,tol=1e-10,tol_null=1e-8)
@assert r.status==:target_space_insufficient && length(r.values)==4
println("EXPECTED: target dimension=80 and six requested eigenstates all E=1; candidate insufficiency requires reseeding/restart")

v=zeros(n);v[end]=1.0
r,actual=run_case("exact_excited_seed_false_lowest_success",Diagonal(collect(1.0:n)),zeros(n,n);
    nev=1,block_seeds=1,v_initial=v,tol=1e-10,tol_null=1e-8)
@assert r.status==:converged && only(r.values)==80.0
println("EXPECTED: lowest target eigenvalue=1; returned exact excited seed E=80 lacks completeness evidence")

r,actual=run_case("bounded_nonconvergence_default_budget",Diagonal(collect(1.0:120)),zeros(120,120);
    nev=6,tol=1e-10,tol_null=1e-8)
println("EXPECTED: exact six lowest eigenvalues=1:6; any large residual must remain not_converged")
println("\nAll negative-example assertions reproduced (this is NOT a solver production PASS).")

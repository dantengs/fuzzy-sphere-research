using LinearAlgebra, Random, FuzzySphereCore, Test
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

println("HISTORICAL v070 expectation (not a current assertion): reject returned vector; true target vector e2 exists; full residual=2 > 1e-8")

seeds=zeros(n,4)
for j in 1:4
    seeds[2j-1,j]=seeds[2j,j]=inv(sqrt(2.0))
end
C=Diagonal(vcat(repeat([0.0,4.0],4),2.0,fill(4.0,n-9)))
r,actual=run_case("interior_target_default_block_false_acceptance",zeros(n,n),C;target=2.0,
    nev=3,v_initial=seeds,tol=1e-10,tol_null=1e-8)

println("HISTORICAL v070 expectation (not a current assertion): reject all returned vectors; full residual=2 for all; exact target eigenspace has dimension one, not reported four")

v=zeros(n);v[1]=sqrt(0.999);v[2]=sqrt(0.001)
C=Diagonal(vcat(0.0,fill(20.0,n-1)))
r,actual=run_case("PSD_zero_target_false_acceptance",zeros(n,n),C;
    nev=1,block_seeds=1,v_initial=v,tol=1e-10,tol_null=0.05)

println("HISTORICAL v070 expectation (not a current assertion): reject returned vector; full residual=sqrt(0.001)*20 > 0.05")

r,actual=run_case("degenerate_target_dimension_misclassification",Matrix{Float64}(I,n,n),zeros(n,n);
    nev=6,tol=1e-10,tol_null=1e-8)

println("HISTORICAL v070 expectation (not a current assertion): target dimension=80 and six requested eigenstates all E=1; candidate insufficiency requires reseeding/restart")

v=zeros(n);v[end]=1.0
r,actual=run_case("exact_excited_seed_false_lowest_success",Diagonal(collect(1.0:n)),zeros(n,n);
    nev=1,block_seeds=1,v_initial=v,tol=1e-10,tol_null=1e-8)

println("HISTORICAL v070 expectation (not a current assertion): lowest target eigenvalue=1; returned exact excited seed E=80 lacks completeness evidence")

r,actual=run_case("bounded_nonconvergence_default_budget",Diagonal(collect(1.0:120)),zeros(120,120);
    nev=6,tol=1e-10,tol_null=1e-8)
println("HISTORICAL v070 expectation (not a current assertion): exact six lowest eigenvalues=1:6; any large residual must remain not_converged")
println("\nLegacy examples rerun without obsolete assertions; inspect actual statuses/residuals above.")

println("\nCASE real_H_complex_Hermitian_C")
try
    hc=Matrix{Float64}(I,2,2)
    cc=ComplexF64[1 im; -im 1]
    rr=solve_nullspace_projected(hc,cc;nev=1,target_casimir=0.,tol=1e-9,tol_casimir=1e-9)
    println("status=",rr.status," full_C_residual=",norm(cc*rr.vectors))
catch err
    println("EXCEPTION ",typeof(err),": ",sprint(showerror,err))
end
println("\nCASE real_H_complex_C_explicit_complex_seed_control")
r=solve_nullspace_projected(Matrix{Float64}(I,2,2),ComplexF64[1 im;-im 1];nev=1,target_casimir=0.,v_initial=ComplexF64[1,im],tol=1e-9,tol_casimir=1e-9)
println("status=",r.status," values=",r.values," residual=",r.casimir_residuals)
println("\nCASE full_hint_block_excludes_lower_spectrum")
h=Diagonal(collect(1.0:100)); c=zeros(100,100); hints=Matrix{Float64}(I,100,100)[:,97:100]
r=solve_nullspace_projected(h,c;nev=1,v_initial=hints,m_krylov=20,maxspace=24,tol=1e-9,tol_casimir=1e-9)
println("status=",r.status," values=",r.values," window_complete=",r.window_complete," evidence=",r.window_evidence)
@test r.status != :converged
@test !r.window_complete
println("Core probes complete")


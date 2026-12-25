using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
@eval KrylovKit begin
    const reviewer_trace=Dict{String,Any}[]
    function reviewer_record(A,F,Ulocked)
        V=hcat(basis(F).basis...)
        U=isempty(Ulocked) ? zeros(eltype(V),size(V,1),0) : hcat(Ulocked.basis...)
        R=A*V-U*(U'*(A*V))-V*Matrix(rayleighquotient(F))
        R[:,end]-=residual(F)
        push!(reviewer_trace,Dict("k"=>size(V,2),"locked"=>size(U,2),
            "relation_error"=>norm(R),"active_orth"=>norm(V'*V-I),
            "joint_overlap"=>norm(U'*V),"locked_orth"=>norm(U'*U-I),
            "residual_overlap"=>norm(U'*residual(F))/max(norm(residual(F)),floatmin(Float64)),
            "beta_consistency"=>abs(normres(F)-norm(residual(F)))))
    end
end
source=read(joinpath(@__DIR__,"KrylovKit.jl","src","eigsolve","lockedlanczos.jl"),String)
source=source[first(findfirst("function eigsolve(",source)):end]
source=replace(source,"function eigsolve("=>"function reviewer_eigsolve(";count=1)
source=replace(source,"        nlocked = length(locked)"=>"        nlocked = length(locked)\n        reviewer_record(A,fact,locked)";count=1)
Base.include_string(KrylovKit,source,"reviewer_instrumented_candidate.jl")
rows=Dict{String,Any}[]
for (name,d,tol,tl,which) in (("complex_loose_lock",collect(1.:64.),1e-5,1e-5,:SR),
                              ("complex_alternating_selector",collect(-31.:32.),1e-10,1e-13,:LM))
    Q=Matrix(qr(randn(MersenneTwister(737),ComplexF64,64,64)).Q);A=Q*Diagonal(d)*Q'
    empty!(KrylovKit.reviewer_trace)
    D,V,info=KrylovKit.reviewer_eigsolve(A,randn(MersenneTwister(11),ComplexF64,64),40,which,
        LockedLanczos(;krylovdim=10,tol,tol_lock=tl,maxiter=700,verbosity=0))
    tr=KrylovKit.reviewer_trace
    row=Dict{String,Any}("case"=>name,"converged"=>info.converged,"max_original_residual"=>maximum(info.normres))
    for metric in ("relation_error","active_orth","joint_overlap","locked_orth","residual_overlap","beta_consistency","locked")
        row[metric]=maximum(t[metric] for t in tr)
    end
    push!(rows,row);println(row)
end
open(joinpath(@__DIR__,"reviewer_relation_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end

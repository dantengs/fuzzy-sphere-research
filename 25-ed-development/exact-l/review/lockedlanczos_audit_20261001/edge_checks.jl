using KrylovKit,LinearAlgebra,Random,TOML
BLAS.set_num_threads(1)
const ROOT=@__DIR__
results=Dict{String,Any}[]
A=Diagonal(collect(1.0:64.0));x=normalize(randn(MersenneTwister(42),64))
for tol in (1e-8,1e-10)
    alg=LockedLanczos(krylovdim=12,maxiter=600,tol=tol,verbosity=0)
    d,v,info=eigsolve(A,x,24,:SR,alg)
    push!(results,Dict("case"=>"unmodified_default_lock_tol","tol"=>tol,
        "residual"=>maximum(norm(A*z-e*z) for (e,z) in zip(d,v)),
        "orthogonality"=>norm(hcat(v...)'*hcat(v...)-I),"values"=>d,
        "reported_converged"=>info.converged,"reported_residual_max"=>maximum(info.normres)))
end
# A deliberately loose, but permitted locking tolerance exposes the all-Ritz-locked branch.
# --check-bounds=yes turns any invalid indexing into a diagnostic exception.
for seed in 1:60
    rng=MersenneTwister(seed)
    h=Symmetric(randn(rng,6,6));v=randn(rng,6)
    for tol in (0.2,0.5,1.0)
        alg=LockedLanczos(krylovdim=2,maxiter=30,tol=tol,tol_lock=tol,verbosity=0)
        try
            d,w,info=eigsolve(h,v,5,:SR,alg)
        catch e
            push!(results,Dict("case"=>"all_ritz_lock_edge","seed"=>seed,"tol"=>tol,
                "error"=>sprint(showerror,e),"exception"=>string(typeof(e))))
            break
        end
    end
    any(get(z,"case","")=="all_ritz_lock_edge" for z in results) && break
end
open(joinpath(ROOT,"results","edge_checks.toml"),"w") do io
    TOML.print(io,Dict("cases"=>results);sorted=true)
end
for r in results;println(r);end

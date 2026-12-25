# Experimental real-symmetric callback adapter; no matrix assembly.
module CallbackARPACK
using FuzzifiED, LinearAlgebra
# Exactly the ARPACK dependency loaded by this installed FuzzifiED binary.
const libarpack = FuzzifiED.FuzzifiED_jll.Arpack_jll.libarpack
include(joinpath(@__DIR__, "../arpack_solver_20260922/vendor/Arpack/src/libarpack.jl"))
function solve(action!, n, nev; ncv=min(n,max(20,2nev+1)), tol=1e-11,
               maxiter=1000, v0)
    0 < nev < ncv <= n || error("require 0 < nev < ncv <= n")
    calls=Ref(0)
    callback=(y,x)->begin action!(y,x); calls[]+=1; nothing end
    unused=x->error("Only ordinary mode 1 is supported")
    resid,v,ldv,iparam,ipntr,workd,workl,lworkl,rwork,TOL =
        aupd_wrapper(Float64,callback,unused,unused,n,true,false,"I",
                     nev,ncv,"SA",tol,maxiter,1,v0,0)
    result=eupd_wrapper(Float64,n,true,false,"I",nev,"SA",true,TOL,
        resid,ncv,v,ldv,0.0,iparam,ipntr,workd,workl,lworkl,rwork)
    result[3] >= nev || error("insufficient converged states")
    return (;values=result[1],vectors=result[2],nconv=result[3],
             iterations=result[4],matvecs=calls[])
end
end

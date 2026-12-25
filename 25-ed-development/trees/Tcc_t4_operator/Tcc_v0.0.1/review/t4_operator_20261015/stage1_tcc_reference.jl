# Independent existing-Tcc reference only; stage1_fullbasis.jl uses no segments.
include(joinpath(@__DIR__, "..", "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, TOML
import KrylovKit

function main()
    N=parse(Int,ARGS[1]); g=parse(Float64,ARGS[2]); out=abspath(ARGS[3])
    4<=N<=7 || error("local reference limited to N4-N7")
    FuzzifiED.SilentStd=true
    FuzzifiED.NumThreads=min(4,Threads.nthreads()); BLAS.set_num_threads(2)
    t0=time()
    spaces=build_segment_spaces(N); ss=[spaces[1],spaces[1]]
    cp=BuildCompSpace(ss,[2N,0,0],0)
    println("REFERENCE N=$N dim=$(cp.dim)"); flush(stdout)
    tpl=hamiltonian_template(N)
    lib=SegLibrary(builder=:tiled,tile_width=64,workers=Threads.nthreads(),opmat_threads=FuzzifiED.NumThreads)
    sh,fh=segops_shared!(lib,ss,tpl.template)
    sc,fc=segops_shared!(lib,ss,tpl.c2)
    H=absorb!(set_g!(BuildCompOperator(cp,tpl.template,sh),tpl,g),fh)
    C=absorb!(BuildCompOperator(cp,tpl.c2,sc),fc)
    if cp.dim<=1800
        A=Matrix(H); B=Matrix(C)
        ev=eigen(Hermitian(A+0.00001B)); V=ev.vectors
    else
        Random.seed!(10415)
        vals,vs,info=KrylovKit.eigsolve(x->H*x+0.00001*(C*x),randn(cp.dim),24,:SR;
            ishermitian=true,tol=1e-11,krylovdim=100,maxiter=500)
        info.converged>=24 || error("Tcc reference eigenwindow incomplete")
        V=hcat(vs...)
    end
    E=[dot(v,H*Vector(v)) for v in eachcol(V)]
    c=[dot(v,C*Vector(v)) for v in eachcol(V)]
    p=sortperm(E); E=E[p]; c=c[p]; V=V[:,p]
    targets=Dict("vacuum"=>0,"S"=>0,"phi"=>2,"T"=>5,"t4"=>14)
    ids=Int[]
    for label in ("vacuum","S","phi","T","t4")
        candidates=findall(x->abs(x-targets[label])<1e-7,c)
        k=label=="S" ? 2 : 1
        length(candidates)>=k || error("missing $label")
        push!(ids,candidates[k])
    end
    X=V[:,ids]
    rh=[norm(H*X[:,j]-E[ids[j]]*X[:,j]) for j in 1:5]
    rc=[norm(C*X[:,j]-c[ids[j]]*X[:,j]) for j in 1:5]
    maximum(rh)<1e-8 && maximum(rc)<1e-7 || error("reference purity gate")
    q=ope3_terms(N,:tensor_g,0)
    qedge=edge_arrays(lib,ss,cp,cp,q,0,X,X;workers=Threads.nthreads())
    Q=qedge.overlaps[1]
    z=abs(Q[4,1]); z>1e-12 || error("vanishing ZT")
    ref=Dict("N"=>N,"g"=>g,"dimension"=>cp.dim,"energies"=>E[ids],"C2"=>c[ids],
        "labels"=>["vacuum","S","phi","T","t4"],"H_residuals"=>rh,"C2_residuals"=>rc,
        "ZT"=>z,"TTT_trace"=>Q[4,4]/(z*3/sqrt(20)),
        "ttt4_QG"=>abs(Q[4,5])/(z*5/sqrt(42)),
        "t4t4t_QG"=>Q[5,5]/(z*7/(6sqrt(5))),
        "elapsed_seconds"=>time()-t0,"FuzzifiED_version"=>string(pkgversion(FuzzifiED)))
    mkpath(out); open(io->TOML.print(io,ref;sorted=true),joinpath(out,"tcc_reference.toml"),"w")
    println(ref); println("TCC_REFERENCE_PASS")
end
main()

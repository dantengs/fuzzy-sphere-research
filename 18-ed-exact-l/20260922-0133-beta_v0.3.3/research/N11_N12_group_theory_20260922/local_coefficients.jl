# Reuse validated Exact-L local root conventions; no four-flavour H or Casimir.
include(joinpath(@__DIR__,"../so5_local_exactl_20260921/basis.jl"))
using .LocalExactL, LinearAlgebra, Serialization, TOML
const D=LocalExactL.D
function local_coefficients(out,N)
    mkpath(out);BLAS.set_num_threads(parse(Int,get(ENV,"GROUP_BLAS_THREADS","4")));started=time()
    tower=D.Tower(N)
    Q=Dict{NTuple{3,Int},Matrix{Float64}}();records=Dict{String,Any}[]
    for difference in (0,1,2), nb in 0:N-difference, J in 0:N*N
        na=nb+difference
        input=LocalExactL.local_layout(tower,na,nb,J)
        input.dim==0 && continue
        output=LocalExactL.local_layout(tower,na+1,nb-1,J)
        t=time();A=LocalExactL.local_root(tower,input,output)
        if output.dim==0
            q=Matrix{Float64}(I,input.dim,input.dim);rank=0;gap=0.0
        else
            f=svd(A;full=true);rank=count(>(1e-10),f.S)
            rank==output.dim || error("Raising-map rank mismatch at $(input.key)")
            q=f.V[:,rank+1:end];gap=minimum(f.S)
        end
        residual=norm(A*q);orth=norm(q'*q-I)
        residual<2e-8 && orth<2e-8 || error("Local coefficient validation failed")
        size(q,2)==input.dim-output.dim || error("Dimension identity failed")
        Q[input.key]=q
        push!(records,Dict("key"=>collect(input.key),"input_dimension"=>input.dim,
            "rank"=>rank,"kernel_dimension"=>size(q,2),"root_residual"=>residual,
            "orthogonality"=>orth,"nonzero_singular_min"=>gap,"seconds"=>time()-t))
    end
    Q_upto1=Dict{NTuple{3,Int},Matrix{Float64}}()
    for key in sort!(collect(keys(Q)))
        na,nb,J=key;na==nb || continue
        input=LocalExactL.local_layout(tower,na,nb,J)
        middle=LocalExactL.local_layout(tower,na+1,nb-1,J)
        output=LocalExactL.local_layout(tower,na+2,nb-2,J)
        if output.dim==0
            q=Matrix{Float64}(I,input.dim,input.dim)
        else
            A=LocalExactL.local_root(tower,middle,output)*LocalExactL.local_root(tower,input,middle)
            f=svd(A;full=true);rank=count(>(1e-10),f.S)
            rank==output.dim || error("Double-raising rank mismatch")
            q=f.V[:,rank+1:end]
            norm(A*q)<2e-8 || error("Double-raising residual failed")
        end
        norm(q'*q-I)<2e-8 || error("Double-raising orthogonality failed")
        Q_upto1[key]=q
    end
    serialize(joinpath(out,"coefficients.jls"),(N=N,Q=Q,Q_upto1=Q_upto1))
    serialize(joinpath(out,"tower.jls"),tower)
    report=Dict("status"=>"PASS_LOCAL_ROOT_COEFFICIENTS_ONLY","N"=>N,
        "scope"=>"Reusable local SU2 spin0/half/1 highest weights plus spin<=1 target kernels; remaining SO5 short-root and finite-character constraints NOT yet applied; NOT a final SO5 basis",
        "blocks"=>records,"block_count"=>length(records),"Q_bytes"=>sum(sizeof,values(Q)),"Q_upto1_bytes"=>sum(sizeof,values(Q_upto1)),
        "largest_input"=>maximum(r["input_dimension"] for r in records),
        "max_root_residual"=>maximum(r["root_residual"] for r in records),
        "max_orthogonality"=>maximum(r["orthogonality"] for r in records),
        "seconds"=>time()-started,"Hamiltonian_constructed"=>false,"full_Casimir_constructed"=>false)
    open(joinpath(out,"report.toml"),"w") do io;TOML.print(io,report);end
    println("PASS local blocks=",length(records)," Q_bytes=",report["Q_bytes"]," elapsed=",report["seconds"])
end
if abspath(PROGRAM_FILE)==(@__FILE__);local_coefficients(ARGS[1],parse(Int,ARGS[2]));end


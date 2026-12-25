include("pipeline.jl")
include(joinpath(@__DIR__,"../so5_exactl_reduction_20260921/basis.jl"))
using .ExactLReduction

function coefficients(t)
    Q=Dict{NTuple{3,Int},Matrix{Float64}}()
    for difference in (0,1),nb=0:t.N-difference,J=0:t.N^2
        na=nb+difference;input=Local.local_layout(t,na,nb,J);input.dim==0 && continue
        output=Local.local_layout(t,na+1,nb-1,J);A=Local.local_root(t,input,output)
        q=if output.dim==0
            Matrix{Float64}(I,input.dim,input.dim)
        else
            f=svd(A;full=true);rank=count(>(1e-10),f.S)
            rank==output.dim || error("local root rank mismatch");f.V[:,rank+1:end]
        end
        norm(A*q)<2e-8 && norm(q'*q-I)<2e-8 || error("local Q witness failed")
        Q[input.key]=q
    end
    Q
end

function small(N,out)
    mkpath(out);BLAS.set_num_threads(1);t=D.Tower(N);Q=coefficients(t)
    P.run_coefficient_probe(out,t,Q;N,L=0,representation=:singlet)
    fp=joinpath(out,"root_factors_singlet_L0.jls");f=deserialize(fp)
    b=StructuredCharacters.build_characters(t,Q,f.source;L=0,C=1,X=1)
    K=SingletGram(b,load_root_factors(fp))
    oracle=ExactLReduction.build_reduced(N;L=0)
    reference=ExactLReduction.validate_adapter(oracle)
    target=size(oracle.W,2);order=reverse(Float64[k*(k+3)/2 for k=2:2:N])
    W,report=extract_range(K,order,target;cap=target,batch=8,out)
    source=D.build_sector(N;two_L=0,tower=t)
    finish_target(out,W,report,b,Q,source)
    reduced=deserialize(joinpath(out,"reduced.jls"))
    energies=eigvals(Hermitian(reduced.Hd-0.8904*reduced.Hp))
    err=maximum(abs.(energies-reference["energies"]))
    err<2e-8 || error("New projector basis/old exact-L spectrum mismatch: $err")
    report["full_ordered_spectrum_oracle_error"]=err
    report["oracle"]=reference;report["status"]="PASS_SMALL_N_FULL_PHYSICAL_ORACLE"
    write_report(out,report)
    println("SMALL_PASS N=$N rank=$target spectrum_error=$err")
end
for N in (4,6);small(N,joinpath(ARGS[1],"N$N"));end

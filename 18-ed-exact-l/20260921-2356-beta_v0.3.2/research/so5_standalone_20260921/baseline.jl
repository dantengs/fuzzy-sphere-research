using LinearAlgebra, Random, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","4")))
function benchmark(A)
    x=randn(MersenneTwister(7),size(A,2));y=zeros(size(A,1));mul!(y,A,x)
    elapsed=@elapsed begin
        for _ in 1:100;mul!(y,A,x);end
    end
    elapsed/100
end
function baseline(N,out,v0)
    mkpath(out);phases=Dict{String,Float64}();start=time()
    phases["basis_and_factors"]=@elapsed begin
        s=D.build_sector(N;two_L=4)
        U=D.compact_isometry(s;C=1,X1=1,X2=1,X=1)
        H=D.hamiltonian(s,v0;compact=true,isometry=U,parallel=true)
        C=IsometryAction(D.so5_casimir(s;parallel=true),U)
    end
    d=size(H,1);println("baseline N=$N compact=$d");flush(stdout)
    phases["dense_operator_assembly"]=@elapsed h=apply(H,Matrix{Float64}(I,d,d))
    phases["full_compact_diagonalization"]=@elapsed ev=eigen(Hermitian(h))
    phases["C2_classification"]=@elapsed begin
        # Resolve internal symmetry inside energy-degenerate eigenspaces.
        i=1
        while i<=d
            j=i
            while j<d && abs(ev.values[j+1]-ev.values[i])<1e-9;j+=1;end
            if j>i
                V=view(ev.vectors,:,i:j);z=eigen(Hermitian(V'*apply(C,V)))
                V .= V*z.vectors
            end
            i=j+1
        end
        cv=apply(C,ev.vectors)
        norms=[norm(view(cv,:,i)) for i in 1:d]
        singlets=findall(<(1e-8),norms)
        energies=ev.values[singlets];vectors=ev.vectors[:,singlets]
    end
    residual=norm(apply(H,vectors)-vectors*Diagonal(energies))
    @assert residual<2e-8
    phases["physics_total_before_microbenchmarks"]=time()-start
    phases["matrix_free_H_action_seconds"]=benchmark(H)
    phases["dense_compact_H_action_seconds"]=benchmark(h)
    phases["total"]=time()-start
    result=Dict("N"=>N,"coupling"=>v0,"compact_dimension"=>d,"singlet_dimension"=>length(singlets),
        "energies"=>energies,"H_residual"=>residual,"C2_residual"=>maximum(norms[singlets]),
        "phases"=>phases,"status"=>"PASS_BASELINE_FULL_COMPACT_SPECTRUM",
        "scope"=>"Existing alpha020 compact action, complete compact spectrum then C2 classification; not rerunning alpha001/original production")
    open(joinpath(out,"baseline_N$(N).toml"),"w") do io;TOML.print(io,result);end
    println(result);flush(stdout)
end
baseline(parse(Int,ARGS[1]),ARGS[2],parse(Float64,ARGS[3]))

using LinearAlgebra, Random, TOML, Serialization
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"))
pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)

function run(N,mode,out)
    mkpath(out)
    metrics=Dict{String,Any}("N"=>N,"mode"=>mode,"threads"=>Threads.nthreads(),
        "V0"=>-0.8904,"L"=>0,"q1"=>0,"q2"=>0,"characters"=>"C+ X1+ X2+ X+")
    function measured(f,name)
        println("start ",name);flush(stdout)
        t=@timed f()
        metrics[name*"_seconds"]=t.time
        metrics[name*"_allocated_bytes"]=t.bytes
        metrics[name*"_gc_seconds"]=t.gctime
        println("done ",name," ",t.time);flush(stdout)
        t.value
    end
    s=measured(()->D.build_sector(N;strip_transients=mode=="fixed"),"assembly")
    metrics["sector_graph_bytes"]=Base.summarysize(s)
    metrics["transition_entries"]=sum(length(getfield(s.transition_sector.transitions,k))
        for k in fieldnames(D.LazyTransitionTables))
    U=measured(()->D.compact_isometry(s),"isometry")
    H=D.hamiltonian(s,-0.8904;compact=true,isometry=U,parallel=true)
    metrics["full_dimension"]=s.dim;metrics["compact_dimension"]=size(H,1)
    metrics["action_graph_bytes"]=Base.summarysize(H)
    # Complete compact H comparison catches every direction, including degeneracies.
    A=measured("materialize_H") do
        a=zeros(size(H));x=zeros(size(H,1))
        for j in eachindex(x)
            x[j]=1;mul!(view(a,:,j),H,x);x[j]=0
        end
        a
    end
    metrics["H_hermiticity"]=norm(A-A')/norm(A)
    ev=measured(()->eigen(Hermitian(A)),"full_compact_spectrum")
    k=min(24,length(ev.values))
    while k<length(ev.values) && abs(ev.values[k+1]-ev.values[k])<5e-7;k+=1;end
    V=ev.vectors[:,1:k];E=ev.values[1:k]
    C=measured(()->D.so5_casimir(s;parallel=true),"full_C2_build")
    CV=measured(()->apply(IsometryAction(C,U),V),"C2_labels")
    first=1
    while first<=k
        last=first
        while last<k && abs(E[last+1]-E[first])<5e-7;last+=1;end
        ids=first:last
        Q=eigen(Hermitian(V[:,ids]'*CV[:,ids])).vectors
        V[:,ids]=V[:,ids]*Q;CV[:,ids]=CV[:,ids]*Q
        first=last+1
    end
    labels=[real(dot(view(V,:,j),view(CV,:,j))) for j in 1:k]
    fullV=apply(U,V)
    fullCV=measured(()->apply(C,fullV),"full_C2_residual")
    cres=[norm(fullCV[:,j]-labels[j]*fullV[:,j]) for j in 1:k]
    hres=[norm(H*V[:,j]-E[j]*V[:,j]) for j in 1:k]
    metrics["max_full_C2_residual"]=maximum(cres)
    metrics["max_H_absolute_residual"]=maximum(hres)
    metrics["tested_states"]=k
    metrics["energies"]=E;metrics["C2_labels"]=labels
    serialize(joinpath(out,"physics.jls"),(;H=A,all_E=ev.values,E,V,labels,cres,hres))
    open(joinpath(out,"metrics.toml"),"w") do io;TOML.print(io,metrics;sorted=true);end
    TOML.print(stdout,metrics;sorted=true)
end
run(parse(Int,ARGS[1]),ARGS[2],ARGS[3])

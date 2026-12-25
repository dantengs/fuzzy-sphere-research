# Shared reduced four-particle overlap data and demand-driven CG recursion.
# Fock dictionaries below are an explicit evaluator, not a complete reduced CFP engine.
include(joinpath(@__DIR__,"../so5_coupled_20260921/proof.jl"))
include(joinpath(@__DIR__,"../so5_coupled_20260921/parallel_helpers.jl"))
function component(A,la,B,lb,L,M)
    v=Dict{Int,Float64}()
    for ma in -la:la
        mb=M-ma;abs(mb)>lb && continue
        c=AM.cg(2la,2ma,2lb,2mb,2L,2M);abs(c)<1e-14 && continue
        for (a,x) in A[ma],(b,y) in B[mb]
            s,t=wedge(a,b);t==0 || (v[s]=get(v,s,0.)+t*c*x*y)
        end
    end
    filter!(p->abs(p.second)>1e-12,v);v
end
# When only one target M is requested, distribute its independent source-M contractions.
function component_parallel_sources(A,la,B,lb,L,M)
    mas=[ma for ma in -la:la if abs(M-ma)<=lb]
    parts=Vector{Dict{Int,Float64}}(undef,length(mas))
    Threads.@threads :dynamic for i in eachindex(mas)
        ma=mas[i];mb=M-ma;c=AM.cg(2la,2ma,2lb,2mb,2L,2M);v=Dict{Int,Float64}()
        if abs(c)>=1e-14
            for (a,x) in A[ma],(b,y) in B[mb]
                state,sign=wedge(a,b)
                sign==0 || (v[state]=get(v,state,0.)+sign*c*x*y)
            end
        end
        parts[i]=v
    end
    result=Dict{Int,Float64}()
    for v in parts,(state,c) in v;result[state]=get(result,state,0.)+c;end
    filter!(p->abs(p.second)>1e-12,result);result
end
sparsedot(a,b)=sum(v*get(b,s,0.) for (s,v) in a;init=0.)
function parent_data(pairs,allowed,out)
    data=Dict{Int,Any}();maxerr=0.;start=time()
    for L in 0:2maximum(allowed)
        channels=[(a,b) for a in allowed for b in allowed if abs(a-b)<=L<=a+b]
        isempty(channels) && continue
        blocks=Vector{Dict{Int,Float64}}(undef,length(channels));zero=similar(blocks)
        Threads.@threads :dynamic for i in eachindex(channels)
            a,b=channels[i];blocks[i]=component(pairs[a],a,pairs[b],b,L,L)
            zero[i]=component(pairs[a],a,pairs[b],b,L,0)
        end
        gram=[sparsedot(a,b) for a in blocks,b in blocks]
        g0=[sparsedot(a,b) for a in zero,b in zero]
        maxerr=max(maxerr,norm(gram-g0));e=eigen(Hermitian(gram))
        ids=findall(>(1e-10),e.values)
        @assert minimum(e.values)>-1e-9
        data[L]=(channels=channels,gram=gram,rank=length(ids),orthogonalizer=e.vectors[:,ids]*Diagonal(1 ./sqrt.(e.values[ids])),parent_coefficients=e.vectors[:,ids]*Diagonal(sqrt.(e.values[ids])))
    end
    @assert maxerr<2e-8
    mkpath(out);serialize(joinpath(out,"shared_parent_data.jls"),(N=8,data=data))
    record=Dict("N"=>8,"scope"=>"four-particle reduced overlaps; independent of magnetic component; not full CFP", "build_seconds"=>time()-start,"M_independence_error"=>maxerr,"bytes"=>Base.summarysize(data),"L"=>sort(collect(keys(data))),"ranks"=>[data[L].rank for L in sort(collect(keys(data)))])
    open(joinpath(out,"shared_parent_data.toml"),"w") do io;TOML.print(io,record);end
    data
end
mutable struct SharedRecursion
    pairs::Dict{Int,Dict{Int,Dict{Int,Float64}}}
    parents::Dict{Int,Any}
    components::Dict{NTuple{4,Int},Dict{Int,Float64}}
    hits::Int
    misses::Int
end
function recursive_candidate(ctx,path,targetM)
    n=(length(path)+1)÷2;ls=[path[2k-1] for k in 1:n]
    added=[path[2k-2] for k in 2:n]
    needed=[Int[] for _ in 1:n];needed[n]=[targetM]
    for k in n:-1:2
        needed[k-1]=sort(unique([ma for M in needed[k] for ma in -ls[k-1]:ls[k-1] if abs(M-ma)<=added[k-1] && abs(AM.cg(2ls[k-1],2ma,2added[k-1],2(M-ma),2ls[k],2M))>=1e-14]))
    end
    A=ctx.pairs[ls[1]]
    for k in 2:n
        maL=ls[k-1];ell=added[k-1];L=ls[k];ms=needed[k]
        values=Vector{Dict{Int,Float64}}(undef,length(ms));missing=Int[]
        for i in eachindex(ms)
            key=(maL,ell,L,ms[i])
            if k==2 && haskey(ctx.components,key)
                values[i]=ctx.components[key];ctx.hits+=1
            else
                push!(missing,i);k==2 && (ctx.misses+=1)
            end
        end
        # All source dictionaries are read-only; output ownership is per M.
        Threads.@threads :dynamic for slot in eachindex(missing)
            i=missing[slot]
            if k==2
                info=ctx.parents[L];idx=findfirst(==((maL,ell)),info.channels)
                if info.gram[idx,idx]<1e-20
                    values[i]=Dict{Int,Float64}();continue
                end
            end
            values[i]=length(ms)==1 ? component_parallel_sources(A,maL,ctx.pairs[ell],ell,L,ms[i]) : component(A,maL,ctx.pairs[ell],ell,L,ms[i])
        end
        if k==2
            for i in missing;ctx.components[(maL,ell,L,ms[i])]=values[i];end
        end
        A=Dict(M=>values[i] for (i,M) in enumerate(ms))
    end
    A[targetM]
end

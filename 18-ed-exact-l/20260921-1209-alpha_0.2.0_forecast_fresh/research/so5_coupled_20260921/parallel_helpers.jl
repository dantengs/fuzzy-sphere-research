# Parallel over independent magnetic components; deterministic contraction order within each component.
function couple_parallel(A,la,B,lb,L)
    components=Vector{Dict{Int,Float64}}(undef,2L+1)
    Threads.@threads :dynamic for slot in eachindex(components)
        M=slot-L-1;v=Dict{Int,Float64}()
        for ma in -la:la
            mb=M-ma;abs(mb)>lb && continue
            c=AM.cg(2la,2ma,2lb,2mb,2L,2M);abs(c)<1e-14 && continue
            for (a,x) in A[ma],(b,y) in B[mb]
                state,sign=wedge(a,b)
                sign==0 || (v[state]=get(v,state,0.)+sign*c*x*y)
            end
        end
        filter!(p->abs(p.second)>1e-12,v);components[slot]=v
    end
    Dict(M=>components[M+L+1] for M in -L:L)
end
function coordinate_states_parallel(N,M)
    ws=occupations(N,M);parts=Vector{Vector{Int}}(undef,length(ws))
    Threads.@threads :dynamic for i in eachindex(ws)
        parts[i]=fockstates(ws[i])
    end
    sort!(reduce(vcat,parts))
end
# Gather L+ by target row: no shared output writes or per-thread full-size dictionaries.
function physical_checks_parallel(N,states,targetstates,index,x)
    chunks=Threads.nthreads();rr=zeros(chunks);cc=zeros(chunks)
    Threads.@threads :static for chunk in 1:chunks
        for row in chunk:chunks:length(targetstates)
            state=targetstates[row];value=0.
            for m in 0:N-2,f in 0:3
                src,sign=fermions(state,((true,4m+f),(false,4(m+1)+f)))
                sign==0 || (value+=sign*sqrt((N-1-m)*(m+1))*x[index[src]])
            end
            rr[chunk]+=value^2
        end
        for row in chunk:chunks:length(states)
            cs,sign=transform_C(states[row],N)
            cc[chunk]+=(x[index[cs]]-sign*x[row])^2
        end
    end
    sqrt(sum(rr)),sqrt(sum(cc))
end

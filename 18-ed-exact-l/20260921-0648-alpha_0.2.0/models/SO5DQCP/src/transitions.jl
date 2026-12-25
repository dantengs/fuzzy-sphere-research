# Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
const ClusterTransition = Tuple{ClusterState,Matrix{Float64}}

struct LazyTransitionTables
    pair_scalar::Dict{Any,Vector{ClusterTransition}}
    density::Dict{Any,Vector{ClusterTransition}}
    create::Dict{Any,Vector{ClusterTransition}}
    annih::Dict{Any,Vector{ClusterTransition}}
end

struct LazyFourSector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    tower::Tower
    channels::Vector{FourChannel}
    lookup::Dict{Any,Int}
    transitions::LazyTransitionTables
    pandya::Vector{Pair{Int,Float64}}
    identity_cache::Dict{Int,Matrix{Float64}}
    pandya_residual::Float64
end

function cluster_transition_tables(t::Tower,channels,K,p_lam;parallel=true)
    states=ClusterState[]; seen=Set{Any}()
    for channel in channels,cluster in (cluster13(channel),cluster24(channel))
        key=cluster_key(cluster); key in seen && continue
        push!(seen,key); push!(states,cluster)
    end
    workers=parallel ? min(16,Threads.nthreads(),max(1,cld(length(states),8))) : 1
    workers==1 && return _cluster_transition_tables(t,states,K,p_lam)
    prepare_transition_leaves!(t,first.(p_lam))
    pieces=Vector{LazyTransitionTables}(undef,workers)
    @sync for w in 1:workers
        Threads.@spawn with_recoupling_cache() do
            ids=(fld((w-1)*length(states),workers)+1):fld(w*length(states),workers)
            pieces[w]=_cluster_transition_tables(t,view(states,ids),K,p_lam;cache_pair=false)
        end
    end
    result=LazyTransitionTables((Dict{Any,Vector{ClusterTransition}}() for _ in 1:4)...)
    for piece in pieces,name in fieldnames(LazyTransitionTables)
        merge!(getfield(result,name),getfield(piece,name))
    end
    result
end

function _cluster_transition_tables(t::Tower,states,K,p_lam;cache_pair=true)
    pair_table=Dict{Any,Vector{ClusterTransition}}()
    density_table=Dict{Any,Vector{ClusterTransition}}()
    create_table=Dict{Any,Vector{ClusterTransition}}()
    annih_table=Dict{Any,Vector{ClusterTransition}}()
    for i in states
        key=cluster_key(i); pair_out=ClusterTransition[]
        for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
            (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first)
            triangle(Ja,Jb,i.Jc) || continue
            o=ClusterState(i.na,i.nb,Ja,Jb,i.Jc,ma,mb)
            R=cluster_pair_scalar(t,o,i,K;cache=cache_pair); R===nothing && continue
            maximum(abs,R)>1e-14 && push!(pair_out,(o,R))
        end
        pair_table[key]=pair_out

        for (lam,_) in p_lam,active in (:a,:b)
            out=ClusterTransition[]
            if active==:a
                for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
                    Jc in abs(Ja-i.Jb):2:Ja+i.Jb
                    o=ClusterState(i.na,i.nb,Ja,i.Jb,Jc,ma,i.mb)
                    R=cluster_density(t,o,i,lam,:a); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            else
                for (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first),
                    Jc in abs(i.Ja-Jb):2:i.Ja+Jb
                    o=ClusterState(i.na,i.nb,i.Ja,Jb,Jc,i.ma,mb)
                    R=cluster_density(t,o,i,lam,:b); R===nothing && continue
                    maximum(abs,R)>1e-14 && push!(out,(o,R))
                end
            end
            density_table[(key,lam,active)]=out
        end

        create_out=ClusterTransition[]
        if i.na<t.N && i.nb<t.N
            for (Ja,ma) in sort(collect(multiplets(t,i.na+1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb+1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na+1,i.nb+1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_create(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(create_out,(o,R))
            end
        end
        create_table[key]=create_out

        annih_out=ClusterTransition[]
        if i.na>0 && i.nb>0
            for (Ja,ma) in sort(collect(multiplets(t,i.na-1));by=first),
                (Jb,mb) in sort(collect(multiplets(t,i.nb-1));by=first),
                Jc in abs(Ja-Jb):2:Ja+Jb
                o=ClusterState(i.na-1,i.nb-1,Ja,Jb,Jc,ma,mb)
                R=cluster_pair_annih(t,o,i,K); R===nothing && continue
                maximum(abs,R)>1e-14 && push!(annih_out,(o,R))
            end
        end
        annih_table[key]=annih_out
    end
    LazyTransitionTables(pair_table,density_table,create_table,annih_table)
end

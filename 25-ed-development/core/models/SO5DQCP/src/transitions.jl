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

function cluster_transition_tables(t::Tower,channels,K,p_lam)
    states=ClusterState[]; seen=Set{Any}()
    for channel in channels,cluster in (cluster13(channel),cluster24(channel))
        key=cluster_key(cluster); key in seen && continue
        push!(seen,key); push!(states,cluster)
    end
    # Each unique cluster state's four tables are independent given the pure
    # tower/create caches, so states are built concurrently and merged in the
    # original state order (identical dictionary contents and insertion order).
    pair_results=Vector{Vector{ClusterTransition}}(undef,length(states))
    density_results=Vector{Vector{Vector{ClusterTransition}}}(undef,length(states))
    create_results=Vector{Vector{ClusterTransition}}(undef,length(states))
    annih_results=Vector{Vector{ClusterTransition}}(undef,length(states))
    Threads.@threads :dynamic for si in eachindex(states)
        i=states[si]; pair_out=ClusterTransition[]
        for (Ja,ma) in sort(collect(multiplets(t,i.na));by=first),
            (Jb,mb) in sort(collect(multiplets(t,i.nb));by=first)
            triangle(Ja,Jb,i.Jc) || continue
            o=ClusterState(i.na,i.nb,Ja,Jb,i.Jc,ma,mb)
            R=cluster_pair_scalar(t,o,i,K); R===nothing && continue
            maximum(abs,R)>1e-14 && push!(pair_out,(o,R))
        end
        pair_results[si]=pair_out

        dens=Vector{ClusterTransition}[]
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
            push!(dens,out)
        end
        density_results[si]=dens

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
        create_results[si]=create_out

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
        annih_results[si]=annih_out
    end
    pair_table=Dict{Any,Vector{ClusterTransition}}()
    density_table=Dict{Any,Vector{ClusterTransition}}()
    create_table=Dict{Any,Vector{ClusterTransition}}()
    annih_table=Dict{Any,Vector{ClusterTransition}}()
    for si in eachindex(states)
        key=cluster_key(states[si])
        pair_table[key]=pair_results[si]
        li=0
        for (lam,_) in p_lam,active in (:a,:b)
            li+=1; density_table[(key,lam,active)]=density_results[si][li]
        end
        create_table[key]=create_results[si]
        annih_table[key]=annih_results[si]
    end
    LazyTransitionTables(pair_table,density_table,create_table,annih_table)
end



using LinearAlgebra, Serialization, TOML, Test
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function compare_physics(old,new,out)
    a=TOML.parsefile(joinpath(old,"summary.toml"));b=TOML.parsefile(joinpath(new,"summary.toml"))
    @test a["N"]==b["N"] && a["theta"]==b["theta"]
    N=a["N"];records=Dict{String,Any}()
    for (key,L,vector) in (("scalar",0,false),("stress",2,false),("descendant",1,false),("vector",0,true))
        s=SO5DQCP.build_sector(N;two_L=2L,q1=vector ? 1 : 0,q2=vector ? 1 : 0)
        gs=SO5DQCP.dqcp_generators(N);original=SO5DQCP.CompactGenerator[]
        for (name,sign) in ((:C,(vector ? -1 : 1)*(-1)^L),(:X1,vector ? nothing : 1),(:X2,vector ? nothing : 1),(:X,vector ? -1 : 1))
            sign===nothing && continue
            g=getproperty(gs,name);x=SO5DQCP.generator_action(s.transition_sector,g,name)
            lookup=Dict(SO5DQCP.channel_key(c)=>i for (i,c) in enumerate(s.channels))
            actions=SO5DQCP.ChannelAction[]
            for (i,c) in enumerate(s.channels)
                j,p=SO5DQCP.transformed_channel(c,g,N,lookup)
                coef=SO5DQCP.angular_overlap_sum(c,s.channels[j],p,2L)*SO5DQCP.tree_cross_phase(s.transition_sector.tower,g,c)
                push!(actions,SO5DQCP.ChannelAction(j,sign*coef,x.actions[i].block))
            end
            push!(original,SO5DQCP.CompactGenerator(name,s.dim,actions,s.channels))
        end
        u0=SO5DQCP.orbit_isometry(Tuple(original))
        u1=SO5DQCP.compact_isometry(s;C=(vector ? -1 : 1)*(-1)^L,X1=vector ? nothing : 1,X2=vector ? nothing : 1,X=vector ? -1 : 1)
        for name in (key,key*"_expanded")
            isfile(joinpath(old,name*".jls")) || continue
            x=deserialize(joinpath(old,name*".jls"));y=deserialize(joinpath(new,name*".jls"))
            @test length(x.E)==length(y.E) && x.guard_states==y.guard_states
            vx=apply(u0,x.V);vy=apply(u1,y.V);worst=0.0
            for i in eachindex(x.E)
                ix=findall(j->abs(x.E[j]-x.E[i])<2e-7 && abs(x.C2[j]-x.C2[i])<2e-5,eachindex(x.E))
                iy=findall(j->abs(y.E[j]-x.E[i])<2e-7 && abs(y.C2[j]-x.C2[i])<2e-5,eachindex(y.E))
                @test length(ix)==length(iy)
                worst=max(worst,maximum(abs.(svdvals(vx[:,ix]'*vy[:,iy]).-1)))
            end
            @test worst<1e-9
            records[name]=Dict("full_space_subspace_defect"=>worst,"energy_error"=>maximum(abs.(x.E-y.E)))
        end
    end
    records["observables"]=Dict(k=>abs(a[k]-b[k]) for k in ("alpha","delta_s","ope_original","ope_raw_projected","ope_expanded_target","ope_expanded_source"))
    @test maximum(values(records["observables"]))<1e-9
    open(out,"w") do io;TOML.print(io,records;sorted=true);end
    TOML.print(stdout,records;sorted=true)
end
compare_physics(ARGS...)

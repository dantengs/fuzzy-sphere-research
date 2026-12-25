using LinearAlgebra, TOML, Test, Random, Serialization
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function check_assembly(N,out)
    mkpath(out); records=Dict{String,Any}()
    for (label,L,q1,q2) in (("scalar",0,0,0),("stress",4,0,0),("descendant",2,0,0),("vector",0,1,1))
        sector=SO5DQCP.build_sector(N;two_L=L,q1=q1,q2=q2)
        s=sector.transition_sector
        oldgenerators=SO5DQCP.CompactGenerator[]; newgenerators=SO5DQCP.CompactGenerator[]
        generators=SO5DQCP.dqcp_generators(N)
        err=0.0; count=0; serial=0.0; threaded=0.0; reference=0.0
        for name in (:C,:X1,:X2,:X)
            (name==:X1 && q1!=0 || name==:X2 && q2!=0) && continue
            g=getproperty(generators,name)
            lookup=Dict(SO5DQCP.channel_key(c)=>i for (i,c) in enumerate(s.channels))
            oldcoefficients=Float64[]
            reference += @elapsed for c in s.channels
                j,p=SO5DQCP.transformed_channel(c,g,N,lookup)
                a=SO5DQCP.angular_overlap(c,s.channels[j],p,L)
                b=SO5DQCP.angular_overlap_sum(c,s.channels[j],p,L)
                err=max(err,abs(a-b)); count+=1
                push!(oldcoefficients,b*SO5DQCP.tree_cross_phase(s.tower,g,c))
            end
            # Warm both paths before timing; all channel matrices and phases must match.
            a=SO5DQCP.generator_action(s,g,name;parallel=false)
            push!(newgenerators,a)
            push!(oldgenerators,SO5DQCP.CompactGenerator(name,a.dim,[SO5DQCP.ChannelAction(x.out_channel,oldcoefficients[j],x.block) for (j,x) in enumerate(a.actions)],a.channels))
            b=SO5DQCP.generator_action(s,g,name;parallel=true)
            @test all(x.out_channel==y.out_channel && x.coefficient==y.coefficient && x.block==y.block for (x,y) in zip(a.actions,b.actions))
            serial += minimum(@elapsed(SO5DQCP.generator_action(s,g,name;parallel=false)) for _ in 1:3)
            threaded += minimum(@elapsed(SO5DQCP.generator_action(s,g,name;parallel=true)) for _ in 1:3)
        end
        @test err<1e-11
        u0=SO5DQCP.orbit_isometry(Tuple(oldgenerators)); u1=SO5DQCP.orbit_isometry(Tuple(newgenerators))
        @test size(u0)==size(u1)
        rng=MersenneTwister(42); z=randn(rng,size(u0,2),3); z ./= sqrt(size(z,1))
        full=apply(u0,z); recovered=apply(u1,apply(u1',full))
        projection_error=norm(full-recovered)
        @test projection_error<1e-10
        physics_executed=N==8 && label=="scalar" && length(ARGS)>=3
        hres=NaN; cres=NaN; energy_error=NaN
        if physics_executed
            ref=deserialize(ARGS[3])
            H=SO5DQCP.hamiltonian(sector,-0.8904;compact=false,parallel=false)
            C=SO5DQCP.so5_casimir(sector;parallel=false)
            hc=IsometryAction(H,u1)
            matrix=apply(hc,Matrix{Float64}(I,size(u1,2),size(u1,2)))
            ev=eigen(Hermitian(matrix)); energy_error=maximum(abs.(ev.values-ref.all_E))
            k=length(ref.E); v=ev.vectors[:,1:k]; cv=apply(IsometryAction(C,u1),v)
            first=1
            while first<=k
                last=first
                while last<k && abs(ev.values[last+1]-ev.values[first])<5e-7;last+=1;end
                ids=first:last; q=eigen(Hermitian(v[:,ids]'*cv[:,ids])).vectors
                v[:,ids]=v[:,ids]*q;cv[:,ids]=cv[:,ids]*q;first=last+1
            end
            labels=[real(dot(v[:,j],cv[:,j])) for j in 1:k]
            v1=apply(u1,v);hv=apply(H,v1);cv=apply(C,v1)
            hres=maximum(norm(hv[:,j]-ev.values[j]*v1[:,j]) for j in 1:k)
            cres=maximum(norm(cv[:,j]-labels[j]*v1[:,j]) for j in 1:k)
            println((label,energy_error,hres,cres));flush(stdout)
            @test maximum(abs.(labels-ref.labels))<1e-8
            @test hres<1e-8 && cres<2e-5 && energy_error<1e-9

        end
        records[label]=Dict("full_physics_executed"=>physics_executed,"projection_error"=>projection_error,"full_H_residual"=>hres,"full_C2_residual"=>cres,"energy_error"=>energy_error,"angular_max_error"=>err,"angular_checks"=>count,"reference_sum_seconds"=>reference,"serial_seconds"=>serial,"threaded_seconds"=>threaded)
        println(label," ",records[label]);flush(stdout)
        open(joinpath(out,"assembly_check.toml"),"w") do io
            TOML.print(io,Dict("N"=>N,"threads"=>Threads.nthreads(),"sectors"=>records);sorted=true)
        end
    end
end
check_assembly(parse(Int,ARGS[1]),ARGS[2])

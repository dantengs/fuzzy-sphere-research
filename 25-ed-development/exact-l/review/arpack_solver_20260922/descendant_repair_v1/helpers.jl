function cpu_snapshot()
    s=read("/proc/self/stat",String);fields=split(s[findlast(')',s)+2:end])
    cpu=(parse(Float64,fields[12])+parse(Float64,fields[13]))/HZ
    elapsed=parse(Float64,first(split(read("/proc/uptime",String))))-parse(Float64,fields[20])/HZ
    (cpu_seconds=cpu,wall_seconds=elapsed,peak_rss_bytes=Sys.maxrss())
end
function phase(f,name)
    t=time();before=cpu_snapshot();println("REPAIR_PHASE_START $name");flush(stdout)
    try
        return f()
    finally
        after=cpu_snapshot();PHASES[name]=Dict("wall_seconds"=>time()-t,
            "cpu_seconds"=>after.cpu_seconds-before.cpu_seconds,"peak_rss_bytes"=>after.peak_rss_bytes)
        println("REPAIR_PHASE_END $name ",PHASES[name]);flush(stdout)
    end
end
function dense(f)
    previous=BLAS.get_num_threads();BLAS.set_num_threads(DENSE_THREADS)
    try;f();finally;BLAS.set_num_threads(previous);end
end
jsonstr(s)= "\""*replace(string(s),"\\"=>"\\\\","\""=>"\\\"","\n"=>"\\n")*"\""
function telemetry(status,detail="")
    c=cpu_snapshot();r=Dict("status"=>status,"mode"=>MODE,"wall_seconds"=>c.wall_seconds,
        "cpu_seconds"=>c.cpu_seconds,"peak_rss_bytes"=>c.peak_rss_bytes,"phases"=>PHASES,
        "failed_source_job"=>2721,"failed_source_cpu_lower_bound_seconds"=>331520.24,
        "failed_source_wall_lower_bound_seconds"=>14866.58,"detail"=>detail,
        "scope"=>"Repair process CPU/wall/RSS includes Julia startup; failed job2721 remains an additional cost")
    open(io->TOML.print(io,r),joinpath(OUT,"telemetry/resources.toml"),"w")
    open(joinpath(OUT,"telemetry/resources.json"),"w") do io
        print(io,"{",join([jsonstr(k)*":"*(v isa Number ? string(v) : jsonstr(v)) for (k,v) in r if k!="phases"],","),"}\n")
    end
end

function rootnorm(K,w)
    StructuredCharacters.lift!(K.source,K.basis,w);mul!(K.image,K.root,K.source);norm(K.image)
end
function roots(K,W,cols)
    values=zeros(length(cols))
    for (i,j) in enumerate(cols)
        values[i]=rootnorm(K,view(W,:,j))
        i%2048==0 && (println("ROOT_SCAN $i/$(length(cols))");flush(stdout))
    end
    values
end
function gram_error(W;batch=32)
    dense() do
        total=0.;r=size(W,2)
        for firstcol=1:batch:r
            cols=firstcol:min(r,firstcol+batch-1);G=W'*view(W,:,cols)
            for (j,c) in enumerate(cols);G[c,j]-=1;end
            total+=sum(abs2,G)
        end
        sqrt(total)
    end
end

"""Reproject existing accepted vectors, preserving the dimension. Exclude the
current block when reorthogonalizing against the rest of W, without ever making
a huge noncontiguous copy of W. No thresholds are relaxed and no rank dropped.
"""
function polish!(W,K,order,selected;batch=16)
    records=Dict{String,Any}[]
    for firstcol=1:batch:length(selected)
        cols=selected[firstcol:min(length(selected),firstcol+batch-1)]
        Y=zeros(size(W,1),length(cols))
        for (k,j) in enumerate(cols);project!(view(Y,:,k),K,view(W,:,j),order;record=false);end
        singular=dense() do
            for _=1:2
                C=W'*Y;C[cols,:].=0;mul!(Y,W,C,-1.,1.)
            end
            f=svd!(Y;full=false)
            minimum(f.S)>0.99 || error("Accepted basis directions lost rank during repair")
            for (k,j) in enumerate(cols);W[:,j].=view(f.U,:,k);end
            copy(f.S)
        end
        rr=roots(K,W,cols);maximum(rr)<2e-11 || error("Polished block root residual too large")
        push!(records,Dict("columns"=>cols,"singular_min"=>minimum(singular),"root_max"=>maximum(rr)))
        println("POLISHED $(last(cols)) count=$(length(cols)) root=$(maximum(rr))");flush(stdout)
    end
    records
end


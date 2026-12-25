include("model.jl")
include("large.jl")

# Output a JSON matrix with nulls for blocks that could not be evaluated.
array_json(a) = "[" * join((isfinite(x) ? string(x) : "null" for x in a), ",") * "]"
matrix_json(a) = "[" * join(array_json.(eachrow(a)), ",") * "]"
reason(err) = replace(sprint(showerror,err), r"[,\r\n\x22]" => " ")
field(x) = isfinite(x) ? string(x) : ""

function point(n,p,out; pending=false)
    h = (2.844,3.160,3.476)[div(p,3)+1]
    v1 = (1.8,2.0,2.2)[mod(p,3)+1]
    low,err = fill(NaN,4),fill(NaN,4)
    why = fill("",4)
    gs,ks = [zeros(4,4) for _ in times_ed], [zeros(4,4) for _ in times_ed]
    terr,twhy = fill(NaN,4,2),fill("",4,2)
    for (_,_,ids) in blocks, t in 1:2
        gs[t][ids,ids] .= NaN
        ks[t][ids,ids] .= NaN
    end
    terms = if pending
        why .= "not completed within job"
        twhy .= "not completed within job"
        nothing
    else
        try
            hamiltonian(n,h,v1)
        catch ex
            why .= reason(ex)
            twhy .= reason(ex)
            nothing
        end
    end
    for (x,ry,ids) in blocks
        isnothing(terms) && break
        try
            ham,l2,v = operators(n,terms,x,ry,ids)
            try
                found = n == 5 ? dense_low(ham,l2,ids) :
                    sparse_low(ham,l2,v,ids,20261220+1000n+10p+first(ids))
                for id in ids
                    if haskey(found,id)
                        low[id],err[id] = found[id]
                        if !(isfinite(low[id]) && err[id] <= (n == 5 ? 1e-9 : 1e-7))
                            why[id] = "unconverged eigenpair"
                        end
                    else
                        why[id] = "sector absent or unresolved in search"
                    end
                end
            catch ex
                why[ids] .= reason(ex)
            end
            for (t,beta) in enumerate(times_ed)
                try
                    g,k,r = n == 5 ? dense_time(ham,v,beta) : sparse_time(ham,v,beta)
                    gs[t][ids,ids] = g
                    ks[t][ids,ids] = k
                    terr[ids,t] .= max(r,norm(g-Diagonal(diag(g))),norm(k-Diagonal(diag(k))))
                    if !(minimum(diag(g)) > 0 && maximum(terr[ids,t]) <= 1e-9)
                        twhy[ids,t] .= "finite projection check"
                    end
                catch ex
                    twhy[ids,t] .= reason(ex)
                end
            end
        catch ex
            why[ids] .= reason(ex)
            twhy[ids,:] .= reason(ex)
        end
    end

    open(joinpath(out,"point$p.csv"),"w") do io
        println(io,"N,point,h,V0,V1,beta,label,energy,gap,finite,finite_gap,bias,eigen_residual,time_check,ed_failure,time_failure")
        for (t,beta) in enumerate(times_ed)
            f = diag(ks[t]) ./ diag(gs[t])
            for a in 1:4
                gap = isempty(why[a]*why[1]) ? low[a]-low[1] : NaN
                fg = isempty(twhy[a,t]*twhy[1,t]) ? f[a]-f[1] : NaN
                bias = isempty(why[a]*twhy[a,t]) ? f[a]-low[a] : NaN
                vals = field.((low[a],gap,f[a],fg,bias,err[a],terr[a,t]))
                println(io,join((n,p,h,9.5,v1,beta,labels[a],vals...,why[a],twhy[a,t]),","))
            end
        end
    end
    open(joinpath(out,"point$p.json"),"w") do io
        println(io,"{\"N\":$n,\"point\":$p,\"h\":$h,\"V0\":9.5,\"V1\":$v1,")
        println(io,"\"labels\":[\"L0+\",\"L0-\",\"L1-\",\"L2-\"],\"finite\":[")
        for (t,beta) in enumerate(times_ed)
            t == 2 && println(io,",")
            print(io,"{\"beta\":$beta,\"G\":",matrix_json(gs[t]),",\"K\":",matrix_json(ks[t]),"}")
        end
        println(io,"]}")
    end
end

function main()
    n = parse(Int,ARGS[1])
    n in (5,10,15) || error("unsupported size")
    out,source = ARGS[2:3]
    mkdir(out)
    VERSION == v"1.11.7" || error("Julia version")
    Base.pkgversion(FuzzifiED) == v"2.0.1" || error("package version")
    FuzzifiED.SilentStd = true
    BLAS.set_num_threads(1)
    open(joinpath(out,"settings.txt"),"w") do io
        println(io,"N=$n Ne=$n M=0 source=$source Julia=$VERSION FuzzifiED=2.0.1")
        println(io,"threads=$(Threads.nthreads()) BLAS=1")
        println(io,n == 5 ? "dense deterministic" : "ARPACK 12 ncv=40 tol=1e-12 seed=20261220+1000N+10p+first_column Taylor=48")
    end
    # Make missing targets explicit even if Slurm ends a large-size job.
    for p in 0:8
        point(n,p,out; pending=true)
    end
    for p in 0:8
        point(n,p,out)
    end
end

main()

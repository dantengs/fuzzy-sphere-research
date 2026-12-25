# Standalone ED scoring via the existing Tcc v0.2.7 sectors. No DMRG wavefunctions.
# Tcc.tune_state returns only one accepted vector. Retain the second scalar
# singlet of the ground block as well, using the same solvers and residual gates.
using LinearAlgebra, TOML
include(ENV["TCC_SOURCE_FILE"])
using .Tcc

function levels(b, tpl, g::Float64, seed::Int, nt::Int)
    Tcc.set_tune_g!(b, tpl, g)
    dim = isnothing(b.sector) ? b.dim : length(b.sector)
    action = isnothing(b.sector) ? (v -> *(b.H, v; num_th=nt)) :
             Tcc.reduced_action(b.H, b.sector; num_th=nt)
    labels = b.t.name == "ground" ? ["vacuum","S"] : [b.t.name]
    for k in unique(min.([8,12,24],dim))
        E, V, info = Tcc.lowest(action, dim, k, seed; tol=1e-10)
        length(E) == k && info.converged >= k || error("incomplete ED window")
        W = reduce(hcat,[isnothing(b.sector) ? v : Tcc.sector_expand!(zeros(b.dim),b.sector,v) for v in V])
        rh = Tcc.post_h(b.H, W, E; workers=nt)
        c2,rc = Tcc.post_c(b.C, W; workers=nt)
        maximum(rh) <= 1e-7 || error("unresolved Hamiltonian")
        ids = findall(abs.(c2 .- b.t.c2) .<= 1e-5)
        length(ids) >= length(labels) || continue
        last = ids[length(labels)]
        last < k && E[last+1] - E[last] > 1e-6 || continue
        r = 1:last
        gate = Tcc.window_gate(b.t.name, E[r], W[:,r]; rh=rh[r], rc=rc[r], c2=c2[r])
        state = Dict{String,Any}()
        vec = Dict{String,Vector{Float64}}()
        Tcc.set_tune_g!(b, tpl, 0.)
        for (label,i) in zip(labels,ids)
            x = W[:,i]
            hd = dot(x, *(b.H,x;num_th=nt))/dot(x,x)
            state[label] = Dict("E"=>E[i], "dE"=>(E[i]-hd)/g, "rh"=>rh[i], "rc"=>rc[i],
                                "C2"=>c2[i], "L"=>b.t.l, "index"=>i, "dim"=>dim, "seed"=>seed,
                                "orth"=>gate.orthogonality, "requested"=>k, "numops"=>info.numops,
                                "window_E"=>E, "window_C2"=>c2)
            vec[label] = x
        end
        Tcc.set_tune_g!(b,tpl,g)
        return state, vec
    end
    error("unresolved target window $(b.t.name)")
end

function solve(n::Int, mode::String, out::String)
    if mode=="band"
        n in (6,8,10) || error("held-out band size")
    elseif mode=="narrow"
        n in (6,8) || error("reuse the existing N10 scan")
    else
        n in (6,10) || error("size")
        mode in ("pilot","tune","same") || error("mode")
        (n==6) == (mode=="pilot") || error("size vs stage")
    end
    nt = Threads.nthreads()
    nt == parse(Int,ENV["SLURM_CPUS_PER_TASK"]) || error("threads")
    Tcc.FuzzifiED.NumThreads = min(8,nt)
    st = Tcc.Stage(joinpath(out,"stages.tsv"))
    Tcc.TCC_VERSION == v"0.2.7" || error("wrong Tcc source")
    BLAS.set_num_threads(min(8,nt))
    spaces = Tcc.stage!(st,"basis") do
        Tcc.build_segment_spaces(n; ph=Tcc.ph_half_default(n))
    end
    tpl = Tcc.hamiltonian_template(n)
    cfg = Dict{String,Any}("N"=>n,"native"=>min(nt,8),"action"=>nt,"workers"=>nt,
                           "tune"=>Dict("exchange"=>true))
    blocks = Tcc.stage!(st,"assembly") do
        Tcc.tune_blocks(cfg,spaces,tpl)
    end
    BLAS.set_num_threads(1)
    points = Dict{String,Any}[]
    vectors = Dict{String,Vector{Float64}}()
    function evaluate(g)
        found = findfirst(p -> p["g"] == g, points)
        !isnothing(found) && return points[found]["R"]
        j = length(points)+1
        states = Dict{String,Any}()
        ovs = Dict{String,Float64}()
        for (ix,t) in enumerate(Tcc.TUNE_TARGETS)
            seed = 26122300+ix+100j+(mode=="same" ? 9179 : 0)
            data, psi = Tcc.stage!(st,t.name;detail="g=$g") do
                levels(blocks[t.name],tpl,g,seed,nt)
            end
            merge!(states,data)
            for (name,x) in psi
                if haskey(vectors,name)
                    ovs[name] = abs(dot(x,vectors[name]))
                    ovs[name] >= .95 || error("lost state $name")
                else
                    vectors[name] = x
                end
            end
        end
        q,s,c,t = (states[key]["E"] for key in ("vacuum","S","current","stress"))
        c>q && s>q && t>q || error("gaps")
        residual = 2*(t-q)/(c-q)-3
        row = Dict{String,Any}("g"=>g,"R"=>residual,"Delta_S"=>2*(s-q)/(c-q),
                               "states"=>states,"overlap_first"=>ovs)
        push!(points,row)
        open(io->TOML.print(io,row),joinpath(out,"point-$j.toml"),"w")
        println("POINT_DONE ",j)
        flush(stdout)
        residual
    end
    results = Dict{String,Any}("n"=>n,"mode"=>mode,"version"=>string(Tcc.TCC_VERSION),
                                "threads"=>nt,"job"=>ENV["SLURM_JOB_ID"],"points"=>points)
    if mode == "tune"
        # Use the two published signs as an input interval, but recompute both.
        root = Tcc.find_root(evaluate,.9437; bounds=(.943651,.943700),ftol=1e-10,xtol=1e-4)
        abs(root.F) <= 1e-10 || error("ED root")
        results["bracket"] = root.bracket
        results["g"] = root.g
        evaluate(.9431)
        evaluate(.9441)
    elseif mode=="band"
        # Held-out scalar response. No measured match point goes into the fit.
        p6, p8, p10 = .8614354464649371, .8903705662882018, .9437
        centre = n==6 ? p6 : (n==8 ? p8 : p10)
        grid = centre .+ [-.030, -.020, -.010, -.005, .005, .010, .020]
        if n==10
            append!(grid, (2p8-p6) .+ .015 .* collect(0:3))
        elseif n==6
            append!(grid, [.84,.88])
        end
        for g in sort(grid)
            evaluate(g)
        end
        # The first point here only identifies the series for the archive reader.
        results["g"] = first(grid)
        results["published"] = centre
        results["solved_root"] = false
    elseif mode=="narrow"
        # The published inputs remain the regression data. Score local offsets separately.
        centre = parse(Float64,ARGS[3])
        centre == (n==6 ? .8614354464649371 : .8903705662882018) || error("centre")
        a,b = centre-.0005, centre+.0005
        ra,rb = evaluate(a),evaluate(b)
        ra*rb<0 || error("no bracket")
        evaluate(centre)
        x = a-ra*(b-a)/(rb-ra)
        a<x<b || error("outside bracket")
        rx = evaluate(x)
        if abs(rx)>1.e-10
            left,fl = rx*ra<0 ? (a,ra) : (b,rb)
            x -= rx*(x-left)/(rx-fl)
            a<x<b || error("outside bracket")
            rx = evaluate(x)
        end
        results["bracket"] = [a,b]
        results["g"] = x
        abs(rx)<=1.e-10 || error("imprecise local solve")
    else
        g = parse(Float64,ARGS[3])
        n==6 ? (.86 < g < .862 || error("pilot g")) : (.9431 < g < .9441 || error("same g"))
        evaluate(g)
        results["g"] = g
    end
    open(io -> TOML.print(io,results), joinpath(out,"reference.toml"),"w")
    println("ED_DONE ",mode," ",length(points))
end

solve(parse(Int,ARGS[1]),ARGS[2],ENV["OUT"])

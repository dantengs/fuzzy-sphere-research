import O5Vector
using SparseArrays, Profile, Printf

const N = parse(Int, ARGS[1])
const RATE = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.05

function run_prepare(N)
    ctx = O5Vector.ExactLContext(N)
    t0 = @timed space = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
    println("STAGE build_space wall=$(round(t0.time,digits=2)) allocGiB=$(round(t0.bytes/2^30,digits=3)) dim=$(length(space))"); flush(stdout)
    terms = ctx.terms
    for k in (:density,:gradient,:field)
        t = @timed A = O5Vector.exact_operator(space, space, getproperty(terms,k), 0; key=(:hamiltonian,k))
        t2 = @timed Ar = isreal(A) ? real.(A) : A
        println("STAGE H.$k wall=$(round(t.time,digits=2)) allocGiB=$(round(t.bytes/2^30,digits=3)) nnz=$(nnz(A)) | realcopy allocGiB=$(round(t2.bytes/2^30,digits=3))"); flush(stdout)
    end
    t = @timed C2 = O5Vector.exact_operator(space, space, terms.C2, 0; key=:C2)
    println("STAGE C2 wall=$(round(t.time,digits=2)) allocGiB=$(round(t.bytes/2^30,digits=3)) nnz=$(nnz(C2))"); flush(stdout)
    return nothing
end

frame_loc(fr) = (String(fr.file), fr.line, String(Symbol(fr.func)))

function report_allocs(res)
    agg = Dict{Tuple{String,String},Tuple{Int,Int}}()
    aggtype = Dict{String,Tuple{Int,Int}}()
    totbytes = 0; totcount = 0
    for a in res.allocs
        totbytes += a.size; totcount += 1
        tname = string(a.type)
        c,b = get(aggtype, tname, (0,0)); aggtype[tname] = (c+1, b+a.size)
        inner = "EXTERNAL"; caller = ""
        frames = a.stacktrace
        ni = length(frames)
        found = false
        for i in 1:ni
            (file, line, func) = frame_loc(frames[i])
            if occursin("exact_l.jl", file)
                inner = "$(func)@$(line)"
                if i < ni
                    (f2, l2, fu2) = frame_loc(frames[i+1])
                    caller = occursin("exact_l.jl", f2) ? "$(fu2)@$(l2)" : "$(fu2)"
                end
                found = true
                break
            end
        end
        if !found && ni > 0
            (file, line, func) = frame_loc(frames[1])
            inner = "NOEXACTL:$(func)@$(basename(String(file))):$(line)"
        end
        key = (inner, caller)
        c,b = get(agg, key, (0,0)); agg[key] = (c+1, b+a.size)
    end
    println("TOTAL sampled allocs: count=$totcount bytes=$(round(totbytes/2^30,digits=3)) GiB (sampled; scale by 1/rate)")
    println("--- top 40 by bytes: (innermost exact_l frame | caller) count bytes ---")
    for (k,(c,b)) in sort(collect(agg); by=x->-x[2][2])[1:min(40,end)]
        println(rpad(k[1],46), " <- ", rpad(k[2],34), " n=", rpad(c,9), " bytes=", b)
    end
    println("--- top 25 by type ---")
    for (k,(c,b)) in sort(collect(aggtype); by=x->-x[2][2])[1:min(25,end)]
        println(rpad(k,60), " n=", rpad(c,9), " bytes=", b)
    end
    return nothing
end

run_prepare(4)
GC.gc(true)
println("===== measured stages N=$N threads=$(Threads.nthreads()) =====")
run_prepare(N)
GC.gc(true)
println("===== Profile.Allocs sample_rate=$RATE =====")
Profile.Allocs.clear()
ctx = O5Vector.ExactLContext(N)
Profile.Allocs.@profile sample_rate=RATE O5Vector.prepare_exact_l(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
report_allocs(Profile.Allocs.fetch())

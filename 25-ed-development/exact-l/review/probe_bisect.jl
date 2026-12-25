
repo, outfile = ARGS[1], ARGS[2]
include(joinpath(repo,"scripts","load.jl"))
using O5Vector, LinearAlgebra, SparseArrays, SHA
BLAS.set_num_threads(1)
dig(buf) = bytes2hex(sha256(take!(buf)))
function vdigest(v::Vector{Float64})
    buf=IOBuffer(); write(buf,Int64(length(v))); for x in v; write(buf,x); end; dig(buf)
end
function mdigest(M)
    buf=IOBuffer(); write(buf,Int64(size(M,1))); write(buf,Int64(size(M,2))); for x in M; write(buf,x); end; dig(buf)
end
function matdigest(A)
    I,J,V = findnz(A)
    ord = sortperm(collect(zip(J,I)))
    buf = IOBuffer()
    write(buf, Int64(size(A,1))); write(buf, Int64(size(A,2)))
    for k in ord
        write(buf, Int64(I[k])); write(buf, Int64(J[k])); write(buf, V[k])
    end
    dig(buf)
end
function ctxdigests(ctx)
    orb = ctx.orbit
    io = IOBuffer()
    # hw digests
    for n in sort(collect(keys(orb.hw)))
        for j in sort(collect(keys(orb.hw[n])))
            println(io,"hw[$n][$j]=$(mdigest(orb.hw[n][j]))")
        end
    end
    # rme digests (sorted by string repr for determinism)
    ks = sort(collect(keys(orb.rmes)), by=string)
    for k in ks
        v = orb.rmes[k]
        println(io,"rme$(string(k))=$(isnothing(v) ? "nothing" : mdigest(v))")
    end
    take!(io)
end
io = open(outfile,"w")
c1, c2 = ExactLContext(4), ExactLContext(4)
p1 = prepare_exact_l(4;L=0,M=0,q1=0,parity=0,context=c1,parallel=false)
p2 = prepare_exact_l(4;L=0,M=0,q1=0,parity=0,context=c2,parallel=false)
println(io,"states_equal=$(p1.space.states==p2.space.states)")
for i in 1:3
    println(io,"term$i ctx1=$(matdigest(p1.family.terms[i])) ctx2=$(matdigest(p2.family.terms[i]))")
end
d1 = ctxdigests(c1); d2 = ctxdigests(c2)
println(io,"cache_digests_equal=$(d1==d2)")
if d1 != d2
    s1=split(String(copy(d1)),'\n'); s2=split(String(copy(d2)),'\n')
    for i in 1:min(length(s1),length(s2))
        s1[i]!=s2[i] && println(io,"FIRSTDIFF line$i: $(s1[i]) VS $(s2[i])")
    end
    println(io,"lens $(length(s1)) vs $(length(s2))")
end
close(io)
println("BISECTDONE")

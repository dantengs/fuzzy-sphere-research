# Replay the *same* FuzzifiED build() from the frozen solver, excluding only
# its command-line entry point. Do not recompute the spectrum here.
include(ex -> ex == :(main(only(ARGS))) ? :(nothing) : ex, joinpath(@__DIR__,"solve.jl"))

function direct(n,x)
    q1,q2,m2 = 0,0,0
    for j in 0:n-1
        y = (x >> (4j)) & 15
        # In FuzzifiED order, bits 0,1,2,3 refer to original f=0,1,3,2.
        q1 += (y&1) - ((y>>2)&1)
        q2 += ((y>>1)&1) - ((y>>3)&1)
        m2 += (2j+1-n)*count_ones(y)
    end
    q1,q2,m2
end

function verify(n)
    c,u,proj = build(n)
    q1 = GetFlavQNDiag(n,4,[1,0,-1,0])
    q2 = GetFlavQNDiag(n,4,[0,1,0,-1],2)
    @assert (q1.name,q2.name,q1.modul,q2.modul)==("Sz1","Sz2",1,1)
    ref = [x for x in 0:((1<<(4n))-1) if count_ones(x)==2n && direct(n,x)==(0,0,0)]
    actual = sort(c.conf)
    @assert actual==ref
    @assert all(count_ones(x)==2n for x in actual)
    mx = [maximum(abs(direct(n,x)[j]) for x in actual) for j in 1:3]
    @assert mx==[0,0,0]
    open("N$n.configs","w") do f
        for x in actual
            println(f,x)
        end
    end
    open("N$n.metrics","w") do f
        println(f,"N=",n,"\ncartan_names=",q1.name,",",q2.name)
        println(f,"modul=",q1.modul,",",q2.modul,"\nconfig_count=",length(actual))
        println(f,"max_abs_q1=",mx[1],"\nmax_abs_q2=",mx[2],"\nmax_abs_2Lz=",mx[3])
        println(f,"full_enumeration_equal=true")
    end
end
verify(3)
verify(5)

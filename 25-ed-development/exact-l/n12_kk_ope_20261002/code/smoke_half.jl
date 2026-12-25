include(joinpath(@__DIR__,"half_runner.jl"))
root=ARGS[1]
for n in (4,6)
    out=joinpath(root,"N$n")
    for args in (["segments",out,"-","2",string(n)],
                 ["block",out,"-","2",string(n),"0"],
                 ["block",out,"-","2",string(n),"1"],
                 ["measure",out,"-","2",string(n)])
        main_half(args)
    end
end
println("HALF_N4_N6_SMOKE_PASS")

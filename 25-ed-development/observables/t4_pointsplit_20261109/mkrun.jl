# small local Tcc run with the blocks ps_run needs: (0,0)L0, (0,0)L2, (0,1)L1
include(raw"X:\research\fuzzy sphere\DQCP\fuzzysphere_template_src\src\Tcc.jl"); using .Tcc, FuzzifiED
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); out = ARGS[2]; g = Dict(5 => 0.8642902899515241, 6 => 0.8614354464649371, 7 => 0.8715829719358338)[N]
run_spectrum(Dict{String,Any}("N"=>N, "g"=>g, "nev"=>40, "out"=>out, "blocks"=>[[0,0,0],[0,0,2],[0,1,1]], "exchange"=>false,
             "native"=>8, "action"=>Threads.nthreads(), "tile"=>32, "tol"=>1e-11))
println("RUN_DONE")

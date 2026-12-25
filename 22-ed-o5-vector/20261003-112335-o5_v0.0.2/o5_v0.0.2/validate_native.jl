include(joinpath(@__DIR__,"run_so3lver.jl"))

out=length(ARGS)>0 ? ARGS[1] : joinpath(@__DIR__,"results","validation")
mkpath(out)
for n in (3,4,6)
    # Complete small blocks validate all multiplicities, including accidental
    # numerical degeneracies that a single-vector Lanczos can miss.
    densepath=joinpath(out,"n$(n)_L0_dense.toml")
    main([densepath,string(n),"0","0","0","0","12","dense","1"])
    blockpath=joinpath(out,"n$(n)_L0_block.toml")
    main([blockpath,string(n),"0","0","0","0","12","krylov","1","16"])
    dense=TOML.parsefile(densepath);block=TOML.parsefile(blockpath)
    k=min(12,dense["dimension"])
    err=maximum(abs.(dense["energies"][1:k].-block["energies"][1:k]))
    err<1e-8 || error("blockLanczos misses the complete lowest window at N=$n: $err")
    receipt=Dict("Norb"=>n,"dimension"=>dense["dimension"],"lowest_states_checked"=>k,
                 "max_energy_error_dense_vs_block"=>err,"status"=>"passed")
    oracle=joinpath(@__DIR__,"oracle","native_n$(n)_k$(n==3 ? 4 : 20).toml")
    if n in (3,4) && isfile(oracle)
        reference=TOML.parsefile(oracle)
        e=maximum(abs.(sort(dense["energies"]).-sort(reference["energies"])))
        e<1e-9 || error("SO3lver/Fock complete spectrum differs")
        receipt["independent_Fock_full_spectrum_error"]=e
    end
    save_atomic(joinpath(out,"audit_n$(n).toml"),receipt)
end

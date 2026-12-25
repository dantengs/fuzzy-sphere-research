include(joinpath(@__DIR__,"..","alpha_0.2.0_forecast_fresh","experiments","dqcp_sector_pipeline.jl"))
output=abspath(ARGS[1]);reference=abspath(ARGS[2])
run_sector("dqcp",4,"scalar",output,-0.7;inline_analysis=false,create_basis=false,phase=:window)
for name in ("scalar","scalar_expanded")
    a=deserialize(joinpath(reference,name*".jls"));b=deserialize(joinpath(output,name*".jls"))
    @assert length(a.E)==length(b.E)
    @assert maximum(abs.(a.E-b.E))<1e-10
    @assert a.guard_states==b.guard_states
    println((name,energy_difference=maximum(abs.(a.E-b.E)),guard_states=b.guard_states))
end

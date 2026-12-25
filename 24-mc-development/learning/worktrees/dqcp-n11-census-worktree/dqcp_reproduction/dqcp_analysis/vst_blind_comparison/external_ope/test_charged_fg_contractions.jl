include(joinpath(@__DIR__,"charged_fg_contractions.jl")); using .ChargedFGContractions
struct L; id::String; state::Vector{ComplexF64}; end
v=L("vac",ComplexF64[1,0]); f=L("F",ComplexF64[0,1]); g=L("G",ComplexF64[0,1])
tie=fg_phase_tie(x->ComplexF64[0,2],x->ComplexF64[2,0],x->ComplexF64[0,2],v,f,g)
@assert tie.phase_tie_error<1e-12
t=ttt_fg_consistency(x->ComplexF64[0,3],x->ComplexF64[0,3],f,g,2.0,1.5,1.5)
@assert abs(t.trace-1)<1e-12 && abs(t.isometric-sqrt(27/20))<1e-12
@assert forbidden_controls_ok([(id="lambda_VVV",value=0im,normalized_solver_residual=0.0),(id="lambda_VSS",value=0im,normalized_solver_residual=0.0),(id="lambda_VST",value=0im,normalized_solver_residual=0.0),(id="lambda_VTT",value=0im,normalized_solver_residual=0.0),(id="lambda_SST",value=0im,normalized_solver_residual=0.0)])
println("PASS synthetic N6-shaped F/G contractions")

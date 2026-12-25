using LinearAlgebra, Random
sync_purge_memory!(args...; kwargs...) = nothing
include(normpath(joinpath(@__DIR__,"..","..","kimi-ds-gemini","packages","FuzzySphereCore","src","solvers.jl")))
println("CASE fallback")
s=project_nullspace_subspace(Matrix(Diagonal([10.0,-1.0])), Matrix(Diagonal([0.0,2.0])); nev=2)
@show s.values s.c2_dev s.null_dim
println("CASE false nonzero Casimir")
H=zeros(3,3); C=Diagonal([0.0,2.0,4.0]); v=[1.0,0.0,1.0]/sqrt(2)
s=solve_nullspace_projected(H,C; target_casimir=2.0,nev=1,v_initial=v)
@show s.values s.c2_dev s.residuals norm(C*s.vectors[:,1]-2s.vectors[:,1])
println("CASE degeneracy")
s=solve_nullspace_projected(Matrix{Float64}(I,3,3),zeros(3,3);nev=3,block_seeds=3)
@show s.values size(s.vectors) s.residuals
println("CASE target above compact window")
H=Diagonal(collect(0.0:13.0)); C=Diagonal(vcat(fill(2.0,13),[0.0]))
s=solve_nullspace_projected(H,C;nev=1)
@show s.values s.c2_dev s.residuals
println("CASE ignored tolerance")
H=Diagonal(collect(1.0:100.0)); C=zeros(100,100)
s=solve_nullspace_projected(H,C;nev=1,m_krylov=1,tol=1e-30)
@show s.values s.residuals
println("CASE wrapper rng")
try solve_symmetry_projected(Matrix{Float64}(I,2,2),zeros(2,2);nev=1) catch e; showerror(stdout,e); println(); end
println("CASE complex Hamiltonian")
try solve_nullspace_projected(ComplexF64[0 im;-im 0],zeros(2,2);nev=1) catch e; showerror(stdout,e); println(); end

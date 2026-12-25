
repo, outdir = ARGS[1], ARGS[2]
mkpath(outdir)
include(joinpath(repo,"scripts","load.jl"))
using FuzzySphereCore, LinearAlgebra, SparseArrays, Random, Printf

hasauto = isdefined(FuzzySphereCore,:_select_orthogonalization)
io = open(joinpath(outdir,"solvers.txt"),"w")

# Selection truth table (modified version only)
if hasauto
    sel = FuzzySphereCore._select_orthogonalization
    BLAS.set_num_threads(4)
    println(io,"sel BLAS4: (4096,32)=$(sel(:auto,4096,32)) (4095,32)=$(sel(:auto,4095,32)) (4096,31)=$(sel(:auto,4096,31)) (100000,32)=$(sel(:auto,100000,32))")
    BLAS.set_num_threads(2)
    println(io,"sel BLAS2: (8192,32)=$(sel(:auto,8192,32)) (8191,32)=$(sel(:auto,8191,32)) (8192,31)=$(sel(:auto,8192,31))")
    BLAS.set_num_threads(1)
    println(io,"sel BLAS1: (8192,32)=$(sel(:auto,8192,32)) (4096,32)=$(sel(:auto,4096,32))")
    println(io,"sel passthrough: mgs=$(sel(:mgs,10^7,64)) block=$(sel(:block,10,1))")
end

# Small n: default / :mgs / :auto must be identical
BLAS.set_num_threads(4)
rng=MersenneTwister(7)
n=300; A=sprand(rng,n,n,0.02); A=A+A'+sparse(30.0I,n,n)
s_mgs=lowest_states(A;nev=6,method=:iterative,orthogonalization=:mgs,tol=1e-11)
s_def=lowest_states(A;nev=6,method=:iterative,tol=1e-11)
println(io,@sprintf("small_def_E=%s", join((@sprintf("%.17e",e) for e in s_def.E),",")))
println(io,"small_def_vs_mgs dE=$(maximum(abs,s_def.E-s_mgs.E)) dV=$(maximum(abs,s_def.V-s_mgs.V))")
if hasauto
    s_auto=lowest_states(A;nev=6,method=:iterative,orthogonalization=:auto,tol=1e-11)
    println(io,"small_auto_resolves=$(s_auto.info.orthogonalization)")
    println(io,"small_auto_vs_mgs dE=$(maximum(abs,s_auto.E-s_mgs.E)) dV=$(maximum(abs,s_auto.V-s_mgs.V))")
end

# Large n, wide block: :auto must resolve :block and match explicit :block
n2=4200; rng2=MersenneTwister(11)
B=sprand(rng2,n2,n2,0.002); B=B+B'+sparse(Diagonal(range(1.0,2.0,n2)))
s_blk=lowest_states(B;nev=8,blocksize=32,method=:iterative,orthogonalization=:block,tol=1e-9)
println(io,"large_block_E0=$(@sprintf("%.17e",s_blk.E[1])) iters=$(s_blk.info.iterations)")
if hasauto
    s_auto2=lowest_states(B;nev=8,blocksize=32,method=:iterative,orthogonalization=:auto,tol=1e-9)
    println(io,"large_auto_resolves=$(s_auto2.info.orthogonalization)")
    println(io,"large_auto_vs_block dE=$(maximum(abs,s_auto2.E-s_blk.E)) dV=$(maximum(abs,s_auto2.V-s_blk.V))")
end
flush(io); close(io)
println("SOLVERDONE")

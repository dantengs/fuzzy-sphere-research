module VerifiedSmallDQCP
using SO5DQCP, LinearAlgebra
include("strict_dense_reference.jl")
using .StrictDenseReference
export solve_small_dqcp

"""
Small-system reference path retaining Gemini's block Hamiltonian and streamed
Casimir Gram, without its seed purification or candidate-energy truncation.
Not an N=11 solver. N<=4 and a pre-allocation dimension guard are intentional.
Run Julia with --threads=1: the imported Gemini block constructor has a confirmed
thread-local-cache race and interactive-pool indexing bug. This wrapper refuses
that unsafe configuration rather than silently certifying one lucky run.
"""
function solve_small_dqcp(N::Int; two_L=0, q1=0, q2=0,
                          u1=1.0, v1=-0.8717, target_casimir=0.0,
                          nev=nothing, parallel=false, max_dimension=256)
    2 <= N <= 4 || throw(ArgumentError("validation reference supports only N=2:4"))
    Threads.nthreads()==1 && Threads.nthreads(:interactive)==0 && Threads.threadid()==1 ||
        throw(ArgumentError("reference requires --threads=1 and main task; Gemini parallel assembly is not validated"))
    s=SO5DQCP.build_sector(N;two_L,q1,q2)
    n=s.dim
    n <= max_dimension || throw(ArgumentError("sector dimension $n exceeds dense limit $max_dimension"))
    V=Matrix{Float64}(I,n,n)
    A=SO5DQCP.BlockAction(s,Float64(u1),Float64(v1);parallel)
    H=hcat((A*view(V,:,j) for j in 1:n)...)
    C=SO5DQCP.project_so5_casimir_subspace(s,V;parallel)
    strict_dense_reference(H,C;target_casimir,nev,max_dimension)
end
end

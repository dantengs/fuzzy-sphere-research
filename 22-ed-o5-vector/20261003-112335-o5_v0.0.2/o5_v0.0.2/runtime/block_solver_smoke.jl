using KrylovKit,LinearAlgebra,Random,TOML
BLAS.set_num_threads(1)
Random.seed!(20261003)
diagonal=vcat(fill(1.,3),fill(2.,2),collect(3.:27.))
A=Diagonal(diagonal)
block=KrylovKit.Block([randn(length(diagonal)) for _ in 1:4])
values,vectors,info=eigsolve(x->A*x,block,5,:SR,
    BlockLanczos(krylovdim=28,maxiter=100,tol=1e-11,qr_tol=1e-13,verbosity=0))
v=hcat(vectors...)
err=maximum(abs.(values[1:5]-[1,1,1,2,2]))
res=maximum(norm(A*v[:,i]-values[i]*v[:,i]) for i in 1:5)
orth=norm(v[:,1:5]'*v[:,1:5]-I)
@assert info.converged>=5 && err<1e-9 && res<1e-9 && orth<1e-9
receipt=Dict("status"=>"PASS","KrylovKit_version"=>string(pkgversion(KrylovKit)),
    "block_size"=>4,"requested"=>5,"reported_converged"=>info.converged,
    "first_eigenvalues"=>values[1:5],"energy_error"=>err,"residual"=>res,
    "orthogonality"=>orth,"numops"=>info.numops,"numiter"=>info.numiter)
open(joinpath(@__DIR__,"block_solver_smoke.toml"),"w") do io;TOML.print(io,receipt);end
println(receipt)

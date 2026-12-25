using FuzzifiED,KrylovKit,LinearAlgebra,Random,TOML
FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=1
BLAS.set_num_threads(1);Random.seed!(20261004)
bs=Basis(Confs(8,[2],[GetNeQNDiag(8)];num_th=1,disp_std=false))
terms=GetPolTerms(4,2,Matrix(Diagonal([1.,1.31]));fld_m=[.1,.4,1.2,2.7])
op=OpMat{Float64}(Operator(bs,terms);num_th=1,disp_std=false)
reference=eigvals(Hermitian(Matrix(op)))
values,vectors,info=eigsolve(x->*(op,x;num_th=1),
    KrylovKit.Block([randn(bs.dim) for _ in 1:4]),4,:SR,
    BlockLanczos(krylovdim=20,maxiter=100,tol=1e-11,qr_tol=1e-13,verbosity=0))
v=hcat(vectors...)
err=maximum(abs.(values-reference[1:length(values)]))
res=maximum(norm(op*v[:,i]-values[i]*v[:,i]) for i in eachindex(values))
orth=norm(v'*v-I)
@assert info.converged>=4 && err<1e-9 && res<1e-9 && orth<1e-9
receipt=Dict("status"=>"PASS","dimension"=>bs.dim,"block_size"=>4,"requested"=>4,
    "returned"=>length(values),"reported_converged"=>info.converged,"energies"=>values,
    "energy_error"=>err,"direct_native_residual"=>res,"orthogonality"=>orth,
    "numops"=>info.numops,"numiter"=>info.numiter)
open(joinpath(@__DIR__,"block_native_smoke.toml"),"w") do io;TOML.print(io,receipt);end
println(receipt)

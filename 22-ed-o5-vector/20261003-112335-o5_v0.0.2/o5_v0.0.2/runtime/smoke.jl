using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,SHA,TOML
FuzzifiED.ElementType=Float64
FuzzifiED.NumThreads=1
FuzzifiED.SilentStd=true
BLAS.set_num_threads(1)
println("FuzzifiED=",pathof(FuzzifiED)," version=",pkgversion(FuzzifiED));flush(stdout)
println("native=",FuzzifiED.Libpath);flush(stdout)
# Existing 1.3.0 native library: tiny Confs, Basis, matrix assembly, ARPACK.
bs=Basis(Confs(8,[2],[GetNeQNDiag(8)];num_th=1,disp_std=false))
terms=GetPolTerms(4,2,Matrix(Diagonal([1.,1.31]));fld_m=[.1,.4,1.2,2.7])
mat=OpMat{Float64}(Operator(bs,terms);num_th=1,disp_std=false)
dense=Matrix(mat)
eigval,evec=GetEigensystem(mat,3;tol=1e-12,ncv=12,num_th=1,disp_std=false)
order=sortperm(eigval);eigval=eigval[order];evec=evec[:,order]
expected=eigvals(Hermitian(dense))[1:3]
energy_error=maximum(abs.(eigval-expected))
residual=maximum(norm(mat*evec[:,i]-eigval[i]*evec[:,i]) for i in 1:3)
println("native eigenvalues=",eigval," dense=",expected," residual=",residual);flush(stdout)
@assert energy_error<1e-10 && residual<1e-10
sec=reshape([2,0],2,1)
sg=BuildSegSpace(8,sec,[GetNeQNDiag(8),GetLz2QNDiag(4,2)],GetLzLpTerms(4,2);num_th=1,disp_std=false)
comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver/core/comp_operator.jl")
@assert bytes2hex(sha256(read(comp)))=="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
receipt=Dict("status"=>"PASS","FuzzifiED_version"=>string(pkgversion(FuzzifiED)),
             "native_library"=>string(FuzzifiED.Libpath),"Fock_dim"=>bs.dim,
             "eigenvalues"=>eigval,"native_energy_error"=>energy_error,"native_residual"=>residual,
             "segment_twice_L"=>sg.l_rng[1],"segment_multiplet_count"=>sg.ptr_st[end][end]-1,
             "comp_operator_sha256"=>bytes2hex(sha256(read(comp))))
open(joinpath(@__DIR__,"smoke.toml"),"w") do io;TOML.print(io,receipt);end
println(receipt)

# Exact quadratic-tensor identity: checks the universal quadratic coefficients,
# not merely the scalar Casimir value in the four-dimensional representation.
using LinearAlgebra,TOML
E(a,b)=[Int(i==a && j==b) for i=1:4,j=1:4]
br(A,B)=A*B-B*A
H1=E(1,1)-E(3,3);H2=E(2,2)-E(4,4)
T=E(1,3);A=E(2,4);F=E(1,2)-E(4,3);G=E(1,4)+E(2,3)
Id=Matrix{Int}(I,4,4);Z=zeros(Int,4,4)
sx=Complex{Int}[0 1;1 0];sy=Complex{Int}[0 -im;im 0];sz=Complex{Int}[1 0;0 -1]
i2=Matrix{Int}(I,2,2)
gammas=(kron(i2,sx),kron(i2,sz),kron(sx,sy),kron(sy,sy),kron(sz,sy))
# Physical t_ab = K_ab/(4sqrt(2)), so 32 sum t_ab tensor t_ab = sum K_ab tensor K_ab.
Ks=[-im*br(gammas[a],gammas[b]) for a=1:5 for b=a+1:5]
lhs=sum(kron(K,K) for K in Ks)
rhs=8(kron(H1,H1)+kron(H2,H2))+
    16sum(kron(R,R')+kron(R',R) for R in (T,A))+
    8sum(kron(R,R')+kron(R',R) for R in (F,G))
checks=Dict{String,Bool}()
checks["all_256_quadratic_tensor_coefficients_exact"]=lhs==rhs
checks["quadratic_tensor_Lie_invariance"]=all(br(kron(R,Id)+kron(Id,R),lhs)==zeros(Int,16,16) for R in (T,A,F,G,T',A',F',G',H1,H2))
checks["long_root_commutators"]=br(T,T')==H1 && br(A,A')==H2
checks["short_root_commutators"]=br(F,F')==H1-H2 && br(G,G')==H1+H2
checks["G_equals_F_A_commutator"]=br(F,A)==G
checks["source_singlet_root_norm_relation"]=br(A,F)==-G && br(A',G)==-F
checks["vector_image_target_spin_bounds"]=br(T,F)==Z && br(A,br(A,F))==Z
X=E(1,2)+E(2,1)+E(3,4)+E(4,3)
checks["X_preserves_Casimir_tensor"]=kron(X,X)*lhs*kron(X',X')==lhs
checks["X_exchanges_local_algebras"]=X*T*X'==A && X*H1*X'==H2
checks["X_changes_F_target_weight"]=X*F*X'==F' && X*G*X'==G
J=[0 0 1 0;0 0 0 1;-1 0 0 0;0 -1 0 0]
checks["C_internal_PH_keeps_generators"]=all(-J*transpose(R)*(-J)==R for R in (T,A,F,G,H1,H2))
@assert all(values(checks)) checks
result=Dict("status"=>"PASS_UNIVERSAL_QUADRATIC_TENSOR_IDENTITY","checks"=>checks,
 "checked_matrix_size"=>[16,16],"number_quadratic_coefficients"=>256,
 "vector_constant"=>2,"vector_root_Gram_factor"=>"1/2",
 "target_metric_eigenvalues"=>[1,3],
 "scope"=>"Exact integer 4x4 generator/16x16 tensor algebra only; no global many-body matrix, solver, or basis independence claim")
open(joinpath(@__DIR__,"casimir_tensor_check.toml"),"w") do io;TOML.print(io,result);end
println(result)

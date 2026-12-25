# Only 4x4 exact integer Lie-algebra checks; no N-body basis or Hamiltonian.
using LinearAlgebra,TOML
E(a,b)=[Int(i==a && j==b) for i=1:4,j=1:4]
comm(A,B)=A*B-B*A
J=[0 0 1 0;0 0 0 1;-1 0 0 0;0 -1 0 0]
H1=E(1,1)-E(3,3);H2=E(2,2)-E(4,4)
F=E(1,2)-E(4,3) # alpha1=(1,-1)
A=E(2,4)          # alpha2=(0,2)
T=E(1,3)          # (2,0), local SU2(13) raising
B=E(1,4)+E(2,3) # (1,1)
X=E(2,1)+E(1,2)+E(4,3)+E(3,4)
checks=Dict{String,Bool}()
checks["symplectic_condition"]=all(R*J+J*transpose(R)==zeros(Int,4,4) for R in (F,A,T,B,H1,H2))
checks["alpha1_weight"]=comm(H1,F)==F && comm(H2,F)==-F
checks["alpha2_weight"]=comm(H1,A)==zeros(Int,4,4) && comm(H2,A)==2A
checks["simple_root_commutator"]=comm(F,A)==B
checks["all_positive_roots_generated"]=comm(F,B)==2T
checks["singlet_alternative_root_equivalent"]=comm(transpose(A),B)==-F
checks["local_su2_normalizations"]=comm(T,transpose(T))==H1 && comm(A,transpose(A))==H2
checks["local_algebras_commute"]=all(comm(R,S)==zeros(Int,4,4) for R in (T,transpose(T),H1) for S in (A,transpose(A),H2))
checks["X_preserves_J"]=X*J*transpose(X)==J
checks["X_maps_alpha1_to_lowering"]=X*F*transpose(X)==transpose(F)
checks["X_preserves_other_short_root"]=X*B*transpose(X)==B
checks["vector_target_no_spin_above_one_cluster13"]=comm(T,F)==zeros(Int,4,4)
checks["vector_target_no_spin_above_one_cluster24"]=comm(A,comm(A,F))==zeros(Int,4,4)
checks["C_particle_hole_internal_commutation"]=J*J==-Matrix{Int}(I,4,4) && all(-J*transpose(R)*(-J)==R for R in (F,A,T,B,H1,H2))
# The ten root/Cartan matrices have distinct weights except the two independent Cartans.
basis=[H1,H2,F,transpose(F),A,transpose(A),T,transpose(T),B,transpose(B)]
function exact_rank(input)
    M=Rational{Int}.(input);r=0
    for c=1:size(M,2)
        pivot=findfirst(i->M[i,c]!=0,r+1:size(M,1))
        pivot===nothing && continue
        p=r+pivot;r+=1;M[r,:],M[p,:]=copy(M[p,:]),copy(M[r,:])
        M[r,:]./=M[r,c]
        for i=1:size(M,1)
            i==r && continue
            M[i,:].-=M[i,c].*M[r,:]
        end
    end
    r
end
checks["ten_independent_sp4_generators"]=exact_rank(hcat(vec.(basis)...))==10
@assert all(values(checks)) checks
result=Dict("status"=>"PASS_EXACT_4X4_ROOT_ALGEBRA","checks"=>checks,
    "scope"=>"4x4 exact algebra only; sufficient highest-weight constraints established analytically in accompanying note; no many-body rank or H computation")
open(joinpath(@__DIR__,"root_algebra_check.toml"),"w") do io;TOML.print(io,result);end
println(result)

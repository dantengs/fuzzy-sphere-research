using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerCD8.jl"))
using .FourTowerCD8

check(condition, label) = condition || error("compact C/D8 gate failed: $label")

r4=validate_n4_cd8()
check(r4.dimension==26, "N4 exact-L dimension")
check(r4.target_dimension==9, "N4 C+ W+++ dimension")
check(r4.generator_relative<1e-12, "N4 global-Fock generator equality")
check(r4.group_residual<1e-12, "N4 group relations")
check(r4.hamiltonian_commutator<1e-12, "N4 Hden/Hpair commutators")
check(r4.isometry_gram<1e-12, "N4 compact isometry")
s4=FourTowerCD8.FourTowerDQCP.build_sector(4)
p4=compact_projector(build_cd8(s4)); u4=orbit_isometry(p4)
q4=hcat((lift(u4, [j==k ? 1.0 : 0.0 for j in 1:u4.compact_dimension])
         for k in 1:u4.compact_dimension)...)
projected4=hcat((p4*[j==k ? 1.0 : 0.0 for j in 1:s4.dim] for k in 1:s4.dim)...)
check(norm(q4*q4'-projected4)<1e-12, "N4 orbit isometry versus explicit projector")

r6=validate_n6_cd8()
check(r6.dimension==556, "N6 exact-L dimension")
check(r6.target_dimension==75, "N6 C+ W+++ dimension")
check(r6.generator_relative<1e-12, "N6 global-Fock generator equality")
check(r6.group_residual<1e-12, "N6 group relations")
check(r6.hamiltonian_commutator<1e-12, "N6 Hden/Hpair commutators")
check(r6.isometry_gram<1e-12, "N6 compact isometry")

# This gate intentionally builds channels/actions only: no N8 packed H, CSC,
# dense matrix, or global Utree is needed to stress the alpha routing.
s8=FourTowerCD8.FourTowerDQCP.build_sector(8;build_tasks=false)
a8=build_cd8(s8); p8=compact_projector(a8)
v=[sin(0.113i)+cos(0.071i*i) for i in 1:s8.dim]; v./=norm(v)
C,X1,X2,X=a8.C,a8.X1,a8.X2,a8.X
group8=maximum((norm(C*(C*v)-v),norm(X1*(X1*v)-v),norm(X2*(X2*v)-v),
                norm(X*(X*v)-v),norm(X*(X1*(X*v))-X2*v),norm(C*(X1*v)-X1*(C*v))))
check(s8.dim==26452, "N8 exact-L dimension")
check(projector_rank(p8)==1995, "N8 C+ W+++ character rank")
check(group8<1e-12, "N8 alpha-routed group relations")
check(norm(p8*(p8*v)-p8*v)<1e-12, "N8 matrix-free projector idempotency")
u8=orbit_isometry(p8); z=[sin(0.173i) for i in 1:u8.compact_dimension]
check(u8.compact_dimension==1995, "N8 orbit-isometry dimension")
check(abs(dot(z,z)-dot(lift(u8,z),lift(u8,z)))<1e-11, "N8 lift isometry")
check(norm(restrict(u8,lift(u8,z))-z)<1e-11, "N8 restrict/lift identity")

println("FOUR_TOWER_CD8_TESTS_PASSED")

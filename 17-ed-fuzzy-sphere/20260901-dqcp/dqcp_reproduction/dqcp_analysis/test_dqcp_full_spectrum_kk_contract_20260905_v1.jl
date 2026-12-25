using Test
include(joinpath(@__DIR__, "dqcp_full_spectrum_kk_contract_20260905_v1.jl"))
@test full_kk_we_weight_20260905_v1(4,3) == 7/4
@test full_kk_we_weight_20260905_v1(4,5) == 11/5
@test full_kk_check_thresholds_20260905_v1([0.05,0.2,0.4,0.8],(1,2,3))
@test_throws ErrorException full_kk_check_thresholds_20260905_v1([-0.2],(1,1,1))
@test full_kk_evidence_20260905_v1((0.9,0.9,0.9),0.01,(1,1,1);
    cutoff_closed=true,hermiticity_error=0).classification == "K_primary_subspace_supported"
@test_throws ErrorException full_kk_evidence_20260905_v1((0.2,0.1,0.3),1.0,(1,1,1);
    cutoff_closed=true,hermiticity_error=0)
levels=[(state_index=i,energy=Float64(i),ell=0,l2=0.0,c2=0.0,h_residual=1e-10,
    l2_residual=1e-10,c2_residual=1e-10,state=ComplexF64[j==i for j in 1:3]) for i in 1:2]
payload=(schema_version=1,model_id=FULL_KK_MODEL_20260905_V1,cache_kind="zero_generalized",
    nm=5,nf=4,ne=10,u0=1.0,v0=-0.8,sector=(particle_hole=1,cartan_x1=1,cartan_x2=1,
    exchange_x=1,rotation_y=1),basis_dim=3,state_count=2,max_h_residual=1e-10,
    max_l2_residual=1e-10,max_c2_residual=1e-10,max_state_norm_error=0.0,levels=levels)
@test full_kk_validate_cache_identity_20260905_v1(payload,5,(1,1,1,1,1),3,-0.8).orthogonality_error==0
@test_throws ErrorException full_kk_validate_cache_identity_20260905_v1(
    merge(payload,(nf=6,)),5,(1,1,1,1,1),3,-0.8)
bad_levels=copy(levels);bad_levels[2]=merge(bad_levels[2],(state=copy(bad_levels[1].state),))
@test_throws ErrorException full_kk_validate_cache_identity_20260905_v1(
    merge(payload,(levels=bad_levels,)),5,(1,1,1,1,1),3,-0.8)
nonorthogonal = [1.0 0.04; 0.0 sqrt(1 - 0.04^2); 0.0 0.0]
orthonormal, before, after = full_kk_lowdin_orthonormalize_20260905_v1(nonorthogonal)
@test before > 1e-2
@test after <= 1e-12
@test maximum(abs.(orthonormal' * orthonormal - I)) <= 1e-12
@test full_kk_value_blocks_20260905_v1([0.0,1e-10,1.0,1.0+1e-8],1e-7) == [1:2,3:4]
@test_throws ErrorException full_kk_value_blocks_20260905_v1([1.0,0.0],1e-7)

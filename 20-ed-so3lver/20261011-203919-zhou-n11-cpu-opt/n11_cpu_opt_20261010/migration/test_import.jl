#!/usr/bin/env julia
# Contract-only tests with a two-dimensional explicit fixture. Actual N4/N6
# physics gates are separate; this fixture never authorizes N11 checkpoint reuse.
using Test,Serialization,SHA,TOML,LinearAlgebra
include(joinpath(@__DIR__,"CheckpointImport.jl"))
using .CheckpointImport
length(ARGS)<=1||error("test_import.jl [OUTPUT_TOML]")
!isempty(ARGS)&&ispath(ARGS[1])&&error("Refusing existing import-contract receipt")
sha(p)=open(io->bytes2hex(sha256(io)),p)
function toml(path,d)
    open(path,"w") do io;TOML.print(io,d;sorted=true);end
end
function fixture(root)
    checkpoint=joinpath(root,"target.ckpt");mkpath(checkpoint)
    profile=joinpath(root,"profile.toml");oldprofile=joinpath(root,"old_profile.toml");write(profile,"N = 4\ng = 0.95\n");write(oldprofile,"N = 4\ng = 0.95\n# original producer\n")
    run=repeat("1",64);basis=repeat("2",64);package=repeat("3",64);oldcode=repeat("4",64);runner=repeat("5",64);code=repeat("6",64)
    semantic=(N=4,g=.95,source_run_sha=run,basis_sha=basis,package_sha=package,solver_contract="two_dimensional_explicit_test_fixture")
    policy=(action_threads=1,julia_threads=1)
    acceptance_path=joinpath(root,"acceptance.toml")
    acceptance_data=Dict("schema"=>"n11-cpu-opt-acceptance-v1","status"=>"passed","checkpoint_reuse_authorized"=>true,"candidate_code_sha256"=>code,"semantic_sha256"=>semantic_sha(semantic),"source_run_sha256"=>run,"basis_sha256"=>basis,"accepted_producer_code_sha256"=>[oldcode],"accepted_producer_profile_sha256"=>[sha(oldprofile)],"accepted_producer_runner_sha256"=>[runner],"test_scope_only"=>"2x2 contract fixture; not N4 physics or N11 reuse")
    toml(acceptance_path,acceptance_data)
    p=Dict("N"=>4,"g"=>.95,"source_run_sha256"=>run,"basis_sha256"=>basis,"source_root"=>root,"output_root"=>root,"import_acceptance_manifest"=>acceptance_path)
    q=(E=[1.,2.],V=Matrix{Float64}(I,2,2),dim=2,d=(C2=[0.,0.],rh=[0.,0.],rc=[0.,0.],orthogonality=0.),requested=2,required_energy=10.,guard_energy=10.,converged=2,
       a=0,b=0,l=1,profile_sha=sha(oldprofile),code_sha=oldcode,runner_sha=runner,package_sha=package,source_run_sha=run,basis_sha=basis,status="guarded_lowest_window",provenance="exact_dense_all_eigenvalues",independent_seed=99872,independent_converged=2,independent_provenance="exact_dense_all_eigenvalues",independent_max_energy_error=0.,independent_min_subspace_singular_value=1.,independent_max_H_residual=0.,independent_max_C2_residual=0.,independent_orthogonality=0.)
    payload=joinpath(checkpoint,"payload.jls");open(io->serialize(io,q),payload,"w");payload_sha=sha(payload);write(joinpath(checkpoint,"sha256.txt"),payload_sha*"\n")
    record=(;(k=>getproperty(q,k) for k in propertynames(q) if k!=:V)...)
    index=joinpath(checkpoint,"index.jls");envelope=(payload_sha=payload_sha,record=record,vector_shape=(2,2),vector_type="Float64")
    open(io->serialize(io,envelope),index,"w");write(joinpath(checkpoint,"index.sha256.txt"),sha(index)*"\n")
    receipt=Dict("schema"=>"zhou-semantic-checkpoint-import-v1","kind"=>"target","payload_sha256"=>payload_sha,"index_sha256"=>sha(index),"acceptance_manifest_sha256"=>sha(acceptance_path),"semantic_sha256"=>semantic_sha(semantic),"semantic_identity"=>CheckpointImport.plain(semantic),"producer_semantic_identity"=>CheckpointImport.plain(semantic),"consumer_code_sha256"=>code,"consumer_profile_sha256"=>sha(profile),"consumer_execution_policy"=>CheckpointImport.plain(policy),"producer_code_sha256"=>oldcode,"producer_profile_sha256"=>sha(oldprofile),"producer_runner_sha256"=>runner,"producer_package_sha256"=>package,"validation_status"=>"passed_import_target_contract")
    receipt_path=joinpath(checkpoint,"import_receipt.toml");toml(receipt_path,receipt)
    (;checkpoint,profile,p,q,record,envelope,index,receipt,receipt_path,semantic,policy,code,payload_sha,acceptance_path)
end
function verify(f;record=f.record)
    verify_import_receipt(f.checkpoint,record,f.p,f.profile;kind="target",semantic_identity=f.semantic,execution_policy=f.policy,code_sha=f.code,verified_payload_sha=f.payload_sha)
end
mktempdir() do root
    @testset "import immutable metadata and producer identity" begin
        f=fixture(joinpath(root,"positive"))
        @test validate_record(f.q,"target";full_vectors=true)
        @test verify(f)
        @test verify(f) # warm payload cache
        index_before=read(f.index);bad=merge(f.envelope,(record=merge(f.record,(E=[1.,9.],)),))
        open(io->serialize(io,bad),f.index,"w");write(joinpath(f.checkpoint,"index.sha256.txt"),sha(f.index)*"\n")
        @test_throws ErrorException verify(f;record=bad.record)
        write(f.index,index_before);write(joinpath(f.checkpoint,"index.sha256.txt"),sha(f.index)*"\n")
        @test verify(f)
        @test_throws ErrorException validate_record(merge(f.q,(independent_seed=123,)),"target")
        @test_throws ErrorException validate_record(merge(f.q,(independent_provenance="filtered_C2_subspace",)),"target")
        @test_throws ErrorException validate_record(merge(f.q,(V=[1. 1.;0. 0.],)),"target";full_vectors=true)
        @test_throws ErrorException validate_record(merge(f.q,(d=merge(f.q.d,(rh=[0.,1e-3],)),)),"target")
        # The immutable old producer metadata is required, not rewritten to code.
        @test_throws ErrorException verify(f;record=merge(f.record,(code_sha=f.code,)))
        original=copy(f.receipt);wrong=copy(original);wrong["validation_status"]="passed_import_attempt_requires_guard";toml(f.receipt_path,wrong)
        @test_throws ErrorException verify(f)
        toml(f.receipt_path,original)
        @test verify(f)
        gate=TOML.parsefile(f.acceptance_path);gate["checkpoint_reuse_authorized"]=false;toml(f.acceptance_path,gate)
        @test_throws ErrorException verify(f)
    end
end
println("IMPORT_CONTRACT_TESTS_PASS")
if !isempty(ARGS)
    out=abspath(ARGS[1]);mkpath(dirname(out))
    helper_sha=sha(joinpath(@__DIR__,"CheckpointImport.jl"));test_sha=sha(@__FILE__)
    toml(out,Dict("status"=>"import_contract_tests_pass","status_detail"=>"all_13_contract_tests_passed","helper_sha"=>helper_sha,"test_sha"=>test_sha,"helper_sha256"=>helper_sha,"test_sha256"=>test_sha,"contract_tests"=>13,"scope"=>"synthetic_2x2_contract_only_not_physics","warm_cache_index_mutation_rejected"=>true,"independent_seed_provenance_rejected"=>true))
end

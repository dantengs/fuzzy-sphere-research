using Test,Serialization,SHA,TOML
module Integers
include(joinpath(@__DIR__,"run_tuned_spectrum.jl"))
end
module Half
include(joinpath(@__DIR__,"half_tuned.jl"))
end
function main(args)
 length(args)==5||error("N NEW_INTEGER OLD_INTEGER NEW_HALF OLD_HALF")
 n=parse(Int,args[1]);integer=abspath(args[2]);oldinteger=abspath(args[3]);half=abspath(args[4]);oldhalf=abspath(args[5])
 newrun=Integers.source_payload(joinpath(integer,"run.ckpt")).meta
 oldrun=Integers.source_payload(joinpath(oldinteger,"run.ckpt")).meta
 @test newrun.g==.95&&oldrun.g==.9437
 @test newrun.package_sha==Integers.OPT_PACKAGE
 @test Integers.sha_file(joinpath(integer,"segment_spaces.ckpt","payload.jls"))==Integers.sha_file(joinpath(oldinteger,"segment_spaces.ckpt","payload.jls"))
 basis=Integers.source_payload(joinpath(integer,"segment_spaces.ckpt"))
 @test basis.meta==newrun.basis_origin.original_segment_meta
 @test basis.meta.runner_sha==Integers.OLD_RUNNER&&newrun.runner_sha!=Integers.OLD_RUNNER
 params=Integers.parse_settings([string(n),".9437","24",integer,oldinteger,string(Threads.nthreads())])
 @test_throws ErrorException Integers.checked_load(joinpath(integer,"run.ckpt"),params.meta)
 @test_throws ErrorException Half.metadata(oldhalf,n,.9437,integer)
 @test_throws ErrorException Integers.parse_settings(["12",".9753477137817606","24","unused","unused",string(Threads.nthreads())])
 counts=Dict{String,Any}()
 for (a,b,l) in vcat([(0,0,l) for l in 0:3],[(0,1,l) for l in 0:2])
  key="s$(a)_s$(b)_L$l";base=joinpath(integer,"blocks",key)
  e=Integers.source_payload(joinpath(base,"eig.ckpt"));r=Integers.source_payload(joinpath(base,"result_h.ckpt"))
  f=joinpath(base,"eig.ckpt","index.jls");i=open(deserialize,f)
  @test e.meta.run==i.meta.run==r.meta.run==newrun
  @test e.actual_requested==i.actual_requested==r.actual_requested
  @test length(e.energy)>=e.actual_requested>=min(newrun.nev,e.dim)
  @test length(e.energy)==e.dim||e.boundary_gap>1e-6
  @test maximum(x.rh for x in r.rows)<=1e-6&&maximum(x.rc for x in r.rows)<=1e-6
  counts[key]=Dict("actual_requested"=>e.actual_requested,"returned"=>length(e.energy),"dimension"=>e.dim)
 end
 old0=Integers.source_payload(joinpath(oldinteger,"blocks","s0_s0_L0","eig.ckpt"))
 new0=Integers.source_payload(joinpath(integer,"blocks","s0_s0_L0","eig.ckpt"))
 @test abs(old0.energy[1]-new0.energy[1])>1e-5
 hm=Half.metadata(oldhalf,n,.95,integer);Half.LEGACY_BASIS_ROOT[]=oldhalf
 for ell in 0:1
  p=Half.checked_checkpoint(joinpath(half,"blocks","L$ell","eig.ckpt"),hm,"eig";ell,expected_dim=Half.DIMS[n][ell+1])
  old=Half.checked_source_payload(joinpath(oldhalf,"blocks","L$ell","eig.ckpt"))
  @test p.meta.g==.95&&old.meta.g==.9437
  @test abs(p.energy[1]-old.energy[1])>1e-5
 end
 report=TOML.parsefile(joinpath(half,"paper_phi_phi_J.toml"))
 @test report["g"]==.95&&!report["old_eigenstates_imported"]
 @test report["source_run_sha256"]==Integers.sha_file(joinpath(integer,"run.ckpt","payload.jls"))
 @test report["signed_conjugacy_error"]<=1e-7
 @test abs(report["density_normalization"]-Half.DENOM_R2_1[n]/n)>1e-12
 # Construct a stale-g normalization witness; reject before touching completed output.
 stale=Dict("N"=>n,"g"=>.9437,"radius_squared"=>n,"density_normalization"=>Half.DENOM_R2_1[n]/n)
 f=joinpath(half,"rejected_old_g_normalization.toml");open(io->TOML.print(io,stale),f,"w")
 @test_throws ErrorException Half.measure_stage(half,hm,f)
 summary=Dict("status"=>"passed","N"=>n,"new_g"=>.95,"old_g"=>.9437,"basis_payload_unchanged"=>true,"old_g_eigen_and_normalization_rejected"=>true,
  "new_integer_ground"=>new0.energy[1],"old_integer_ground"=>old0.energy[1],"blocks"=>counts,"f_phi_phi_J"=>report["f_phi_phi_J"],"f_phi_phi_T"=>report["f_phi_phi_T"],
  "producer_sha"=>Integers.sha_file(joinpath(@__DIR__,"run_tuned_spectrum.jl")),"half_sha"=>Integers.sha_file(joinpath(@__DIR__,"half_tuned.jl")))
 f=joinpath(half,"new_g_tests.toml");open(io->TOML.print(io,summary;sorted=true),f,"w")
 println("NEW_G_TESTS_PASS N=",n)
end
main(ARGS)

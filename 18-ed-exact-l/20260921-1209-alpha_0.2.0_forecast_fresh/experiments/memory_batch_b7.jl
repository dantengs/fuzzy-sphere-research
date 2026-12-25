using Test
include("n8_pipeline.jl")
BLAS.set_num_threads(1)
function check(refpath,out,N)
    mkpath(out);ref=deserialize(refpath)
    s=SO5DQCP.build_sector(N);U=SO5DQCP.compact_isometry(s)
    family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel=true)
    A=at(family,-0.8904);cache=SpectrumCache(family)
    states=StateSet(ref.E,ref.V,zeros(length(ref.E));info=(absolute_residuals=zeros(length(ref.E)),))
    cache.states[-0.8904]=states
    cutoff=ref.E[10]
    owned=cached_window(cache,-0.8904,cutoff)
    borrowed=cached_window(cache,-0.8904,cutoff;borrow_vectors=true)
    @test parent(borrowed.V)===states.V && owned.V !== states.V
    @test owned.E==borrowed.E && owned.V==borrowed.V && owned.info==borrowed.info
    @test borrowed.info.guard_states>=2
    C=IsometryAction(SO5DQCP.so5_casimir(s;parallel=true),U)
    a=labelled(owned,C,A);b=labelled(borrowed,C,A)
    @test a.E≈b.E && a.C2≈b.C2
    @test borrowed.V==owned.V # labelling must not rotate the cached parent
    @test cache.states[-0.8904]===states && length(cache.states)==1
    spectrum=joinpath(out,"roundtrip_states.jls")
    serialize(spectrum,(states=b,guard_states=borrowed.info.guard_states,theta=-0.8904,N=N))
    restored=deserialize(spectrum)
    @test restored.states.V==b.V && restored.states.E==b.E
    x=copy(ref.V[:,1]);truth=norm(apply(A,x))^2
    values=bounded_map(1:4;workers=2) do i
        norm(apply(action_workspace(A),x))^2+i
    end
    @test values≈truth.+collect(1:4)
    angular=FuzzySphereCore.AngularMomentum
    SO5DQCP.pandya_coefficients(N,2*(N-1))
    before=(length(angular._CG),length(angular._SIXJ))
    coeffs,residual=SO5DQCP.pandya_coefficients(N,2*(N-1))
    after=(length(angular._CG),length(angular._SIXJ))
    @test before==after && residual<1e-12
    @test !isdefined(SO5DQCP,:_PAIR_CREATE_SHARDS)
    r=Dict("N"=>N,"M14_owned_allocated_bytes"=>@allocated(cached_window(cache,-0.8904,cutoff)),
        "M14_borrowed_allocated_bytes"=>@allocated(cached_window(cache,-0.8904,cutoff;borrow_vectors=true)),
        "M14_energy_error"=>maximum(abs,a.E-b.E),"guard_states"=>borrowed.info.guard_states,
        "M15_same_parameter_cache_entries"=>length(cache.states),"M17_serialization_roundtrip_exact"=>true,
        "M18_ordered_results_error"=>maximum(abs,values.-(truth.+collect(1:4))),
        "M20_angular_entries_before"=>collect(before),"M20_angular_entries_after"=>collect(after),
        "M21_shard_cache_present"=>false,"M28_Pandya_reconstruction_error"=>residual,
        "scope"=>"M14 copy removed; M15/M17/M20 deferred; M18 ordered retention is API contract; M21/M28 newer-branch mechanisms absent")
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @test r["M14_borrowed_allocated_bytes"]<r["M14_owned_allocated_bytes"]
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)

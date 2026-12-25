using Test
include("n8_pipeline.jl")
include("memory_reference_small_k.jl")
BLAS.set_num_threads(1)
function record(out,name,r)
    open(joinpath(out,name*".toml"),"w") do io;TOML.print(io,r;sorted=true);end
    println(name);TOML.print(stdout,r;sorted=true);flush(stdout)
end
function check(refpath,out,N)
    mkpath(out);ref=deserialize(refpath)
    prepare,theta=model_preparation("dqcp",N)
    specs=((0,false),(1,false),(2,false),(0,true))
    shared=[prepare(L;vector) for (L,vector) in specs]
    separate=[first(model_preparation("dqcp",N))(L;vector) for (L,vector) in specs]
    @test all(p.space.transition_sector.tower === shared[1].space.transition_sector.tower for p in shared)
    rng=MersenneTwister(37);herr=0.;cerr=0.
    for (a,b) in zip(shared,separate)
        @test a.space.channels==b.space.channels && size(a.U)==size(b.U)
        x=randn(rng,size(a.U,2));x/=norm(x)
        herr=max(herr,norm(apply(at(a.family,theta),x)-apply(at(b.family,theta),x)))
        cerr=max(cerr,norm(apply(a.observables.C2,x)-apply(b.observables.C2,x)))
    end
    record(out,"m37",Dict("N"=>N,"independent_spaces_graph_bytes"=>Base.summarysize(separate),
        "shared_spaces_graph_bytes"=>Base.summarysize(shared),"H_action_error"=>herr,"C2_action_error"=>cerr))
    @test herr<1e-10 && cerr<1e-10
    @test Base.summarysize(shared)<Base.summarysize(separate)
    # Reachability fixture uses actual N-dependent compact eigenvectors. It does
    # not estimate the production RSS or assume Julia returns freed pages to OS.
    cached=StateSet(ref.E,ref.V,zeros(length(ref.E)))
    initial=StateSet(ref.E,ref.V,zeros(length(ref.E)))
    window=StateSet(ref.E,ref.V,zeros(length(ref.E)))
    record(out,"m16",Dict("N"=>N,"retained_graph_bytes"=>Base.summarysize((cached,initial,window)),
        "needed_window_graph_bytes"=>Base.summarysize(window),
        "scope"=>"Three independent state arrays model cache/initial/labelled roots; whole pipeline validation determines actual RSS"))
    ids=findall(x->abs(x)<2e-5,ref.labels)
    R=Matrix(qr(randn(rng,ComplexF64,length(ids),length(ids))).Q)
    oldlift()=ref.V[:,ids]*R
    newlift()=view(ref.V,:,ids)*R
    @test oldlift()≈newlift()
    record(out,"m24",Dict("N"=>N,"old_allocated_bytes"=>@allocated(oldlift()),
        "new_allocated_bytes"=>@allocated(newlift()),"error"=>norm(oldlift()-newlift()),
        "scope"=>"Eliminates the selected-column copy only; physically lifted output matrices remain"))
    # A 25-state projected physical family bounds probe cost. Full-space holdouts
    # remain part of the separate complete DQCP pipeline measurement.
    family=shared[1].family
    terms=map(T->ref.V'*apply(action_workspace(T),ref.V),family.terms)
    small=AffineFamily(terms,family.coefficients)
    reuse=exercise_reuse(small,theta.+[-.004,0.,.004],theta.+[-.0015,.0015];nev=3,snapshot_nev=6)
    needed=(;exact_states=reuse.exact_states,measurement=reuse.measurement)
    record(out,"m26",Dict("N"=>N,"old_return_graph_bytes"=>Base.summarysize(reuse),
        "pipeline_needed_graph_bytes"=>Base.summarysize(needed),"scope"=>"25-state projected family ownership fixture",
        "exact_states_shared"=>needed.exact_states===reuse.exact_states))
    @test needed.exact_states===reuse.exact_states && needed.measurement===reuse.measurement
    H=at(small,theta);K2=Diagonal(collect(0.:size(H,1)-1))
    old=old_project_small_k(H,K2;threshold=12.);new=project_small_k(H,K2;threshold=12.)
    record(out,"m27",Dict("N"=>N,"old_allocated_bytes"=>@allocated(old_project_small_k(H,K2;threshold=12.)),
        "new_allocated_bytes"=>@allocated(project_small_k(H,K2;threshold=12.)),
        "energy_error"=>maximum(abs,old.states.E-new.states.E),
        "absolute_residual_error"=>maximum(abs,old.states.info.absolute_residuals-new.states.info.absolute_residuals)))
    @test old.states.E≈new.states.E
    @test old.states.residuals≈new.states.residuals atol=1e-12
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)

include(joinpath(@__DIR__,"..","o5_v0.0.2","run_so3lver.jl"))
include(joinpath(@__DIR__,"threaded_action.jl"))
using .O5ThreadedAction,Test
FuzzifiED.ElementType=Float64;FuzzifiED.ObsMomIncr=true;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=1
BLAS.set_num_threads(1);Random.seed!(20261004)
model=build_model(6);segments=build_segments(6;num_th=1);space=build_space(segments,0)
sgop=BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th=1,disp_std=false)
op=BuildCompOperator(space,model.hamiltonian,sgop;num_th=1)
prepared=prepare_action(op)
xs=[randn(space.dim) for _ in 1:5];truth=[prepared*x for x in xs]
rows=[]
for workers in unique([1,2,Threads.nthreads()])
    threaded=thread_action(prepared;workers)
    worst=maximum(norm(threaded*x-y) for (x,y) in zip(xs,truth))
    @test worst<1e-12
    for _ in 1:5;@test threaded*xs[1]==truth[1];end
    push!(rows,Dict("workers"=>workers,"max_error"=>worst,"destination_groups"=>length(threaded.groups),
        "scratch_payload_bytes"=>sum(sum(sizeof,w) for w in threaded.scratch)))
end
save_atomic(joinpath(@__DIR__,"threaded_tests.toml"),Dict("status"=>"passed","cases"=>rows))

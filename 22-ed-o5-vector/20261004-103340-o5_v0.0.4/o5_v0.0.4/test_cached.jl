include(joinpath(@__DIR__,"..","o5_v0.0.2","run_so3lver.jl"))
include(joinpath(@__DIR__,"composite_cached.jl"))
using .O5CachedComposite,Test
FuzzifiED.ElementType=Float64;FuzzifiED.ObsMomIncr=true;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=1
BLAS.set_num_threads(1);Random.seed!(20261004)
rows=[]
for (n,L,q1,q2,p) in ((4,0,0,0,0),(4,1,1,0,1),(6,0,0,0,0))
    model=build_model(n)
    segments=build_segments(n;q1,q2,parity=p,num_th=1)
    space=build_space(segments,L)
    sgop=BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th=1,disp_std=false)
    old=@timed BuildCompOperator(space,model.hamiltonian,sgop;num_th=1)
    new=@timed build_cached_operator(space,model.hamiltonian,sgop)
    op,diag=new.value
    @test op.rowid==old.value.rowid
    @test op.idel==old.value.idel
    @test op.colptr==old.value.colptr
    @test all(all(isfinite,m) for matrices in op.mat9j for m in matrices)
    @test all(reinterpret(UInt64,vec(op.mat9j[d][e]))==reinterpret(UInt64,vec(old.value.mat9j[d][e]))
              for d in 1:op.nd for e in eachindex(op.mat9j[d]))
    @test op.wklist==old.value.wklist
    err=maximum(norm(op*x-old.value*x) for x in [randn(space.dim) for _ in 1:3])
    @test err<1e-12
    push!(rows,merge(diag,Dict("Norb"=>n,"L"=>L,"q1"=>q1,"q2"=>q2,"p"=>p,"dimension"=>space.dim,
        "action_error"=>err,"all_angular_matrices_bitwise_equal"=>true,"old_assembly_seconds"=>old.time,
        "cached_assembly_seconds"=>new.time,"old_assembly_allocated"=>old.bytes,"cached_assembly_allocated"=>new.bytes)))
end
save_atomic(joinpath(@__DIR__,"cached_tests_final.toml"),Dict("status"=>"passed","comparison"=>"UInt64 bit patterns and finite entries","cases"=>rows))

using LinearAlgebra,Random,Statistics,Test,TOML
using FuzzySphereCore
import SO5DQCP
include("raw_helpers.jl")
BLAS.set_num_threads(1)
function bench(f)
    f();s=Float64[];b=Int[]
    for _ in 1:3
        t=@timed f();push!(s,t.time);push!(b,t.bytes)
    end
    Dict("median_seconds"=>median(s),"samples_seconds"=>s,"allocated_bytes"=>b)
end
function run(N,out)
    mkpath(out);rng=MersenneTwister(99)
    r=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads(),"full_physics_executed"=>false)
    save()=open(io->TOML.print(io,r;sorted=true),joinpath(out,"batch4.toml"),"w")
    s=SO5DQCP.build_sector(N)
    U=SO5DQCP.compact_isometry(s;C=1,X1=1,X2=1,X=1)
    H=SO5DQCP.hamiltonian(s,-.8904;parallel=true)
    Hs=SO5DQCP.hamiltonian(s,-.8904;parallel=false)
    X=randn(rng,s.dim,8);Y=similar(X)
    workspaces=[SO5DQCP.hamiltonian(s,-.8904;parallel=false) for _ in 1:2]
    function outer!()
        @sync for k in 1:2
            Threads.@spawn begin
                ids=(4(k-1)+1):4k
                apply!(view(Y,:,ids),workspaces[k],view(X,:,ids))
            end
        end
        Y
    end
    reference=apply(Hs,X)
    @test isapprox(reference,apply(H,X);rtol=2e-13,atol=2e-13)
    @test isapprox(reference,outer!();rtol=2e-13,atol=2e-13)
    r["P17"]=Dict("eight_RHS_checked"=>true,"serial"=>bench(()->apply(Hs,X)),"inner_parallel"=>bench(()->apply(H,X)),"outer_two"=>bench(outer!),"one_workspace_bytes"=>Base.summarysize(Hs),"two_shared_plan_workspaces_bytes"=>Base.summarysize(workspaces),"decision"=>"Experimental two-workspace outer tasks only; production unchanged pending target-scale memory and fused-block evaluation")
    save();println("P17_COMPLETE");flush(stdout)
    C=SO5DQCP.so5_casimir(s;parallel=false)
    Cp=SO5DQCP.so5_casimir(s;parallel=true)
    z=randn(rng,ComplexF64,s.dim)
    @test isapprox(C*z,Cp*z;rtol=2e-13,atol=2e-13)
    r["P16"]=Dict("full_complex_C2_checked"=>true,"serial"=>bench(()->C*z),"inner_parallel"=>bench(()->Cp*z),"extra_root_full_vectors_bytes"=>16*(s.dim+length(C.intermediate)),"decision"=>"Use P12 inner tensor parallelism, preserve serial root reduction and shared buffers")
    save();println("P16_COMPLETE");flush(stdout)
    A=SO5DQCP.CompactAction(H,U)
    states=Dict{Symbol,Any}()
    for mode in (:mgs,:block)
        lowest_states(A;nev=min(12,size(A,1)),method=:iterative,tol=1e-9,atol=1e-8,maxiter=1200,maxspace=160,orthogonalization=mode,rng=MersenneTwister(42))
        t=@timed lowest_states(A;nev=min(12,size(A,1)),method=:iterative,tol=1e-9,atol=1e-8,maxiter=1200,maxspace=160,orthogonalization=mode,rng=MersenneTwister(42))
        states[mode]=t.value
        r["P18_"*string(mode)]=Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"maximum_residual"=>maximum(t.value.residuals),"phases"=>Dict(string(k)=>v for (k,v) in pairs(t.value.info.phase_seconds)),"energies"=>t.value.E)
        save()
    end
    @test maximum(abs,states[:mgs].E-states[:block].E)<2e-7
    r["P18"]=Dict("spectrum_checked"=>true,"BLAS_threads"=>BLAS.get_num_threads(),"decision"=>"Keep original MGS default until wide-window evidence; block path measured without changing global BLAS during tasks")
    projected=IsometryAction(Cp,U)
    a=labelled(states[:mgs],projected,A;parallel=false)
    b=labelled(states[:mgs],projected,A;parallel=true)
    @test a.E==b.E && a.C2==b.C2 && a.V==b.V
    @test maximum(a.C2_residuals)<2e-5 && maximum(a.info.absolute_residuals)<2e-7
    r["P19"]=Dict("clusters_vectors_energies_labels_exact"=>true,"serial"=>bench(()->labelled(states[:mgs],projected,A;parallel=false)),"parallel"=>bench(()->labelled(states[:mgs],projected,A;parallel=true)))
    target=SO5DQCP.observable_sector(s;two_L=2)
    O=SO5DQCP.density_tensor(s,target;two_rank=2,two_M_source=0,two_M_target=0,parallel=true)
    src=(V=randn(rng,ComplexF64,s.dim,17),);dst=(V=randn(rng,ComplexF64,target.dim,11),)
    reference=matrix_elements(O,src,dst;blocksize=1)
    timings=Dict{String,Any}()
    for width in (1,4,8,16)
        @test isapprox(reference,matrix_elements(O,src,dst;blocksize=width);rtol=2e-13,atol=2e-10)
        timings[string(width)]=bench(()->matrix_elements(O,src,dst;blocksize=width))
    end
    r["P22"]=Dict("complex_cross_elements_checked"=>true,"widths"=>timings,"decision"=>"Retain bounded eight-column default; inner action parallel, no duplicate candidate workspaces")
    r["complete"]=true;save();println("BATCH4_COMPLETE");flush(stdout)
end
run(parse(Int,ARGS[1]),ARGS[2])

using LinearAlgebra, Random, Serialization, TOML, Test
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function check(refpath,out,N)
    mkpath(out);ref=deserialize(refpath)
    s=SO5DQCP.build_sector(N);U=SO5DQCP.compact_isometry(s)
    A=SO5DQCP.hamiltonian(s,-0.8904;compact=true,isometry=U,parallel=false)
    x=complex.(ref.V[:,1],0.3.*ref.V[:,2])
    truth=ref.H*x;actual=apply(A,x)
    @test norm(actual-truth)<1e-10
    # The baseline branch's production complex path is generic apply, not the
    # later branch's specialized complex BlockAction.mul! under M29.
    output=bounded_map(1:4;workers=2) do j
        workspace=action_workspace(A)
        apply(workspace,x.*j)
    end
    error=maximum(norm(output[j]-j.*truth) for j in 1:4)
    @test error<1e-10
    V=apply(U,ref.V);C=SO5DQCP.so5_casimir(s;parallel=true);CV=apply(C,V)
    cres=maximum(norm(CV[:,j]-ref.labels[j]*V[:,j]) for j in eachindex(ref.E))
    hres=maximum(norm(apply(A,ref.V[:,j])-ref.E[j].*ref.V[:,j]) for j in eachindex(ref.E))
    @test cres<2e-5 && hres<1e-8
    absent=Dict("M30_lift_compact_columns"=>!isdefined(SO5DQCP,:_lift_compact_columns),
        "M31_M32_new_solver"=>!isdefined(FuzzySphereCore,:solve_nullspace_projected),
        "M33_streamed_root_rebuild"=>!isdefined(SO5DQCP,:_apply_so5_casimir_streamed!),
        "M34_workspace_arena"=>!isdefined(FuzzySphereCore,:WorkspaceArena),
        "M35_new_cleanup"=>!isdefined(SO5DQCP,:clear_atomic_caches!))
    @test all(values(absent))
    r=Dict("N"=>N,"newer_branch_mechanisms_absent"=>absent,
        "complex_action_reference_error"=>norm(actual-truth),"concurrent_independent_workspace_error"=>error,
        "full_C2_residual"=>cres,"full_H_residual"=>hres,
        "M36_scope"=>"This baseline branch has no newer solver admission estimator; scheduler allocation and measured RSS remain distinct",
        "scope"=>"M29-M36 checked against alpha baseline; no new-branch solver or arena code transplanted")
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)

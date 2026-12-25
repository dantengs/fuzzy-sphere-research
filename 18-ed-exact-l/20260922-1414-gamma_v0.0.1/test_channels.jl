using LinearAlgebra, Random, TOML
include("src/channel.jl")
using .GammaChannel
module CharacterCheck
include("../beta_v0.3.3/research/so5_reduced_20260921/dimensions.jl")
end
BLAS.set_num_threads(1)

function run_case(N,L,R,W)
    elapsed=@elapsed ch=build_channel(N,L,R;g=-0.9437)
    H=ch.H;n=size(H,1)
    # SO5 row lengths -> Sp4 orthogonal weight convention used by the
    # independently implemented integer character engine.
    a=R[1]+R[2];b=R[1]-R[2]
    expected=CharacterCheck.multiplicity(W,N,L,a,b)
    n==expected || error("character rank mismatch N=$N L=$L R=$R: $n != $expected")
    nev=n==1 ? 1 : min(3,n-1)
    solve_seconds=@elapsed st=GammaChannel.GammaSolver.low_states(H;nev)
    rng=MersenneTwister(123);x=randn(rng,n);y=randn(rng,n)
    symmetry=abs(dot(x,H*y)-dot(H*x,y))/(norm(x)*norm(y))
    z=copy(x);reference=1.3*(H*x)+0.7*x;mul!(z,H,z,1.3,0.7)
    alias_error=norm(z-reference)
    symmetry<2e-8 && alias_error<2e-8 || error("action algebra failed")
    out=Dict("N"=>N,"L"=>L,"R_so5_rows"=>collect(R),"dimension"=>n,
        "character_multiplicity"=>expected,"nev"=>nev,"energies"=>st.values,
        "residuals"=>st.residuals,"orthogonality_error"=>st.orthogonality_error,
        "matvecs"=>st.matvecs,"symmetry_error"=>symmetry,"alias_error"=>alias_error,
        "prepare_seconds_including_compilation"=>elapsed,
        "solve_seconds_including_compilation"=>solve_seconds,
        "storage"=>GammaChannel.GammaReducedAction.action_storage(H),
        "coordinate_context_summarysize_before_release"=>ch.report["coordinate_context_summarysize_before_release"],
        "layer_metrics"=>ch.report["layers"])
    if N==4 && L==2 && R==(0,0)
        archived=TOML.parsefile(joinpath(@__DIR__,"../beta_v0.3.3/research/so5_joint_direct_20260921/action_validation.toml"))
        reference=archived["N4_p4_L2"]["energies"][1:nev]
        err=maximum(abs.(st.values-reference))
        err<2e-8 || error("archived independent CAR reference mismatch")
        out["archived_CAR_energy_max_difference"]=err
    end
    println("CHANNEL_PASS N=$N L=$L R=$R dim=$n residual=$(maximum(st.residuals))");flush(stdout)
    out
end
function main()
    results=Dict{String,Any}("status"=>"RUNNING","scope"=>"Small-N single-irrep callback integration; no KK/OPE or large-N performance acceptance")
    selection=isempty(ARGS) ? "all" : only(ARGS)
    groups=Dict("singlet"=>[(2,0,(0,0)),(4,0,(0,0)),(4,2,(0,0))],
                "vector"=>[(4,0,(1,0)),(4,1,(1,0))],"adjoint"=>[(4,1,(1,1))])
    cases=selection=="all" ? vcat(groups["singlet"],groups["vector"],groups["adjoint"]) : groups[selection]
    ws=Dict(N=>CharacterCheck.weights(N) for N in unique(first.(cases)))
    for (N,L,R) in cases
        results["N$(N)_L$(L)_R$(R[1])$(R[2])"]=run_case(N,L,R,ws[N])
    end
    results["status"]="PASS_SMALL_N_SINGLE_IRREP_ARPACK"
    mkpath(joinpath(@__DIR__,"results"))
    name=selection*".toml"
    open(joinpath(@__DIR__,"results",name),"w") do io;TOML.print(io,results);end
end
main()

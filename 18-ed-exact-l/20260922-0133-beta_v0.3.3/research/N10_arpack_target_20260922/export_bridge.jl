# Export coordinate sidecars for a previously validated target cache. No H
# factors, Casimir, target basis, or spectrum are rebuilt here.
include("pipeline.jl")

function geometry_only(tower,cfg)
    D.prepare_highest_weights!(tower)
    channels,dim=D.four_channels(tower,2cfg.L,cfg.q1,cfg.q2;parallel=true)
    groups,_=D.build_coupled_groups(channels,D.build_cluster_layouts(channels))
    lookup=Dict{Any,Int}((D.cluster_key(D.cluster13(c)),D.cluster_key(D.cluster24(c)))=>i for (i,c) in enumerate(channels))
    tables=D.LazyTransitionTables(ntuple(_->Dict{Any,Vector{D.ClusterTransition}}(),4)...)
    lazy=D.LazyFourSector(tower.N,cfg.q1,cfg.q2,2cfg.L,dim,tower,channels,lookup,tables,
        Pair{Int,Float64}[],Dict{Int,Matrix{Float64}}(),0.)
    D.BlockLazySector(tower.N,cfg.q1,cfg.q2,2cfg.L,dim,channels,groups,D.BlockTask[],D.BlockTask[],D.BlockTask[],lazy)
end
group_signature(g)=(g.key,g.cluster13_key,g.cluster24_key,g.placements,g.dim13,g.dim24)

function export_bridge(data,input,out;sector=:scalar)
    abspath(input)!=abspath(out) || error("Bridge must use a separate output directory")
    ispath(out) && !isempty(readdir(out)) && error("Refusing nonempty bridge directory")
    r=TOML.parsefile(joinpath(input,"report.toml"));cfg=SECTORS[sector]
    r["status"] in ("PASS_COMPLETE_TARGET_ASSEMBLY_AND_SOLVE","PASS_FOUR_SECTOR_SMALL_PHYSICAL_ORACLE") ||
        error("Source target has not completed all physical/solver gates")
    r["independent_basis_constructed"] && r["Hamiltonian_constructed"] || error("Incomplete input")
    p=deserialize(joinpath(input,"reduced.jls"));size(p.W,2)==r["target_rank"]==r["rank"] || error("Rank mismatch")
    r["L"]==cfg.L && r["C"]==cfg.C && r["X"]==cfg.X || error("Source sector mismatch")
    if isfile(joinpath(input,"lift_payload.jls"))
        lift=deserialize(joinpath(input,"lift_payload.jls"));b=lift.basis;Q=lift.Q
        tp=r["group_tower_path"]
    else
        name="$(cfg.representation)_L$(cfg.L)"
        b=deserialize(joinpath(data,"characters_basis","characters_$name.jls"))
        qp=joinpath(data,"coefficients","coefficients.jls");tp=joinpath(data,"coefficients","tower.jls")
        bytes2hex(open(sha256,qp))==b.report["Q_sha256"] || error("Local coefficient provenance mismatch")
        r["group_factor_sha256"]==b.report["factor_sha256"] || error("Target/root identity mismatch")
        Q=deserialize(qp).Q
    end
    tower_hash=bytes2hex(open(sha256,tp))
    expected_hash=get(r,"group_tower_sha256",get(b.report,"tower_sha256",""))
    tower_hash==expected_hash || error("Frozen Tower provenance mismatch")
    tower=deserialize(tp);tower.N==r["N"] || error("Tower N mismatch")
    geometry=geometry_only(tower,cfg)
    if isfile(joinpath(input,"source_coordinates.jls"))
        old=deserialize(joinpath(input,"source_coordinates.jls"))
        geometry.channels==old.channels && group_signature.(geometry.groups)==group_signature.(old.groups) ||
            error("Original coordinate order differs")
    end
    U=D.compact_isometry(geometry;C=cfg.C,X1=cfg.q1==0 ? 1 : nothing,X2=cfg.q2==0 ? 1 : nothing,X=cfg.X)
    rng=MersenneTwister(88);raw=zeros(geometry.dim);back=similar(raw);compact=zeros(size(U,2))
    norm_errors=Float64[];closure_errors=Float64[]
    for _=1:3
        z=normalize!(randn(rng,size(p.W,2)));raw_lift!(raw,geometry,Q,b,p.W*z)
        push!(norm_errors,abs(norm(raw)-1));mul!(compact,U',raw);mul!(back,U,compact)
        push!(closure_errors,norm(back-raw))
    end
    maximum(norm_errors)<2e-8 && maximum(closure_errors)<2e-8 || error("Geometry/gauge bridge failed")
    merge!(r,Dict("sector"=>string(sector),"q1"=>cfg.q1,"q2"=>cfg.q2,"C2"=>cfg.c2,
        "complete_target_basis"=>true,"component_validation_passed"=>true,"group_tower_path"=>abspath(tp),
        "group_tower_sha256"=>tower_hash,"bridge_source_directory"=>abspath(input),
        "bridge_raw_norm_errors"=>norm_errors,"bridge_compact_closure_errors"=>closure_errors,
        "bridge_scope"=>"Geometry-only sidecar export; H/basis/spectrum acceptance inherited from completed input report; original files untouched"))
    mkpath(out)
    serialize(joinpath(out,"source_coordinates.jls"),(model="dqcp",N=tower.N,two_L=2cfg.L,
        q1=cfg.q1,q2=cfg.q2,dim=geometry.dim,channels=geometry.channels,groups=geometry.groups,U=U))
    serialize(joinpath(out,"lift_payload.jls"),(basis=b,Q=Q,metadata=r))
    serialize(joinpath(out,"reduced.jls"),(W=p.W,Hd=p.Hd,Hp=p.Hp,metadata=r))
    if isfile(joinpath(input,"states.jls"))
        states=deserialize(joinpath(input,"states.jls"))
        serialize(joinpath(out,"states.jls"),(E=states.E,V=states.V,metadata=r))
    end
    write_report(out,r)
    println("BRIDGE_PASS sector=$sector N=$(tower.N) rank=$(r["rank"]) norm=$(maximum(norm_errors)) closure=$(maximum(closure_errors))")
end
length(ARGS)>=3 || error("Usage: export_bridge.jl GROUP_DATA COMPLETED_TARGET NEW_OUTPUT [SECTOR]")
export_bridge(ARGS[1],ARGS[2],ARGS[3];sector=length(ARGS)>=4 ? Symbol(ARGS[4]) : :scalar)

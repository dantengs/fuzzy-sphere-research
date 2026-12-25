# Metadata-only preflight; does not load the 49GB basis or build operators.
const ADAPTER=joinpath(@__DIR__,"prepare_segments.jl")
text=read(ADAPTER,String)
Base.include_string(Main,text[1:first(findlast("\nprepare(ARGS)",text))-1],ADAPTER)
p=parse_settings(["12","0.9753477137817606","10",ENV["PILOT_OUT"],"2","1e-8"])
@assert p.meta.package_sha=="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
@assert p.meta.runner_sha=="83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
@assert p.meta.helper_sha=="95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2"
@assert p.meta.c2_phase_sha=="3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75"
@assert SO5C2DensityPhase.cross_density_coefficient(12)==0.5
println("PREFLIGHT_PASS ordinary_solver_entry=true package_sha=",p.meta.package_sha)

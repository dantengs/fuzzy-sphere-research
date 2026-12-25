using TOML, Test
include(joinpath(@__DIR__, "../../kimi-ds-gemini/experiments/run_dqcp_sector.jl"))
println("SYNTHETIC NEGATIVE FIXTURES: NOT PHYSICAL RESULTS")
fp=Dict{String,Any}("model"=>"SO5DQCP","N"=>2,"two_L"=>0,"q1"=>0,"q2"=>0,
    "u1"=>1.0,"v1"=>-0.8717,"target_casimir"=>0.0,"nev"=>1,"tol"=>1e-10)
cases=[
    ("missing_casimir_and_failed_status",[-123.456],[0.0],Float64[], :streaming_nullspace),
    ("requested_tolerance_not_met",[-123.456],[5e-9],[0.0], :streaming_nullspace),
    ("unsupported_method",[-123.456],[0.0],[0.0], :unsupported_method),
    ("nonfinite_energy",[NaN],[0.0],[0.0], :streaming_nullspace),
    ("unequal_lengths",[-123.456,-100.0],[0.0],[0.0], :streaming_nullspace),
]
results=Dict{String,Any}[]
for (name,values,residuals,c2,method) in cases
    out=joinpath(@__DIR__,"synthetic_runner",name);mkpath(out)
    payload=Dict{String,Any}("status"=>"FAILED","fingerprint"=>fp,"sector_dim"=>999999,
        "values"=>values,"residuals"=>residuals,"c2_dev"=>c2,"ed_seconds"=>0.0)
    checkpoint=joinpath(out,"checkpoint_raw_eigs.toml")
    open(io->TOML.print(io,payload),checkpoint,"w")
    returned=run_dqcp_sector(2,0,0,0,1.0,-0.8717,out,1,0.0;method,tol=1e-10)
    summary=read(joinpath(out,"summary.toml"),String)
    row=Dict("case"=>name,"returned"=>string(returned),
        "skipped_ed"=>occursin("resumed_from_checkpoint = true",summary),
        "labels_valid"=>occursin("physical_validity = \"VALID\"",summary))
    push!(results,row);println("NEGATIVE_FIXTURE_RESULT ",row);flush(stdout)
end
open(io->TOML.print(io,Dict("synthetic_only"=>true,"results"=>results)),joinpath(@__DIR__,"runner_adversarial_results.toml"),"w")

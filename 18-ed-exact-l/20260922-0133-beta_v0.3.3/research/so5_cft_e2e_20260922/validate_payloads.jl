# Read-only readiness receipt. The submitter additionally requires separate gates.
include("pipeline.jl")
length(ARGS)==2 || error("Usage: validate_payloads.jl TARGET_DIRECTORY OUTPUT_TOML")
targets=abspath(ARGS[1]);rows=Dict{String,Any}()
for sector in ("scalar","stress","descendant","vector")
    ctx=target_context(targets,targets,sector,10;physical=false)
    ctx.r.metadata["C2"]==TARGET_C2[sector] || error("Wrong target C2")
    reportfile=joinpath(ctx.dir,"report.toml");report=TOML.parsefile(reportfile)
    report["status"]=="PASS_COMPLETE_TARGET_ASSEMBLY_AND_SOLVE" || error("Target build has not completed")
    rows[sector]=Dict("rank"=>size(ctx.r.W,2),"C2"=>TARGET_C2[sector],
        "identity"=>toml_safe(ctx.identity),"report_sha256"=>file_sha(reportfile),
        "build_report"=>report,"scope"=>"Precomputed target construction; charge its time/resources separately to cold end-to-end run")
end
open(io->TOML.print(io,Dict("status"=>"PASS_COMPLETE_FOUR_TARGET_PAYLOADS","N"=>10,"targets"=>rows)),ARGS[2],"w")

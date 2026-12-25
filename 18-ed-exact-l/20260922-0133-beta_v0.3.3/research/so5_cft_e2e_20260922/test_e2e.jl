# Build fixtures first with N10_arpack_target_20260922/test_four_sectors.jl.
# Then: test_e2e.jl COMPLETE_TARGET_DIR FRESH_TEST_OUTPUT N
include("pipeline.jl")
length(ARGS) in (3,4) || error("Usage: test_e2e.jl TARGET_DIR OUTPUT N [--validate-only]")
targets,out=abspath.(ARGS[1:2]);N=parse(Int,ARGS[3]);N in (4,6) || error("Small-N fixture only")
validation_only=length(ARGS)==4 && ARGS[4]=="--validate-only"
length(ARGS)==4 && !validation_only && error("Unknown test mode")
theta=-.8904;candidate=joinpath(out,"target");reference=joinpath(out,"reference")
if !validation_only
ispath(out) && error("Fresh test output required");mkpath(out)
history=joinpath(out,"history.toml");write(history,"runs = []\n")
target_basis_stage(targets,candidate,N)
for sector in ("scalar","stress","descendant","vector")
    target_sector_stage(targets,candidate,N,sector,:initial,theta)
end
target_sector_stage(targets,candidate,N,"scalar",:prefetch,theta)
for sector in ("scalar","stress","descendant","vector")
    target_sector_stage(targets,candidate,N,sector,:predicted,theta;history)
end
for sector in ("scalar","stress","descendant","vector")
    target_sector_stage(targets,candidate,N,sector,:window,theta)
end
target_analysis(targets,candidate,N,theta)

# Original exact-L solver and full physical analysis in the identical saved gauge.
mkpath(reference);cp(joinpath(candidate,"basis.jls"),joinpath(reference,"basis.jls"))
for sector in ("scalar","stress","descendant","vector")
    run_sector("dqcp",N,sector,reference,theta;inline_analysis=false,create_basis=false,phase=:initial)
end
for sector in ("scalar","stress","descendant","vector")
    run_sector("dqcp",N,sector,reference,theta;inline_analysis=false,create_basis=false,phase=:window)
end
standalone_analysis("dqcp",N,reference,theta)
end
all(isfile(joinpath(path,"ANALYSIS_COMPLETE")) for path in (candidate,reference)) || error("Both physical analyses must be complete")

checks=Dict{String,Any}()
for name in ("scalar","stress","descendant","vector","scalar_expanded","descendant_expanded")
    sector=first(split(name,'_'));c=load_states(candidate,name);r=load_states(reference,name)
    selected=channel(r,TARGET_C2[sector]);length(selected)==length(c.E) || error("Missing/extra same-C2 states: $name")
    error_E=maximum(abs.(r.E[selected]-c.E);init=0.)
    error_E<3e-7 || error("Physical spectrum differs: $name")
    overlap=isempty(selected) ? 1. : minimum(svdvals(r.V[:,selected]'*c.V))
    overlap>1-2e-6 || error("Physical window subspace differs: $name")
    c.info.window_closed || error("Missing target window closure: $name")
    checks[name]=Dict("states"=>length(c.E),"max_energy_error"=>error_E,"minimum_principal_overlap"=>overlap)
end
a=TOML.parsefile(joinpath(candidate,"summary.toml"));b=TOML.parsefile(joinpath(reference,"summary.toml"))
for key in ("vacuum_energy","alpha","delta_s","ope_original","ope_raw_projected","ope_expanded_target","ope_expanded_source","raw_calibration")
    error_value=abs(a[key]-b[key]);error_value<1e-5 || error("Physical analysis differs: $key = $error_value")
    checks[key]=error_value
end
length(a["raw_K2_eigenvalues"])==length(b["raw_K2_eigenvalues"]) || error("K2 dimensions differ")
checks["K2_eigenvalue_max_error"]=maximum(abs.(sort(a["raw_K2_eigenvalues"])-sort(b["raw_K2_eigenvalues"])));
checks["K2_eigenvalue_max_error"]<1e-5 || error("K2 differs")
for sector in ("scalar","stress","descendant","vector"),phase in ("initial","predicted","window")
    p=deserialize(joinpath(candidate,"target_cache",sector*"_"*phase*".jls"))
    p.states.info.method in (:arpack,:dense_target_near_full) || error("Unexpected solver in $sector/$phase")
end
result=Dict("status"=>"PASS_SMALL_N_TARGET_ARPACK_E2E","N"=>N,"coupling"=>theta,"checks"=>checks,
    "validation_only"=>validation_only,"source_outputs"=>out,
    "scope"=>"Same-C2 spectrum, original-coordinate subspaces, complete stage routes and full K/OPE analysis against preserved exact-L workflow; not N10 performance acceptance")
open(io->TOML.print(io,result),joinpath(out,"e2e_validation.toml"),"w")
println("E2E_PASS N=$N ",checks)

# Three-point insertions and extended phi x phi channels on a finished Tcc run (src/ope3.jl).
#   julia --project=<env> --threads=T ope3_run.jl RUN_TOML OUT_DIR [OPTS_TOML]
# RUN_TOML: the run's configuration (e.g. <run>/coverage_run.toml); the run directory is read only.
# OPTS_TOML keys: src_dmax, pair_dmax, int_ranks, half_lmax, half_nev, threshold, image_bytes, qg_gate, cache.
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML
length(ARGS) >= 2 || error("usage: ope3_run.jl RUN_TOML OUT_DIR [OPTS_TOML]")
c = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"] = Tcc.resolved_g(c)
od = abspath(ARGS[2]); opts = length(ARGS) >= 3 ? TOML.parsefile(ARGS[3]) : Dict{String,Any}()
abspath(od) == abspath(c["out"]) && error("OUT_DIR must differ from the run directory")
mkpath(od); open(io -> TOML.print(io, Dict("run_toml" => abspath(ARGS[1]), "run" => c["out"], "N" => c["N"], "g" => c["g"], "opts" => opts)),
                 joinpath(od, "ope3_input.toml"), "w")
t0 = time()
spaces, sha = get(opts, "half_only", false) ? (nothing, "") : Tcc.ope3_spaces(c)   # v0.2.6: half-only needs no integer basis
println("OPE3_START N=$(c["N"]) g=$(c["g"]) run=$(c["out"]) basis=$(isempty(sha) ? "-" : sha[1:16]) threads=$(Threads.nthreads())"); flush(stdout)
r = Tcc.run_ope3(c, spaces, sha, od; opts=opts)
println("OPE3_FINISHED seconds=$(round(time() - t0; digits=1)) maxrss_gib=$(round(Sys.maxrss() / 2^30; digits=2))")

# The same chain with Tcc v0.3.0: one plan-based TOML, one command (bin/tcc.jl).
#   julia reg_new.jl N
include(joinpath(@__DIR__, "common.jl"))
N = parse(Int, ARGS[1]); R = joinpath(@__DIR__, "new", "N$N"); mkpath(R)
cfg = joinpath(R, "run.toml")
sectors = N <= 7 ? "[\"half\", \"11\"]" : "[\"half\"]"
write(cfg, run_toml(N, joinpath(R, "run"), joinpath(@__DIR__, "kk_cache_new"); plan=true) * """
[plan]
sectors = "all"
lmax = 4
delta_max = 6.2
half = true
steps = ["coverage", "ope3", "parity", "parity_join", "fullq", "stageb", "rawtarget"]
[coverage]
delta_cut = 6.0
kmax = 400
[ope3]
out = $(repr(joinpath(R, "ope3")))
src_dmax = 5.0
pair_dmax = 6.5
int_ranks = [1, 2, 3, 4]
half_lmax = 3
half_nev = 24
threshold = 0.25
image_bytes = 1.6e10
[parity]
out = $(repr(joinpath(R, "parity")))
targets = true
[parity_join]
python = "python"
[fullq]
out = $(repr(joinpath(R, "fullq")))
[stageb]
sectors = $sectors
[stageb.half]
out = $(repr(joinpath(R, "stageb_half")))
[stageb.11]
out = $(repr(joinpath(R, "stageb_11")))
""")
jl(joinpath(NEW, "bin", "tcc.jl"), cfg)
# spin range 0..3 (the N11 / N12 route) as a second Stage B output of the same run
cfg3 = joinpath(R, "run_L3.toml")
write(cfg3, replace(read(cfg, String), "steps = [\"coverage\", \"ope3\", \"parity\", \"parity_join\", \"fullq\", \"stageb\", \"rawtarget\"]" => "steps = [\"stageb\"]",
      "sectors = $sectors" => "sectors = [\"half\"]\nlmax = 3", repr(joinpath(R, "stageb_half")) => repr(joinpath(R, "stageb_half_L3"))))
jl(joinpath(NEW, "bin", "tcc.jl"), cfg3)
println("NEW_DONE N=$N")

using LinearAlgebra, TOML, SHA
using SO5DQCP
length(ARGS) == 2 || error("usage: driver DEPLOY OUTPUT")
const DEPLOY = abspath(ARGS[1])
const OUTPUT = abspath(ARGS[2])
include(joinpath(DEPLOY,"experiments","n8_l2_witness.jl"))
const W = N8L2Witness
BLAS.set_num_threads(1)
mkpath(OUTPUT)
const STATE_LIMIT = 3_000_000
const LIFT_LIMIT = 10_000_000
const ACTION_LIMIT = 100_000_000
const DRIVER_SHA = bytes2hex(sha256(read(@__FILE__)))
function run_case(q, ell, expected_dimension)
    start = time()
    sector = SO5DQCP.build_sector(8; two_L=2ell,q1=q,q2=q)
    sector.dim == expected_dimension || error("unexpected high-L dimension")
    H = SO5DQCP.hamiltonian(sector,-0.8904;compact=false,parallel=false)
    dense_h = hcat((H * Matrix{Float64}(I,sector.dim,sector.dim)[:,j] for j in 1:sector.dim)...)
    norm(dense_h-dense_h') <= 2e-7 || error("non-Hermitian H")
    eig = eigen(Symmetric(dense_h))
    energy = eig.values[1]
    v = eig.vectors[:,1]
    hres = norm(H*v-energy*v)
    hres <= 2e-7 || error("H residual failed")
    println((stage="raw_lift_start",q,ell,dimension=sector.dim,energy,hres)); flush(stdout)
    raw = W.lift_m0(sector,v;max_fock_states=STATE_LIMIT,max_lift_terms=LIFT_LIMIT)
    raw_norm = W._raw_norm(raw)
    abs(raw_norm-1) <= 1e-8 || error("raw norm failed")
    println((stage="raw_action_start",q,ell,raw_states=length(raw),raw_norm)); flush(stdout)
    acted = W.apply_l2_m0(raw;max_fock_states=STATE_LIMIT,max_action_terms=ACTION_LIMIT)
    expected = Float64(ell*(ell+1))
    residual = W._residual_norm(raw,acted,expected)/raw_norm
    measured = real(W._raw_inner(raw,acted))/raw_norm^2
    wrong_expected = Float64((ell+1)*(ell+2))
    wrong_residual = W._residual_norm(raw,acted,wrong_expected)/raw_norm
    factor = W.measure_factorized_l2_witness(sector,v)
    record = Dict{String,Any}("N"=>8,"q1"=>q,"q2"=>q,"ell"=>ell,
        "theta"=>-0.8904,"u"=>1.0,"coordinate_dimension"=>sector.dim,
        "energy"=>energy,"h_absolute_residual"=>hres,
        "raw_norm"=>raw_norm,"raw_states"=>length(raw),"raw_action_states"=>length(acted),
        "expected_l2"=>expected,"measured_l2"=>measured,"raw_l2_normalized_residual"=>residual,
        "residual_tolerance"=>5e-7,"wrong_label_expected_l2"=>wrong_expected,
        "wrong_label_residual"=>wrong_residual,"wrong_label_rejected"=>(wrong_residual>5e-7),
        "factor_estimate"=>factor.normalized_residual_bound_estimate,"factor_status"=>string(factor.status),
        "direct_residual_below_factor_estimate"=>(residual<=factor.normalized_residual_bound_estimate),
        "max_fock_states"=>STATE_LIMIT,"max_lift_terms"=>LIFT_LIMIT,"max_action_terms"=>ACTION_LIMIT,
        "wall_seconds"=>time()-start,"driver_sha256"=>DRIVER_SHA,
        "scope"=>"one_true_H_eigenstate_in_each_selected_high_L_sector_not_all_N8_states",
        "passed"=>(isfinite(residual)&&residual<=5e-7&&wrong_residual>5e-7&&factor.status==:estimate_within_tolerance))
    open(joinpath(OUTPUT,"q$(q)$(q)_L$(ell)_raw_l2.toml"),"w") do io
        TOML.print(io,record)
    end
    println(record); flush(stdout)
    record["passed"] || error("direct L2 crosscheck failed")
end
for (q,ell,dim) in ((0,32,1),(1,31,2))
    run_case(q,ell,dim)
    GC.gc()
end

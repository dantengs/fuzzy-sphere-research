"""Static contract checks for the N=10 cache-only scientific adapter.

Julia and the multi-GB serialized endpoint caches are intentionally not local
test prerequisites.  The adapter's --inspect mode is the integration test on
the cache host; these tests prevent a regression to the erroneous 72-state
old-weight11 assumption or fake OPE placeholders.
"""
from pathlib import Path

HERE = Path(__file__).parent
SOURCE = (HERE / "n10_cached_fg_scientific_adapter.jl").read_text(encoding="utf-8")
LOCK_TEXT = (HERE / "n10_charged_fg_locked_inputs.toml").read_text(encoding="utf-8")

def test_locked_source_has_no_bootstrap_target_selection():
    assert "read_bootstrap" not in SOURCE.lower()
    assert "energy proximity" in SOURCE.lower()  # expressly prohibited
    assert "FROZEN_ROLE_ROWS" in SOURCE
    assert "BLOCKED_FORBIDDEN_ENDPOINT" in SOURCE

def test_weight11_contract_corrects_lock_count_and_checks_compact_metadata():
    assert 'role = "F_source"' in LOCK_TEXT and "state_count = 50" in LOCK_TEXT
    assert "length(getproperty(full, :levels)) == 50" in SOURCE
    assert "compact, :ncv) == 110" in SOURCE
    assert "compact, :h_nnz) > 0" in SOURCE

def test_signed_coefficients_and_actual_actions_are_required():
    for token in ("ComplexF64.(getproperty(mode, :coefficients))", "sum(abs2, coeff)",
                  "materialized signed KK leg norm", "microscopic_source"):
        assert token in SOURCE

def test_resolved_tf_tg_and_zero_roles_are_hash_bound():
    assert '"T_G"     => (channel="n10_ch_0040", mode=1' in SOURCE
    assert '"vacuum" => (channel="n10_ch_0059", mode=1' in SOURCE
    assert '"stress"  => (channel="n10_ch_0060", mode=2' in SOURCE
    assert 'FULL_K2_MODES_SHA256 = "e390a26f6b360d3094fe8019b744e4231644a1a246f0efd90affe4037458277d"' in SOURCE
    assert 'signed_mode(inspected.artifact, :tensor, 1, inspected.old["F_source"])' in SOURCE

def test_committed_microscopic_actions_are_rebuilt_not_serialized():
    for token in ("vector_and_tensor_observables(nm)", "dqcp_local_generator_candidates(spec",
                  "GetComponent(microscopic.tensor_f", "GetComponent(microscopic.tensor_g",
                  "Operator(b0, bf, fterms", "Operator(b0, bg, gterms", "term_hashes=Dict"):
        assert token in SOURCE

def test_deployed_microscopic_definition_is_local_and_hash_bound():
    assert 'MICROSCOPIC_SOURCE = joinpath(@__DIR__, "n10_microscopic_operators.jl")' in SOURCE
    assert 'abspath(path)==abspath(MICROSCOPIC_SOURCE)' in SOURCE
    assert (HERE / "n10_microscopic_operators.jl").is_file()

def test_cache_preflight_retains_only_frozen_raw_indices():
    assert "function retain_indices" in SOURCE
    assert "(1,3,4,15,20,22,25)" in SOURCE
    assert "checked = nothing; GC.gc(false)" in SOURCE
    assert "(1,3,14,29)" in SOURCE
    assert "keys(old) == Set((\"F_source\", \"V_source\"))" in SOURCE

def test_v_phi_controls_are_exactly_hash_bound_and_not_structural_zeros():
    for token in ('role = "V_source"', 'role = "V_K_target"', 'role = "phi00"',
                  'a65c536bcdf0bf6593ab1225acd5310bc1e1e7f061a191f57e1f103eb1fa5d8d',
                  '315074f8d215f1f5fc907db545ef938ec2fa99812b8f715b9469a7d7248e9bf2',
                  '21bc67d603063b1879578fe1f0931ea55fe84b9a8a5a81df7dcdfe6105f39f45'):
        assert token in LOCK_TEXT
    for token in ('signed_mode(inspected.artifact, :vector, 1, inspected.old["V_source"])',
                  'v0_to_v = Operator(b0, bv, vterms', 'v0_to_phi00 = Operator(b0, bphi00, vterms',
                  'function measured_forbidden_controls'):
        assert token in SOURCE

def test_replay_and_ttt_are_computed_from_actions():
    for token in ('function rescaling_replay_error', 'scale = [0.7, 1.3]',
                  'function measured_primary_contractions', 'fg_phase_tie',
                  'ttt_fg_consistency', 'n10_tensor_component_matrices'):
        assert token in SOURCE

def test_generic_worker_adapter_is_populated_from_measured_values():
    for token in ('function external_adapter', 'CacheContract(', 'tensor_probe_applies=probes',
                  'lambda_vvt=measured.lambda_vvt', 'forbidden_values=forbidden',
                  'normalized_solver_residual=max(residual', 'tensor_to_v=tensor_to_v',
                  'projection_contract_sha256=projection_contract_sha256'):
        assert token in SOURCE

def test_vvt_replays_projected_operator_normalization_not_tensor_diagonal():
    for token in ('tensor_to_v = Operator(bf, bv, nzero_terms; red_q=1)',
                  'sqrt(2) * dot(legs["V"].state, actions.tensor_to_v',
                  'projected_vvt_audit', 'VVT replay disagrees'):
        assert token in SOURCE

def test_nonstandard_lock_is_normalized_only_outside_quotes():
    assert "parse_locked_toml" in SOURCE
    assert "ch == ';' && !quoted" in SOURCE
    assert 'P=+;X=+;Ry=+' in LOCK_TEXT

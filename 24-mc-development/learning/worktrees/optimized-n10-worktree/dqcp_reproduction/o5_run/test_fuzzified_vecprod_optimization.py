"""Static safety contracts for the opt-in FuzzifiED native optimization."""

from pathlib import Path
import unittest


HERE = Path(__file__).parent
NATIVE = HERE / "native"


class FuzzifiedVectorOptimizationContracts(unittest.TestCase):
    def test_shim_is_narrow_and_keeps_two_memory_modes(self):
        text = (NATIVE / "fuzzified_vecprod_balanced.cpp").read_text(encoding="utf-8")
        self.assertIn('extern "C" void __diag_re_MOD_vec_prod_re', text)
        self.assertIn('extern "C" void __bs_MOD_generate_bs_grel', text)
        self.assertIn('extern "C" void __bs_MOD_generate_bs_cfgr', text)
        self.assertIn('extern "C" void __cfs_MOD_count_cfs', text)
        self.assertIn('extern "C" void __cfs_MOD_generate_cfs', text)
        self.assertIn("balanced_private", text)
        self.assertIn('std::strcmp(mode, "balanced-flat") == 0', text)
        self.assertIn("split_inside_columns", text)
        self.assertIn("upper_bound_colptr", text)
        self.assertIn("static_cast<__int128>(total)", text)
        self.assertIn("atomic_split", text)
        self.assertIn("FUZZIFIED_VEC_KERNEL", text)
        self.assertIn("first_target", text)
        self.assertIn("next_target", text)
        self.assertEqual(text.count("schedule(dynamic, 256)"), 2)
        self.assertNotIn("omp critical", text)

    def test_parallel_grel_restores_deterministic_order_without_big_scratch(self):
        text = (NATIVE / "fuzzified_vecprod_balanced.cpp").read_text(encoding="utf-8")
        start = text.index('extern "C" void __bs_MOD_generate_bs_grel')
        body = text[start:]
        self.assertIn("#pragma omp atomic capture", body)
        self.assertIn("std::sort(first, first + grsz[group])", body)
        self.assertNotIn("malloc", body)
        self.assertNotIn("posix_memalign", body)

    def test_builder_verifies_both_interposed_symbols(self):
        text = (NATIVE / "build_fuzzified_vecprod_shim.sh").read_text(encoding="utf-8")
        self.assertIn("__diag_re_MOD_vec_prod_re$", text)
        self.assertIn("__bs_MOD_generate_bs_grel$", text)
        self.assertIn("__bs_MOD_generate_bs_cfgr$", text)
        self.assertIn("__cfs_MOD_count_cfs$", text)
        self.assertIn("__cfs_MOD_generate_cfs$", text)
        self.assertIn("--no-as-needed", text)
        self.assertIn("libfuzzified.so", text)
        self.assertIn("test_balanced_flat_synthetic.cpp", text)
        self.assertIn('"$output.synthetic-test" "$synthetic_library"', text)

    def test_balanced_flat_has_runtime_synthetic_and_cluster_routes(self):
        synthetic = (NATIVE / "test_balanced_flat_synthetic.cpp").read_text(
            encoding="utf-8")
        for required in (
            "rectangular-empty-long", "symmetric-empty-long", "threads-gt-nel",
            'setenv("FUZZIFIED_VEC_KERNEL", "balanced-flat", 1)',
            "relative_error <= 1.0e-13", "deterministic",
        ):
            self.assertIn(required, synthetic)
        runner = (NATIVE / "run_fuzzified_vecprod_flat_quartet.sh").read_text(
            encoding="utf-8")
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 4 ]]', runner)
        self.assertIn("nm=6; kernel=balanced-flat", runner)
        self.assertIn("nm=7; kernel=balanced-flat", runner)
        self.assertIn("--validate=true", runner)

    def test_clean_probe_does_not_contaminate_candidate_hwm_with_validation(self):
        text = (NATIVE / "run_fuzzified_vecprod_clean_triplet.sh").read_text(encoding="utf-8")
        self.assertIn("--validate=false", text)
        self.assertIn("case \"${SLURM_PROCID:-}\"", text)
        for kernel in ("baseline", "balanced", "atomic-split"):
            self.assertIn(f"kernel={kernel}", text)

    def test_urgent_pack_runs_independent_submodules_concurrently(self):
        text = (NATIVE / "run_vecopt_urgent_pack.sh").read_text(encoding="utf-8")
        self.assertEqual(text.count("srun --exclusive --exact"), 3)
        self.assertEqual(text.count('pids+=("$!")'), 3)
        self.assertIn("--ntasks=3 --cpus-per-task=24", text)
        self.assertIn("--ntasks=1 --cpus-per-task=24", text)
        self.assertIn("--ntasks=6 --cpus-per-task=16", text)
        self.assertIn("--threads-per-core=1", text)
        self.assertIn("--cpu-bind=cores", text)

    def test_phase_telemetry_reports_cpu_and_memory(self):
        generator = (HERE / "o5_fitzpatrick_generator.jl").read_text(encoding="utf-8")
        probe = (HERE / "benchmark_fuzzified_vecprod.jl").read_text(encoding="utf-8")
        for required in ("FITZ_PHASE", "effective_cores", "utilization",
                         "vmrss_kib", "vmhwm_kib"):
            self.assertIn(required, generator)
        self.assertIn("CLOCK_PROCESS_CPUTIME_ID", generator)
        self.assertIn("median_effective_cores", probe)
        self.assertIn("median_utilization", probe)

    def test_oversolve_pack_runs_six_solves_before_four_comparisons(self):
        text = (NATIVE / "run_vecopt_oversolve_pack.sh").read_text(encoding="utf-8")
        solve = text.index("--ntasks=6")
        compare = text.index("--ntasks=4")
        self.assertLess(solve, compare)
        self.assertIn('[[ "$nstates" == 112 || "$nstates" == 128 ]]', text)
        self.assertNotIn("&\n", text[solve:compare])

    def test_full_solve_runner_tolerates_nodes_without_gnu_time(self):
        text = (NATIVE / "run_fitzpatrick_vecopt_sextet.sh").read_text(
            encoding="utf-8")
        self.assertIn("if [[ -x /usr/bin/time ]]", text)
        self.assertIn('exec "${time_prefix[@]}" julia', text)

    def test_comparator_can_bind_to_cache_generator_provenance(self):
        comparator = (HERE / "compare_fitzpatrick_n67_cache_subspaces.jl").read_text(
            encoding="utf-8")
        runner = (NATIVE / "run_vecopt_subspace_quartet.sh").read_text(
            encoding="utf-8")
        self.assertIn('get(ENV, "FITZPATRICK_GENERATOR"', comparator)
        self.assertIn(
            'export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"',
            runner,
        )
        self.assertIn("output_dir", runner)
        self.assertIn("compare_nstates", runner)
        self.assertIn('"comparison_state_limit"', comparator)
        self.assertIn("reference[1:compare_nstates]", comparator)

    def test_n8_scaling_uses_parallel_pairs_at_required_first_tiers(self):
        pair = (NATIVE / "run_fuzzified_vecprod_clean_pair.sh").read_text(
            encoding="utf-8")
        pack = (NATIVE / "run_vecopt_n8_scaling_pack.sh").read_text(
            encoding="utf-8")
        self.assertIn("--validate=false", pair)
        self.assertIn('0) kernel=baseline', pair)
        self.assertIn('1) kernel=balanced', pair)
        self.assertIn("for threads in 24 32 48", pack)
        self.assertIn("--ntasks=2", pack)
        self.assertIn('--cpus-per-task="$threads"', pack)

    def test_n9_gate_runs_two_kernel_pairs_and_two_basis_checks_together(self):
        text = (NATIVE / "run_fuzzified_n9_gate_sextet.sh").read_text(
            encoding="utf-8")
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 6 ]]', text)
        for mapping in (
            "sector=10p; kernel=baseline", "sector=10p; kernel=balanced",
            "sector=00m; kernel=baseline", "sector=00m; kernel=balanced",
            "mode=basis; sector=10p", "mode=basis; sector=00m",
        ):
            self.assertIn(mapping, text)
        self.assertIn("validate_fuzzified_basis_shim.jl", text)
        self.assertIn("--nm=9", text)

    def test_n10_gate_times_reference_and_candidate_on_one_matrix(self):
        probe = (HERE / "benchmark_fuzzified_vecprod.jl").read_text(
            encoding="utf-8")
        runner = (NATIVE / "run_fuzzified_n10_same_matrix.sh").read_text(
            encoding="utf-8")
        self.assertIn('"reference-repeats" => "0"', probe)
        self.assertIn("paired_matvec", probe)
        self.assertIn("reference_summary", probe)
        self.assertIn("paired_summary", probe)
        self.assertIn("--nm=10", runner)
        self.assertIn("--kernel=balanced", runner)
        self.assertIn('--reference-repeats="$repeats"', runner)
        self.assertIn("--validate=true", runner)

    def test_workspace_profiler_splits_serial_and_native_phases(self):
        profiler = (HERE / "profile_fuzzified_workspace.jl").read_text(
            encoding="utf-8")
        runner = (NATIVE / "run_fuzzified_workspace_profile_pair.sh").read_text(
            encoding="utf-8")
        for phase in (
            '"quantum_numbers"', '"terms"', '"configurations"',
            '"basis_ry_$(ry)"',
        ):
            self.assertIn(phase, profiler)
        self.assertIn("effective_cores", profiler)
        self.assertIn("function phase(callable, name, threads)", profiler)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', runner)
        self.assertIn("profile_fuzzified_workspace.jl", runner)

    def test_confs_gate_hashes_native_and_basis_arrays(self):
        validator = (HERE / "validate_fuzzified_confs_shim.jl").read_text(
            encoding="utf-8")
        runner = (NATIVE / "run_fuzzified_confs_triplet.sh").read_text(
            encoding="utf-8")
        for field in (
            "lid=array_digest(cfs.lid)", "rid=array_digest(cfs.rid)",
            "conf=array_digest(cfs.conf)", "cfgr=array_digest(basis.cfgr)",
            "active_cffac=array_digest(basis.cffac[active])",
        ):
            self.assertIn(field, validator)
        self.assertIn('mode in ("baseline", "candidate", "compare")', validator)
        self.assertIn("validate_search_table(cfs)", validator)
        self.assertIn("lookup == index", validator)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 3 ]]', runner)
        self.assertIn("if [[ -x /usr/bin/time ]]", runner)


if __name__ == "__main__":
    unittest.main()

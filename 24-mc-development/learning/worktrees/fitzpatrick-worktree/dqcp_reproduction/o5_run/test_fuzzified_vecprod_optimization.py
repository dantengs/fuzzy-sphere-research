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
        self.assertIn("grouped_atomic", text)
        self.assertIn('std::strcmp(mode, "grouped-atomic") == 0', text)
        self.assertIn("grouped_reuse", text)
        self.assertIn('std::strcmp(mode, "grouped-reuse") == 0', text)
        self.assertIn("fuzzified_vecprod_profile_hot_rows", text)
        self.assertIn("writer_masks", text)
        self.assertIn("group_updates", text)
        self.assertIn("whole-column-group-aware-v2", text)
        self.assertIn("lower_bound_colptr", text)
        self.assertIn("max_group_writers", text)
        self.assertIn("score_coverage", text)
        self.assertIn("actual_threads", text)
        self.assertIn("grouped_reuse_last_team_size", text)
        self.assertIn("team_match=true", text)
        self.assertIn("std::length_error", text)
        self.assertIn("group_size > std::numeric_limits<int>::max()", text)
        self.assertIn("arithmetic_changed=false", text)
        self.assertIn("ReusableGroupedWorkspace", text)
        self.assertIn("AtomicFlagGuard", text)
        self.assertIn("std::atomic_flag", text)
        self.assertIn("test_and_set(std::memory_order_acquire)", text)
        self.assertNotIn("std::try_to_lock", text)
        self.assertIn("grouped_reuse_fallbacks.fetch_add", text)
        self.assertIn("validate_grouped_reuse_csc", text)
        self.assertIn("FUZZIFIED_VEC_VALIDATE_CSC", text)
        self.assertIn("FUZZIFIED_VEC_GROUP_SIZE", text)
        self.assertIn("forward_entries", text)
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
            'setenv("FUZZIFIED_VEC_KERNEL", kernel, 1)',
            '"balanced-flat", true',
            '"grouped-atomic", false',
            '"grouped-reuse", false',
            'setenv("FUZZIFIED_VEC_GROUP_SIZE", "2", 1)',
            "grouped-reuse-duplicate-diagonal",
            "grouped-reuse-concurrent-fallback",
            "grouped-reuse-after-reload",
            "grouped-reuse-reject-nonmonotone-csc",
            "grouped-reuse-reject-out-of-range-row",
            "grouped-reuse-zero-nnz-trailing-empty",
            "run_hot_row_profile_case(vecprod, hot_row_profile)",
            "RTLD_NOLOAD",
            "std::vector<long double>",
            "fallback_delta",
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

    def test_grouped_atomic_has_separate_accuracy_and_clean_memory_routes(self):
        validation = (NATIVE / "run_fuzzified_vecprod_grouped_validation.sh").read_text(
            encoding="utf-8")
        clean = (NATIVE / "run_fuzzified_vecprod_grouped_clean_sextet.sh").read_text(
            encoding="utf-8")
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 1 ]]', validation)
        self.assertIn("--kernel=grouped-atomic", validation)
        self.assertIn('--group-size="$group_size"', validation)
        self.assertIn("--validate=true", validation)
        self.assertIn('--reference-repeats="$repeats"', validation)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 6 ]]', clean)
        for mapping in (
            "kernel=baseline", "kernel=balanced", "kernel=atomic-split",
            "kernel=grouped-atomic; selected=shim; group_size=4",
            "kernel=grouped-atomic; selected=shim; group_size=8",
            "kernel=grouped-atomic; selected=shim; group_size=16",
        ):
            self.assertIn(mapping, clean)
        self.assertIn("--validate=false", clean)
        self.assertIn('>"$result_dir/${label}.out"', clean)
        self.assertIn('2>"$result_dir/${label}.err"', clean)
        self.assertIn('>"$result_dir/${label}.out"', clean)
        self.assertIn('2>"$result_dir/${label}.err"', clean)

    def test_grouped_reuse_has_accuracy_and_clean_comparison_routes(self):
        validation = (
            NATIVE / "run_fuzzified_vecprod_grouped_reuse_validation.sh"
        ).read_text(encoding="utf-8")
        clean = (
            NATIVE / "run_fuzzified_vecprod_grouped_reuse_clean_triplet.sh"
        ).read_text(encoding="utf-8")
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 1 ]]', validation)
        self.assertIn("--kernel=grouped-reuse", validation)
        self.assertIn("FUZZIFIED_VEC_VALIDATE_CSC=1", validation)
        self.assertIn("--validate=true", validation)
        self.assertIn('--reference-repeats="$repeats"', validation)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 3 ]]', clean)
        self.assertIn('[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]', clean)
        self.assertIn('[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]', clean)
        self.assertIn('case "${SLURM_STEP_ID:-batch}"', clean)
        self.assertIn("batch|-5)", clean)
        self.assertIn("exec srun --exact --kill-on-bad-exit=1", clean)
        self.assertIn('--ntasks=3 --ntasks-per-node=3 --cpus-per-task="$threads"', clean)
        self.assertIn('--threads-per-core=1 --cpu-bind=cores', clean)
        self.assertIn("unset FUZZIFIED_VEC_VALIDATE_CSC", clean)
        for mapping in (
            "kernel=baseline; selected=original",
            "kernel=grouped-atomic; selected=shim",
            "kernel=grouped-reuse; selected=shim",
        ):
            self.assertIn(mapping, clean)
        self.assertIn("--validate=false", clean)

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
        self.assertIn('"grouped-atomic"', probe)
        self.assertIn('"grouped-reuse"', probe)
        self.assertIn("isfinite(relative_error)", probe)
        self.assertIn("relative_error <= relative_error_limit", probe)
        self.assertIn("symmetry_defect <= symmetry_defect_limit", probe)
        self.assertIn("kernel_configuration", probe)
        self.assertIn("kernel=%s group_size=%d threads=%d", probe)
        self.assertIn("grouped_reuse_cost_model", probe)
        self.assertIn("grouped-reuse-algorithmic-v1", probe)
        self.assertIn("streaming_floor_bytes", probe)
        self.assertIn("algorithmic_bytes", probe)
        self.assertIn("hardware_counter_measured=false", probe)
        self.assertIn("FUZZIFIED_VEC_HOT_ROW_PROFILE", probe)
        self.assertIn("FUZZIFIED_VEC_HOT_ROW_CAP_BYTES", probe)
        self.assertIn("FUZZIFIED_VEC_HOT_ROW_COVERAGE", probe)
        self.assertIn("native_hot_row_profile", probe)
        self.assertIn("the OpenMP team the runtime actually formed", probe)

    def test_oversolve_pack_runs_six_solves_before_four_comparisons(self):
        text = (NATIVE / "run_vecopt_oversolve_pack.sh").read_text(encoding="utf-8")
        solve = text.index("--ntasks=6")
        compare = text.index("--ntasks=4")
        self.assertLess(solve, compare)
        self.assertIn('[[ "$nstates" == 112 || "$nstates" == 128 ]]', text)
        self.assertNotIn("&\n", text[solve:compare])

    def test_grouped_eigensolve_oversolves_and_compares_safe_subspace(self):
        baseline = (NATIVE / "run_fitzpatrick_baseline_pair.sh").read_text(
            encoding="utf-8")
        solve = (NATIVE / "run_fitzpatrick_grouped_pair.sh").read_text(
            encoding="utf-8")
        compare = (NATIVE / "run_fitzpatrick_grouped_subspace_pair.sh").read_text(
            encoding="utf-8")
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', solve)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', baseline)
        self.assertIn("FITZPATRICK_SHIM=", baseline)
        self.assertIn("unset FUZZIFIED_VEC_KERNEL FUZZIFIED_VEC_GROUP_SIZE", baseline)
        self.assertIn('--target-nstates="$nstates"', baseline)
        self.assertIn('>"$case_root/solve.out"', baseline)
        self.assertIn("FUZZIFIED_VEC_KERNEL=grouped-atomic", solve)
        self.assertIn("FUZZIFIED_VEC_GROUP_SIZE", solve)
        self.assertIn('--target-nstates="$nstates"', solve)
        self.assertIn('--anchor-nstates="$nstates"', solve)
        self.assertIn('>"$case_root/solve.out"', solve)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', compare)
        self.assertIn('candidate="$candidate_dir/n${nm}-grouped-atomic-g${group_size}/cache"', compare)
        self.assertIn('"$compare_nstates"', compare)
        self.assertIn("compare_fitzpatrick_n67_cache_subspaces.jl", compare)

    def test_grouped_reuse_physical_gate_is_cold_split_and_self_launching(self):
        solve = (
            NATIVE / "run_fitzpatrick_grouped_reuse_physical_pair.sh"
        ).read_text(encoding="utf-8")
        compare = (
            NATIVE / "run_fitzpatrick_grouped_reuse_subspace_pair.sh"
        ).read_text(encoding="utf-8")
        self.assertIn('[[ "$mode" == baseline || "$mode" == grouped-reuse ]]', solve)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', solve)
        self.assertIn('[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]', solve)
        self.assertIn('[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]', solve)
        self.assertIn('case "${SLURM_STEP_ID:-batch}"', solve)
        self.assertIn("batch|-5)", solve)
        self.assertIn("srun --exact --kill-on-bad-exit=1", solve)
        self.assertIn('--ntasks=2 --ntasks-per-node=2 --cpus-per-task="$threads"', solve)
        self.assertIn('--threads-per-core=1 --cpu-bind=cores', solve)
        self.assertIn("memory.peak", solve)
        self.assertIn("memory.max_usage_in_bytes", solve)
        self.assertIn("launch=single-node-openmp-no-mpi", solve)
        self.assertIn("FITZPATRICK_SHIM=", solve)
        self.assertIn("FUZZIFIED_VEC_KERNEL=grouped-reuse", solve)
        self.assertIn('--nstates="$nstates" --target-nstates="$nstates"', solve)
        self.assertIn('--anchor-nstates="$nstates"', solve)
        self.assertIn('mkdir -- "$case_root"', solve)

        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 2 ]]', compare)
        self.assertIn('[[ "${SLURM_CPUS_PER_TASK:-0}" -eq 1 ]]', compare)
        self.assertIn("srun --exact --kill-on-bad-exit=1", compare)
        self.assertIn("memory.peak", compare)
        self.assertIn(
            'candidate="$candidate_dir/n${nm}-grouped-reuse-g${group_size}/cache"',
            compare,
        )
        self.assertIn('"$compare_nstates"', compare)
        self.assertIn("compare_fitzpatrick_n67_cache_subspaces.jl", compare)

    def test_grouped_reuse_numa_gate_is_bounded_and_affinity_verified(self):
        runner = (
            NATIVE / "run_fuzzified_vecprod_grouped_reuse_numa_cell.sh"
        ).read_text(encoding="utf-8")
        stream = (NATIVE / "stream_triad_openmp.cpp").read_text(encoding="utf-8")
        for cell in ("one-close", "one-spread", "two-close", "two-spread"):
            self.assertIn(cell, runner)
        self.assertIn('full) [[ "$warmup" -eq 1 && "$repeats" -eq 3 ]]', runner)
        self.assertIn(
            'stream-only-extension) [[ "$warmup" -eq 1 && "$repeats" -eq 2 ]]',
            runner,
        )
        self.assertIn('if [[ "$phase" == stream-only-extension ]]', runner)
        self.assertIn('[[ "${SLURM_NTASKS:-0}" -eq 1 ]]', runner)
        self.assertIn("build_explicit_places", runner)
        self.assertIn("expand_cpu_list", runner)
        self.assertIn('Cpus_allowed_list:', runner)
        self.assertIn("lscpu -p=CPU,CORE,SOCKET", runner)
        self.assertIn("NR == FNR { allowed[$1] = 1; next }", runner)
        self.assertIn("($1 in allowed)", runner)
        self.assertIn("topology_selection=explicit-physical-core-places", runner)
        self.assertIn("O5_NUMA_ALLOWED_CPU_LIST", runner)
        self.assertIn("allocation_cpu_list=%s", runner)
        self.assertIn('taskset -c "$numa_cpu_list"', runner)
        self.assertIn('export OMP_PLACES="$O5_NUMA_PLACES"', runner)
        self.assertIn("OMP_DISPLAY_AFFINITY=TRUE", runner)
        self.assertIn("memory.peak", runner)
        self.assertIn("launch=single-node-openmp-no-mpi", runner)
        self.assertIn("stream_triad_openmp", runner)
        self.assertIn("--kernel=grouped-reuse", runner)
        self.assertIn("stream_affinity_summary", stream)
        self.assertIn("unique_sockets", stream)
        self.assertIn("standard_counted_gbytes_per_second", stream)
        self.assertIn("affinity contract failed", stream)

    def test_hot_row_profile_has_a_focused_dynamic_harness(self):
        harness = (NATIVE / "test_hot_row_profile_synthetic.cpp").read_text(
            encoding="utf-8"
        )
        self.assertIn("fuzzified_vecprod_profile_hot_rows", harness)
        self.assertIn("one_row_cap", harness)
        self.assertIn("map_only_cap", harness)
        self.assertIn("empty_colptr", harness)
        self.assertIn("long_column_rejected == 0", harness)
        self.assertIn("cross_group_rejected == 0", harness)
        self.assertIn("group_gt_threads_accepted == 1", harness)
        self.assertIn("bit64_accepted == 1", harness)
        self.assertIn("partial_bit63_accepted == 1", harness)
        self.assertIn("--team-mismatch", harness)
        self.assertIn("--huge-group", harness)
        self.assertIn("--single-thread-valgrind", harness)
        self.assertIn("RTLD_NODELETE", harness)
        self.assertIn("diagonal_rejected == 0", harness)
        self.assertIn("empty == 0", harness)

    def test_physical_gate_auditor_is_fail_closed_and_cluster_complete(self):
        audit = (HERE / "audit_grouped_reuse_physical_gate.py").read_text(
            encoding="utf-8")
        self.assertIn("prefix_completeness_proven", audit)
        self.assertIn("accepted_complete_state_count", audit)
        self.assertIn("cluster dimensions do not sum", audit)
        self.assertIn("cluster ranges do not exactly cover", audit)
        self.assertIn("per_state_", audit)
        self.assertIn("cache identity keys differ", audit)
        self.assertIn("--require-markers", audit)
        self.assertIn("report SHA-256 mismatch", audit)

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
        self.assertIn("compare(reference, candidate, compare_nstates)", comparator)
        self.assertIn("certified_prefix_limit", comparator)
        self.assertIn('"prefix_completeness_proven" => true', comparator)
        self.assertIn(
            '"cutoff_rule" => "first-common-complete-boundary-at-or-above-request-with-oversolve"',
            comparator,
        )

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

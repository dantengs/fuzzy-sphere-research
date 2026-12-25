#!/usr/bin/env julia
# Optional two-process repair protocol, prepared locally only.
# H and C2 modes are invoked in distinct fresh Julia processes.
include(joinpath(@__DIR__, "phase_pair.jl"))

function main_b2(args=ARGS)
    length(args) == 8 || error("Usage: phase_b2.jl H|C2 N g sA sB L segment_checkpoint output_dir")
    mode, nm_text, g_text, si_text, sj_text, ell_text, segment_path, outdir = args
    mode in ("H", "C2") || error("Mode must be H or C2")
    nm, g = parse(Int, nm_text), parse(Float64, g_text)
    si, sj, ell = parse(Int, si_text), parse(Int, sj_text), parse(Int, ell_text)
    nm >= 4 && 0 <= si <= sj <= 2 && ell >= 0 && isfinite(g) || error("Invalid block/coupling")
    !ispath(outdir) || error("Output exists: $outdir")
    Threads.nthreads() == parse(Int, get(ENV, "PHASE_EXPECT_THREADS", string(Threads.nthreads()))) ||
        error("Julia thread count mismatch")
    BLAS.get_num_threads() == parse(Int, get(ENV, "PHASE_EXPECT_BLAS_THREADS", string(BLAS.get_num_threads()))) ||
        error("BLAS thread count mismatch")
    mkpath(outdir)
    started = time()
    open(joinpath(outdir, "stages.tsv"), "w") do log
        println(log, "stage\tphase\twall_s\tVmRSS_kib\tVmHWM_kib\tdetail")
        event(log, "run", "begin")
        spaces, segment_sha = timed(log, "segment_load") do
            checked_segment_checkpoint(segment_path, nm)
        end
        m = timed(log, "model_setup") do
            model(nm, g)
        end
        cpd = mode == "H" ? m.cpd_hmt : m.cpd_c2
        sgop = timed(log, mode == "H" ? "pair_segment_H" : "pair_segment_C2") do
            BuildSegOperators([spaces[si+1], spaces[sj+1]], cpd)
        end
        cpsp = timed(log, "comp_space") do
            BuildCompSpace([spaces[si+1], spaces[sj+1]], m.sec_tot, 2ell)
        end
        dim = cpsp.dim
        nm == 11 && si == 1 && sj == 2 && ell == 2 && dim != 8_488_658 &&
            error("N11 (1,2,L2) dimension differs from accepted checkpoint")
        psi = deterministic_psi(dim)
        op = timed(log, mode == "H" ? "H_assembly" : "C2_assembly") do
            BuildCompOperator(cpsp, cpd, sgop)
        end
        action = timed(log, mode == "H" ? "H_matvec" : "C2_matvec") do
            op * psi
        end
        all(isfinite, action) || error("Nonfinite operator action")
        psi_sha = write_vector(joinpath(outdir, "psi.f64"), psi)
        action_name = mode == "H" ? "hpsi" : "c2psi"
        action_sha = write_vector(joinpath(outdir, action_name * ".f64"), action)
        rss, hwm = memory_kib()
        open(joinpath(outdir, "receipt.tsv"), "w") do receipt
            println(receipt, "key\tvalue")
            for (key, value) in (
                "mode"=>mode, "N"=>nm, "g"=>@sprintf("%.17g", g),
                "sA"=>si, "sB"=>sj, "L"=>ell, "dimension"=>dim,
                "segment_payload_sha256"=>segment_sha,
                "frozen_runner_sha256"=>sha_file(FROZEN_RUNNER),
                "c2_helper_sha256"=>sha_file(C2_HELPER),
                "package_source_tree_sha256"=>source_tree_sha(dirname(pathof(FuzzifiED))),
                "harness_sha256"=>sha_file(@__FILE__),
                "julia_version"=>string(VERSION), "julia_threads"=>Threads.nthreads(),
                "blas_threads"=>BLAS.get_num_threads(), "psi_sha256"=>psi_sha,
                action_name * "_sha256"=>action_sha,
                "psi_norm"=>@sprintf("%.17g", norm(psi)),
                action_name * "_norm"=>@sprintf("%.17g", norm(action)),
                "wall_s"=>@sprintf("%.6f", time() - started),
                "VmRSS_kib"=>rss, "VmHWM_kib"=>hwm)
                println(receipt, key, '\t', value)
            end
        end
        event(log, "run", "done", started)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_b2()

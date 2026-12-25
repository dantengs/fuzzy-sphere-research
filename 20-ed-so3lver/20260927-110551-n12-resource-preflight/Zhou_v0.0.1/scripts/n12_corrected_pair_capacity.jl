#!/usr/bin/env julia
# Corrected tiled N12 maximum-pair capacity probe. Reuses the SHA-bound old
# segment checkpoint only after a cross-package witness. No H eigensolve.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using TOML
using Printf

FuzzifiED.ElementType = Float64
const RUNNER = joinpath(@__DIR__, "run_so5_resume.jl")
const C2_HELPER = joinpath(@__DIR__, "so5_c2_density_phase.jl")
include(C2_HELPER)
const FORMAT = "zhou-so5-n12-corrected-pair-capacity-v1"
const WITNESS_FORMAT = "zhou-so5-segment-cross-package-witness-v1"
const RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const C2_HELPER_SHA = "3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75"
const WITNESS_SCRIPT_SHA = "915c0da5c29544345d1cbf98dd10f544b7ac87e1aaa68f849f1366818141c6c2"
const OLD_PACKAGE_SHA = "8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67"
const CORRECTED_PACKAGE_SHA = "e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1"
const G_REF = 0.9753477137817606
const TILE_WIDTH = 32

sha_file(path) = open(io -> bytes2hex(sha256(io)), path)

function source_tree_sha(root)
    files = String[]
    for (dir, _, names) in walkdir(root)
        append!(files, joinpath(dir, name) for name in names if endswith(name, ".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f, root) * ":" * sha_file(f) for f in files), "\n")))
end

function memory_kib()
    isfile("/proc/self/status") || return ("NA", "NA")
    status = read("/proc/self/status", String)
    rss = match(r"(?m)^VmRSS:\s*(\d+)\s+kB", status)
    hwm = match(r"(?m)^VmHWM:\s*(\d+)\s+kB", status)
    (rss === nothing ? "NA" : rss[1], hwm === nothing ? "NA" : hwm[1])
end

function event(log, stage, phase, started=0.0; detail="", object=nothing)
    rss, hwm = memory_kib()
    clean = replace(string(detail), r"[\t\r\n]" => " ")
    size = object === nothing ? "NA" : string(Base.summarysize(object))
    @printf(log, "%.3f\t%s\t%s\t%.6f\t%s\t%s\t%s\t%s\n",
        time(), stage, phase, started == 0 ? 0.0 : time()-started,
        rss, hwm, size, clean)
    flush(log)
end

function timed(f, log, stage; detail="")
    t0 = time()
    event(log, stage, "begin"; detail)
    try
        value = f()
        event(log, stage, "done", t0; detail, object=value)
        value
    catch err
        event(log, stage, "error", t0; detail=sprint(showerror, err))
        rethrow()
    end
end

function frozen_model(nm, g)
    ne, nf, s = 2nm, 4, (nm - 1) / 2
    qnd_pt = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
    tms_lzlp_pt = GetLzLpTerms(nm, 2)
    tms_c2 = GetC2Terms(nm, 2, :SU)
    sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:ne])
    sec_tot = [ne, 0, 0]
    Δ = GetPairingMod(nm, 2, [0 1; 0 0])
    n = GetDensityMod(nm, 2, [1 0; 0 1])
    cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
        SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
        2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))..., [0 0; 0 0; 0 0])
    cpd_ΔΔ = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
        SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
        CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
        CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
    cpd_hmt = cpd_nn - g * cpd_ΔΔ
    tms_c2_sg = GetC2Terms(nm, 2, :SU) + (nf - 2) / 4 * GetPolTerms(nm, 2)
    c2_cross_density = SO5C2DensityPhase.cross_density_coefficient(nm)
    cpd_c2 = SingleSegCouple(2, 1, tms_c2_sg, [0, 0, 0]) +
        SingleSegCouple(2, 2, tms_c2_sg, [0, 0, 0]) +
        CoupleDecomps([n, n], ConvPsPot(Dict([2s - l => c2_cross_density for l = 0:2s]))..., [0 0; 0 0; 0 0]) +
        CoupleDecomps([Δ', Δ], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]) +
        CoupleDecomps([Δ, Δ'], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0])
    (; sec_tot, cpd_hmt, cpd_c2, qnd_pt, tms_lzlp_pt, tms_c2, sec_pt)
end

function validate_spaces(spaces, nm)
    length(spaces) == 3 || error("Missing group segment spaces")
    expected_sec = stack([[ne, ((nm+1)*ne) % 2, 0] for ne=0:2nm])
    for sp in spaces
        sp isa SegSpace{Float64} && sp.sec == expected_sec || error("Wrong segment type/sectors")
        length(sp.bs) == 2nm+1 && length(sp.sts) == 2nm+1 || error("Incomplete segment basis")
        all(length(sp.ptr_st[i]) == length(sp.l_rng[i])+1 for i=1:2nm+1) || error("Pointer count mismatch")
        all(size(sp.sts[i],2) == sp.ptr_st[i][end]-sp.ptr_st[i][1] for i=1:2nm+1) ||
            error("Segment basis column count mismatch")
    end
end

function independent_comp_dim(cpsp)
    total = Int128(0)
    for isec in eachindex(cpsp.chs), ich in eachindex(cpsp.chs[isec])
        channel = cpsp.chs[isec][ich]
        count = Int128(1)
        for p=1:2
            sp = cpsp.sgsp[p]
            sec = cpsp.idsec[p,isec]
            il = sp.l_lookup[sec][channel[1,p]]
            count *= sp.ptr_st[sec][il+1] - sp.ptr_st[sec][il]
        end
        count == cpsp.ptr_st[isec][ich+1]-cpsp.ptr_st[isec][ich] ||
            error("Composite channel pointer mismatch")
        total += count
    end
    total
end

function checked_witness(dir, expected_sha, checkpoint, package_sha, nm)
    file, digest = joinpath(dir, "witness.toml"), joinpath(dir, "sha256.txt")
    isfile(file) && isfile(digest) || error("Incomplete compatibility witness")
    sha = sha_file(file)
    sha == expected_sha && sha == strip(read(digest, String)) || error("Witness SHA mismatch")
    w = TOML.parsefile(file)
    w["format"] == WITNESS_FORMAT && w["N"] == nm || error("Wrong witness format/N")
    w["checkpoint_path"] == abspath(checkpoint) || error("Witness checkpoint path mismatch")
    w["old_package_source_tree_sha256"] == OLD_PACKAGE_SHA &&
        w["target_package_source_tree_sha256"] == package_sha || error("Witness package mismatch")
    w["target_package_path"] == normpath(dirname(dirname(pathof(FuzzifiED)))) ||
        error("Witness target path mismatch")
    w["changed_jl_files"] == ["so3lver/core/comp_operator.jl"] ||
        error("Corrected source difference is not comp_operator only")
    w["witness_script_sha256"] == WITNESS_SCRIPT_SHA || error("Wrong witness implementation")
    w["runner_sha256"] == RUNNER_SHA && w["c2_helper_sha256"] == C2_HELPER_SHA ||
        error("Witness frozen source mismatch")
    w, sha
end

function checked_spaces(checkpoint, witness, nm)
    data, digest = joinpath(checkpoint, "payload.jls"), joinpath(checkpoint, "sha256.txt")
    isfile(data) && isfile(digest) || error("Incomplete segment checkpoint")
    sha = sha_file(data)
    sha == witness["segment_payload_sha256"] && sha == strip(read(digest, String)) ||
        error("Segment payload SHA mismatch")
    saved = open(deserialize, data)
    meta = saved.meta
    meta.format == "zhou-so5-n12-resource-segments-v1" && meta.nm == nm &&
        meta.package_mode == "tiled" && meta.package_sha == OLD_PACKAGE_SHA &&
        meta.runner_sha == RUNNER_SHA && meta.helper_sha == C2_HELPER_SHA &&
        meta.nst_max == "all_zero_full" && meta.julia_version == string(VERSION) ||
        error("Original segment metadata mismatch")
    validate_spaces(saved.spaces, nm)
    saved.spaces, sha
end

function checked_input(path, expected_sha, dim)
    isfile(path) && isfile(path * ".sha256") || error("Missing shared input/sidecar")
    filesize(path) == 8dim || error("Input vector byte length mismatch")
    sha = sha_file(path)
    sha == expected_sha && sha == strip(read(path * ".sha256", String)) ||
        error("Shared input vector SHA mismatch")
    psi = Vector{Float64}(undef, dim)
    open(io -> read!(io, psi), path)
    all(isfinite, psi) || error("Nonfinite shared input")
    psi, sha
end

@noinline function build_action(log, spaces, cpsp, decomposition, psi, label)
    sgop = timed(log, "pair_segment_$label"; detail="tile_width=$TILE_WIDTH") do
        BuildSegOperators([spaces[2], spaces[2]], decomposition; tile_width=TILE_WIDTH)
    end
    segment_bytes = Base.summarysize(sgop)
    cpop = timed(log, "$(label)_assembly") do
        BuildCompOperator(cpsp, decomposition, sgop)
    end
    composite_bytes = Base.summarysize(cpop)
    output = timed(log, "$(label)_matvec") do
        cpop * psi
    end
    (segment_bytes=segment_bytes, composite_bytes=composite_bytes,
     output=output, psi_dot=dot(psi, output), output_norm=norm(output))
end

function write_vector(path, vector)
    open(path, "w") do io
        write(io, vector)
        flush(io)
    end
    hash = sha_file(path)
    write(path * ".sha256", hash * "\n")
    hash
end

function check_completed(path, expected_meta)
    data = joinpath(path, "payload.jls")
    isfile(data) && isfile(joinpath(path, "sha256.txt")) || error("Incomplete pair receipt")
    sha_file(data) == strip(read(joinpath(path, "sha256.txt"), String)) || error("Pair receipt SHA mismatch")
    saved = open(deserialize, data)
    saved.meta == expected_meta || error("Pair receipt metadata mismatch")
    for (name, hash) in (("hpsi.f64", saved.H.output_sha256),
                         ("c2psi.f64", saved.C2.output_sha256))
        file = joinpath(path, name)
        filesize(file) == 8 * saved.dimension || error("Saved output vector size mismatch")
        actual = sha_file(file)
        actual == hash && actual == strip(read(file * ".sha256", String)) ||
            error("Saved output vector SHA mismatch")
    end
    saved
end

function main(args=ARGS)
    length(args) == 6 || error("Usage: n12_corrected_pair_capacity.jl N g_ref SEG_CKPT WITNESS_DIR INPUT_F64 OUTPUT_ROOT")
    nm = parse(Int, args[1]); g = parse(Float64, args[2])
    nm in (4,6,12) && g == G_REF || error("N must be 4/6/12 and g must be provisional g_ref")
    segpath, witness_dir, input_path, root = abspath.(args[3:6])
    root != dirname(segpath) || error("Pair result root must differ from segment checkpoint root")
    mkpath(root)
    BLAS.set_num_threads(1)
    nm == 12 && Threads.nthreads() != 64 && error("N12 capacity pair requires 64 Julia threads")
    package_sha = source_tree_sha(dirname(pathof(FuzzifiED)))
    package_sha == CORRECTED_PACKAGE_SHA || error("Corrected package source-tree SHA mismatch")
    sha_file(RUNNER) == RUNNER_SHA && sha_file(C2_HELPER) == C2_HELPER_SHA ||
        error("Frozen runner/helper SHA mismatch")
    witness_expected = get(ENV, "N12_EXPECT_WITNESS_SHA", "")
    input_expected = get(ENV, "N12_EXPECT_INPUT_SHA", "")
    isempty(witness_expected) && error("N12_EXPECT_WITNESS_SHA required")
    isempty(input_expected) && error("N12_EXPECT_INPUT_SHA required")
    logpath = joinpath(root, "stages.tsv")
    open(logpath, "a") do log
        filesize(logpath) == 0 && println(log, "unix_time\tstage\tphase\twall_s\tVmRSS_kib\tVmHWM_kib\tsummarysize_bytes\tdetail")
        started = time()
        event(log, "run", "begin"; detail="N=$nm g_ref=$g provisional=true mode=corrected_tiled threads=$(Threads.nthreads()) BLAS=$(BLAS.get_num_threads()) package_sha=$package_sha")
        witness, witness_sha = timed(log, "witness_load") do
            checked_witness(witness_dir, witness_expected, segpath, package_sha, nm)
        end
        spaces, segment_sha = timed(log, "segment_load") do
            checked_spaces(segpath, witness, nm)
        end
        meta = (format=FORMAT, nm, g, package_mode="corrected_tiled",
                segment_sha, package_sha, runner_sha=RUNNER_SHA,
                helper_sha=C2_HELPER_SHA, witness_sha,
                input_sha=input_expected, block=(1,1,2), tile_width=TILE_WIDTH,
                no_eigsolve=true, harness_sha=sha_file(@__FILE__))
        result_path = joinpath(root, "max_pair_resource.ckpt")
        if isdir(result_path)
            timed(log, "pair_load") do
                check_completed(result_path, meta)
            end
            event(log, "run", "done", started; detail="resumed_pair=true")
            return
        end
        model = timed(log, "model_setup") do
            frozen_model(nm, g)
        end
        cpsp = timed(log, "comp_space"; detail="sA=1 sB=1 L=2") do
            BuildCompSpace([spaces[2], spaces[2]], model.sec_tot, 4)
        end
        independent = independent_comp_dim(cpsp)
        expected_dim = nm == 12 ? 158405709 : nm == 6 ? 551 : 15
        cpsp.dim == expected_dim && independent == expected_dim ||
            error("Exact/independent composite dimension mismatch")
        event(log, "dimension_check", "done"; detail="D=$expected_dim independent=$independent sectors=$(size(cpsp.idsec,2)) channels=$(cpsp.nch)", object=cpsp)
        psi, input_sha = timed(log, "input_load") do
            checked_input(input_path, input_expected, cpsp.dim)
        end
        tmp = mktempdir(root; prefix=".pending-pair-")
        try
            h = build_action(log, spaces, cpsp, model.cpd_hmt, psi, "H")
            hbytes, hnorm, hdot = Base.summarysize(h.output), h.output_norm, h.psi_dot
            hseg, hcomp = h.segment_bytes, h.composite_bytes
            hsha = timed(log, "H_output_write") do
                write_vector(joinpath(tmp, "hpsi.f64"), h.output)
            end
            h = nothing
            GC.gc(true)
            event(log, "release_H_gc", "done"; detail="H operator and Hpsi released before C2")
            c = build_action(log, spaces, cpsp, model.cpd_c2, psi, "C2")
            cbytes, cnorm, cdot = Base.summarysize(c.output), c.output_norm, c.psi_dot
            csha = timed(log, "C2_output_write") do
                write_vector(joinpath(tmp, "c2psi.f64"), c.output)
            end
            cseg, ccomp = c.segment_bytes, c.composite_bytes
            c = nothing
            GC.gc(true)
            event(log, "release_C2_gc", "done"; detail="C2 operator and C2psi released before receipt")
            rss, hwm = memory_kib()
            sizes = (spaces_bytes=Base.summarysize(spaces),
                     comp_space_bytes=Base.summarysize(cpsp),
                     H_segment_bytes=hseg, C2_segment_bytes=cseg,
                     H_composite_bytes=hcomp, C2_composite_bytes=ccomp,
                     psi_bytes=Base.summarysize(psi), Hpsi_bytes=hbytes, C2psi_bytes=cbytes)
            result = (meta=meta, dimension=cpsp.dim, independent_channel_sum=independent,
                      sectors=size(cpsp.idsec,2), channels=cpsp.nch, sizes=sizes,
                      input_sha256=input_sha,
                      H=(psi_dot=hdot, output_norm=hnorm, output_sha256=hsha,
                         output_file="hpsi.f64"),
                      C2=(psi_dot=cdot, output_norm=cnorm, output_sha256=csha,
                          output_file="c2psi.f64"),
                      VmRSS_kib=rss, VmHWM_kib=hwm, wall_s=time()-started)
            data = joinpath(tmp, "payload.jls")
            timed(log, "pair_checkpoint_write") do
                open(io -> (serialize(io, result); flush(io)), data, "w")
                write(joinpath(tmp, "sha256.txt"), sha_file(data) * "\n")
                mv(tmp, result_path)
            end
            event(log, "run", "done", started; detail="pair_sha256=$(sha_file(joinpath(result_path,"payload.jls"))) no_eigsolve=true")
        finally
            ispath(tmp) && rm(tmp; recursive=true, force=true)
        end
    end
end

main()

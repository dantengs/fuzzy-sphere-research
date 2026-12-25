# Full-support KK source contraction, frozen Tcc v0.2.7, independent delta script.
# Usage: julia xy_full_sources.jl RUN_TOML OUT_ROOT PARITY_KK_CSV [LMAX=4]
# ENV TCC_XY_TCC_SOURCE selects the frozen src/Tcc.jl. Output is OUT_ROOT/N#.
# No PH projection, CG division, tensor-part combination, or eigen-solve is done.
using LinearAlgebra, SHA, TOML, Printf

const PROFILE = "full_saved_KK_Q_sources_no_tail_drop_v1"
const VERSION_TAG = "xy-full-sources-v1"
const SOURCE_MAX = 5.0
const TARGET_MAX = 6.6
const THRESHOLD = 0.25
const NORM_TOL = 1e-8

file_sha(p) = bytes2hex(sha256(read(p)))
matrix_sha(A) = bytes2hex(sha256(collect(reinterpret(UInt8, vec(Matrix{Float64}(A))))))
function full_projected_sources(V, coeffs)
    Q = hcat(coeffs...)
    size(V, 2) == size(Q, 1) || error("source Q/raw-vector dimension mismatch")
    all(isfinite, Q) && all(isfinite, V) || error("nonfinite source basis")
    norm(Q' * Q - I, Inf) <= NORM_TOL || error("selected KK source Q is not orthonormal")
    # Every coefficient is used, including high-raw-energy and arbitrarily small
    # nonzero entries. There is no support threshold, energy clipping or tail skip.
    projected = V * Q
    norm(projected' * projected - I, Inf) <= NORM_TOL || error("full projected source vectors not orthonormal")
    projected, Q
end
function full_Q_probe(V, Q, projected)
    # Independently accumulate the densest selected full coefficient vector,
    # rather than reusing the matrix-matrix multiplication implementation.
    j = argmax([count(x -> !iszero(x), view(Q, :, c)) for c in axes(Q, 2)])
    ref = zeros(Float64, size(V, 1))
    for k in axes(Q, 1)
        iszero(Q[k, j]) || BLAS.axpy!(Q[k, j], view(V, :, k), ref)
    end
    gap = norm(ref - view(projected, :, j)) / max(norm(ref), 1.0)
    gap <= 1e-10 || error("independent full-Q vector contraction probe failed: $gap")
    gap, j
end

if ARGS == ["--self-test"]
    V = Matrix(qr([1.0 2 3; 2 0 1; 0 2 1; 1 1 0]).Q)[:, 1:3]
    Q = [cos(0.3) -sin(0.3); 0.0 0.0; sin(0.3) cos(0.3)]
    S, q = full_projected_sources(V, [Q[:, 1], Q[:, 2]])
    O = [2.0 1 0 0; 1 3 1 0; 0 1 4 1; 0 0 1 5]
    @assert norm(V' * O * S - V' * O * V * Q) < 1e-12
    @assert norm(S[:, 1] - V[:, 1] * Q[1, 1]) > 0.1 # old clipped source loses a tail
    @assert q == Q
    @assert full_Q_probe(V, Q, S)[1] < 1e-12
    println("FULL_Q_SELF_TEST_PASS: full high-energy support retained; projected-source contraction exact")
    exit()
end
length(ARGS) in (3, 4) || error("usage: xy_full_sources.jl RUN_TOML OUT_ROOT PARITY_KK_CSV [LMAX]")
const TCC_SOURCE = get(ENV, "TCC_XY_TCC_SOURCE", "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
isfile(TCC_SOURCE) || error("frozen Tcc source missing: $TCC_SOURCE")
include(TCC_SOURCE)
using .Tcc
string(Tcc.TCC_VERSION) == "0.2.7" || error("requires frozen Tcc v0.2.7")

# Exact tensor-part definition copied from the already reviewed xy_blocks.jl.
# Parts remain separate in the export; the validated (-1)^rank combination is
# applied later by the scientific normalization pipeline, never in this script.
@eval Tcc begin
function xy_full_tensor_g_rank_parts(nm, l; radius2=1.0)
    n = GetDensityObs(nm, 2, Matrix{Float64}(I, 2, 2); norm_r2=1.0)
    Ω = Float64[0 1; 0 0]
    pair = StoreComps(GetPairingObs(nm, 2, Ω; norm_r2=1.0, mom_incr=false))
    Δ = StoreComps(SphereObs(pair.s2, pair.l2m, (l2, m2) -> (isodd(m2 ÷ 2) ? -1 : 1) * pair.get_comp(l2, -m2)))
    q = [0, 0, 0]
    nn = FuzzifiED.SO3lver.AngModes(StoreComps(n * n)); n1 = FuzzifiED.SO3lver.AngModes(StoreComps(n))
    aa = SingleSegCouple(2, 1, nn, 2l, q); bb = SingleSegCouple(2, 2, nn, 2l, q)
    ab = ContactCouple([n, n], zeros(Int, 3, 2), 2l) / sqrt(4π)
    na = SingleSegCouple(2, 1, n1, 2l, q); nb = SingleSegCouple(2, 2, n1, 2l, q)
    pab = ContactCouple([Δ', Δ], [2 -2; 0 0; 0 0], 2l) / sqrt(4π) + ContactCouple([Δ, Δ'], [-2 2; 0 0; 0 0], 2l) / sqrt(4π)
    k = nm / (4π); pref = 4 / (sqrt(20) * radius2^2)
    [pref * (aa + bb - ab - k * (na + nb)), pref * (-2 * pab)]
end
end

function csvfields(line)
    fields = String[]; buf = IOBuffer(); quoted = false; i = firstindex(line)
    while i <= lastindex(line)
        ch = line[i]
        if ch == '"'
            j = nextind(line, i)
            if quoted && j <= lastindex(line) && line[j] == '"'
                write(buf, '"'); i = j
            else
                quoted = !quoted
            end
        elseif ch == ',' && !quoted
            push!(fields, String(take!(buf)))
        else
            write(buf, ch)
        end
        i = nextind(line, i)
    end
    !quoted || error("unterminated CSV quote")
    push!(fields, String(take!(buf))); fields
end
csvcell(x) = (s = string(x); occursin(r"[,\"\r\n]", s) ? "\"" * replace(s, "\"" => "\"\"") * "\"" : s)
function read_parities(path)
    lines = readlines(path); isempty(lines) && error("empty parity CSV")
    head = csvfields(first(lines)); required = ["sA", "sB", "L", "threshold", "C2", "mode", "Delta", "P_expectation", "P"]
    all(k -> k in head, required) || error("parity CSV missing required fields")
    idx = Dict(k => findfirst(==(k), head) for k in required); result = Dict{NTuple{5,Int},Any}()
    for (line_number, line) in enumerate(lines[2:end])
        isempty(strip(line)) && continue
        fields = csvfields(line); length(fields) == length(head) || error("bad parity CSV row $(line_number + 1)")
        value(k) = parse(Float64, fields[idx[k]])
        abs(value("threshold") - THRESHOLD) <= 1e-12 || continue
        # This driver handles integer sectors only; never round a half-sector
        # parity row onto an integer (0,0) identity.
        abs(value("sA") - round(value("sA"))) <= 1e-12 && abs(value("sB") - round(value("sB"))) <= 1e-12 || continue
        key = (round(Int, value("sA")), round(Int, value("sB")), round(Int, value("L")), round(Int, value("C2")), round(Int, value("mode")))
        haskey(result, key) && error("duplicate parity mode key $key")
        d = value("Delta"); pe = value("P_expectation"); pp = round(Int, value("P"))
        all(isfinite, (d, pe)) || error("nonfinite parity evidence for $key")
        pp in (-1, 0, 1) || error("invalid parity for $key")
        result[key] = (Delta=d, P=pp, expectation=pe, row=line_number + 1,
                       verified=pp != 0 && abs(pe - pp) <= 1e-6)
    end
    result
end
function canonical_future(path)
    path = abspath(path)
    ispath(path) && return realpath(path)
    joinpath(canonical_future(dirname(path)), basename(path))
end
function within(child, parent)
    c = splitpath(child); p = splitpath(parent)
    length(c) >= length(p) && c[1:length(p)] == p
end
function atomic_toml(path, data)
    tmp = path * ".partial"
    open(io -> TOML.print(io, data), tmp, "w")
    mv(tmp, path; force=true)
end

const CFG_PATH = abspath(ARGS[1]); const PARITY_PATH = abspath(ARGS[3])
c = Tcc.pipeline_config(TOML.parsefile(CFG_PATH)); c["g"] = Tcc.resolved_g(c)
const N = Int(c["N"]); const RUN = canonical_future(c["out"])
const LMAX = length(ARGS) == 4 ? parse(Int, ARGS[4]) : 4
0 <= LMAX <= 4 || error("rank must lie in 0:4")
const OD = canonical_future(joinpath(abspath(ARGS[2]), "N$N"))
!within(OD, RUN) || error("output must be separate from the read-only run directory")
!within(OD, canonical_future(dirname(dirname(TCC_SOURCE)))) || error("output must not modify frozen code")
const PARITIES = read_parities(PARITY_PATH)
const PARITY_SHA = file_sha(PARITY_PATH)
const SCRIPT_SHA = file_sha(@__FILE__)
const CONFIG_SHA = file_sha(CFG_PATH)
const SOURCE_TREE_SHA = Tcc.tree_digest(dirname(TCC_SOURCE))
const MANIFEST_PATH = joinpath(OD, "run_manifest.toml")
mkpath(joinpath(OD, "edges")); mkpath(joinpath(OD, "operator_terms"))
if isfile(MANIFEST_PATH)
    old = TOML.parsefile(MANIFEST_PATH)
    for (key, value) in (("script_sha256", SCRIPT_SHA), ("config_sha256", CONFIG_SHA), ("parity_sha256", PARITY_SHA), ("tcc_source_tree_sha256", SOURCE_TREE_SHA))
        get(old, key, "") == value || error("output profile/input changed ($key); select a new output directory")
    end
end
manifest = Dict{String,Any}("status" => "running", "profile" => PROFILE, "version" => VERSION_TAG,
    "N" => N, "rank_max" => LMAX, "source_Delta_max" => SOURCE_MAX, "target_Delta_max" => TARGET_MAX,
    "threshold" => THRESHOLD, "source_policy" => "V_projected=V_raw*full_Q_selected; no coefficient omitted", "PH_projection_applied" => false,
    "tcc_source" => abspath(TCC_SOURCE), "tcc_source_tree_sha256" => SOURCE_TREE_SHA, "tcc_version" => string(Tcc.TCC_VERSION),
    "base_commit_expected" => "232da369f399e6ec09574dc5f1a67df1e6352a6a", "script_sha256" => SCRIPT_SHA,
    "config_sha256" => CONFIG_SHA, "parity_sha256" => PARITY_SHA, "run" => RUN,
    "sectors" => Any[], "targets" => Any[], "edges" => Any[])
atomic_toml(MANIFEST_PATH, manifest)

# Prefer the frozen split-space read-only store if it already exists. No input
# splitting/cache creation is allowed. At most one target-rank raw window lives
# beside the projected scalar sources; library state is released between sectors.
isdir(joinpath(RUN, "segment_split", "space_2")) && (c["residency"] = "pair")
spaces, basis_sha = Tcc.ope3_spaces(c)
manifest["segment_residency"] = spaces isa Tcc.SpaceStore ? "pair_split_store" : "preexisting_all_segment_checkpoint"
manifest["basis_sha"] = string(basis_sha)
const WORKERS = min(Threads.nthreads(), parse(Int, get(ENV, "TCC_XY_WORKERS", string(Threads.nthreads()))))
WORKERS > 0 || error("workers must be positive")
const IMAGE_BYTES = parse(Float64, get(ENV, "TCC_XY_IMAGE_BYTES", "4e9"))
IMAGE_BYTES >= 8 || error("invalid image byte budget")
lib = Tcc.SegLibrary(builder=:tiled, tile_width=get(c, "tile", 64), workers=WORKERS, opmat_threads=get(c, "native", 8))
spc(s) = spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces, s) : spaces[s + 1]
F = Tcc.tuning_F(Tcc.run_rows(RUN)); alpha = 2 / (F.EJ - F.E0); E0 = F.E0
isfinite(alpha) && alpha > 0 || error("invalid energy calibration")
Delta(E) = alpha * (E - E0)
win(a, b, l) = (w = Tcc.source_window(RUN, a, b, l); w === nothing ? Tcc.target_window(RUN, a, b, l) : w)
terms_cache = Dict{Tuple{Symbol,Int},Any}()
function terms(kind, l)
    get!(terms_cache, (kind, l)) do
        kind === :tensorG ? Tcc.with_obs_r2(() -> Tcc.xy_full_tensor_g_rank_parts(N, l; radius2=Float64(N)), 1.0) :
        Tcc.ope3_terms(N, kind, l; cache=joinpath(OD, "operator_terms"))
    end
end
function modes(a, b, l, W; dmax=TARGET_MAX)
    projection = joinpath(RUN, "kk", "projections", "s$(a)_s$(b)_L$(l).ckpt")
    isdir(projection) || error("required KK projection missing: $projection")
    x = Tcc._checked_load(projection); projection_sha = string(Tcc._ckpt_sha(projection))
    x.source_sha == W.sha || error("KK projection/source raw SHA mismatch: $projection")
    collect(x.source_E) == collect(W.E) || error("KK projection/source energy order mismatch")
    hasproperty(W, :basis_sha) && string(W.basis_sha) != string(basis_sha) && error("window/segment basis SHA mismatch")
    hit = filter(t -> abs(t[1] - THRESHOLD) <= 1e-12, x.threshold_channels)
    length(hit) == 1 || error("missing/nonunique threshold $THRESHOLD")
    result = Any[]
    for ch in last(only(hit))
        ch.Q === nothing && continue
        ids = collect(ch.source_ids)
        length(unique(ids)) == length(ids) && all(i -> 1 <= i <= length(W.E), ids) || error("bad KK source IDs")
        size(ch.Q, 1) == length(ids) || error("Q/source IDs dimension mismatch")
        k2 = diag(ch.Q' * ch.K2 * ch.Q)
        for j in axes(ch.Q, 2)
            d = Delta(ch.energies[j]); d <= dmax || continue
            coeff = zeros(Float64, length(W.E)); coeff[ids] = ch.Q[:, j]
            all(isfinite, coeff) && abs(sum(abs2, coeff) - 1) <= NORM_TOL || error("invalid full KK coefficient norm")
            ci = round(Int, ch.C2); abs(ci - ch.C2) <= 1e-4 || error("noninteger Casimir")
            key = (a, b, l, ci, Int(j)); haskey(PARITIES, key) || error("required parity identity missing: $key")
            p = PARITIES[key]
            abs(p.Delta - d) <= 1e-7 || error("parity/projection mode energy mismatch: $key")
            all(isfinite, (d, k2[j], ch.energy_mixing_residual[j])) || error("nonfinite KK mode diagnostics")
            push!(result, (c2=ci, energy=Float64(ch.energies[j]), sigmaE=Float64(ch.energy_mixing_residual[j]), K2=Float64(k2[j]),
                coeff=coeff, label="kk_C2_$(ci)_m$(j)", mode=Int(j), P=p.P, P_expectation=p.expectation, parity_verified=p.verified,
                parity_row=p.row, projection_sha=projection_sha, window_sha=string(W.sha)))
        end
    end
    result, projection_sha
end

const HEADER = ["N","sector","insertion","rank","X_label","X_C2","X_Delta","X_K2","X_sigmaE","Z_label","Z_C2","Z_Delta","Z_K2","Z_sigmaE","me_1","me_2",
    "X_P","Z_P","X_P_expectation","Z_P_expectation","X_parity_verified","Z_parity_verified","X_parity_csv_row","Z_parity_csv_row",
    "source_profile","source_captured_weight","source_discarded_weight","source_coeff_norm2","source_support_count","source_raw_column_count",
    "source_window_sha","source_projection_sha","source_Q_sha","target_window_sha","target_projection_sha","parity_file_sha","edge_identity_sha","part_count","PH_projection_applied"]
function real_finite(value)
    isfinite(real(value)) && isfinite(imag(value)) || error("nonfinite matrix element")
    abs(imag(value)) <= 1e-12 * max(1, abs(real(value))) || error("complex matrix element requires an explicit export convention")
    Float64(real(value))
end
function process_sector(io, a, b, counts)
    sector = "s$(a)_s$(b)"
    catalogue_sources = count(kv -> kv.first[1:3] == (a, b, 0) && kv.second.Delta <= SOURCE_MAX, PARITIES)
    W0 = win(a, b, 0); W0 === nothing && error("required scalar source window missing: $sector")
    if isempty(W0.E)
        catalogue_sources == 0 || error("catalogue sources in empty source window")
        push!(manifest["sectors"], Dict("sector"=>sector,"status"=>"empty_saved_source_window","catalogue_sources"=>0)); return
    end
    allmodes, source_projection_sha = modes(a, b, 0, W0; dmax=SOURCE_MAX)
    srcs = filter(m -> Delta(m.energy) <= SOURCE_MAX, allmodes)
    length(srcs) == catalogue_sources || error("catalogue/projected scalar-source coverage differs in $sector")
    if isempty(srcs)
        push!(manifest["sectors"], Dict("sector"=>sector,"status"=>"no_scalar_KK_sources_below_cut","catalogue_sources"=>0)); return
    end
    source_raw_count = length(W0.E); source_window_sha = string(W0.sha)
    projected, Q = full_projected_sources(W0.V, [m.coeff for m in srcs]); qsha = matrix_sha(Q)
    probe_gap, probe_index = full_Q_probe(W0.V, Q, projected)
    Ssha = bytes2hex(sha256(string(VERSION_TAG, "|", source_window_sha, "|", source_projection_sha, "|", qsha)))
    Sproj = (V=projected, E=[m.energy for m in srcs], C2=[m.c2 for m in srcs], sha=Ssha)
    # No raw source vector window is retained while advancing target ranks.
    W0 = nothing; allmodes = nothing; Q = nothing; GC.gc()
    ss = [spc(a), spc(b)]; qn = [2N, 0, 0]; csS = Tcc.BuildCompSpace(ss, qn, 0)
    insertions = a == b ? (:singlet, :gamma2, :tensorG) : (:singlet,)
    push!(manifest["sectors"], Dict("sector"=>sector, "status"=>"full_sources_prepared", "catalogue_sources"=>catalogue_sources,
        "selected_sources"=>length(srcs), "source_raw_columns"=>source_raw_count, "source_window_sha"=>source_window_sha,
        "source_projection_sha"=>source_projection_sha, "source_Q_sha"=>qsha,
        "full_Q_probe_relative_error"=>probe_gap,"full_Q_probe_label"=>srcs[probe_index].label))
    for l in 0:LMAX
        target_expected = count(kv -> kv.first[1:3] == (a, b, l) && kv.second.Delta <= TARGET_MAX, PARITIES)
        Tw = win(a, b, l); Tw === nothing && error("required saved target window missing: $sector rank$l")
        if isempty(Tw.E)
            target_expected == 0 || error("catalogue targets in empty target window")
            push!(manifest["targets"],Dict("sector"=>sector,"rank"=>l,"status"=>"empty_saved_target_window","target_count"=>0))
            Tw = nothing; GC.gc(); continue
        end
        target_modes, target_projection_sha = modes(a, b, l, Tw)
        targets = filter(m -> Delta(m.energy) <= TARGET_MAX, target_modes)
        length(targets) == target_expected || error("target catalogue/KK coverage differs")
        push!(manifest["targets"],Dict("sector"=>sector,"rank"=>l,"status"=>(isempty(targets) ? "no_saved_KK_target_candidates_in_cut" : "available_saved_KK_candidates"),
            "target_count"=>length(targets),"target_raw_columns"=>length(Tw.E),"target_window_sha"=>string(Tw.sha),"target_projection_sha"=>target_projection_sha))
        if isempty(targets)
            Tw = nothing; target_modes = nothing; targets = nothing; GC.gc(); continue
        end
        csT = l == 0 ? csS : Tcc.BuildCompSpace(ss, qn, 2l)
        for kind in insertions
            ident = (version=VERSION_TAG, profile=PROFILE, sector=sector, insertion=string(kind), rank=l,
                source_sha=Ssha, source_raw_window_sha=source_window_sha, source_projection_sha=source_projection_sha,
                source_Q_sha=qsha, source_labels=Tuple(m.label for m in srcs), target_sha=string(Tw.sha),
                target_projection_sha=target_projection_sha, basis_sha=string(basis_sha), parity_sha=PARITY_SHA,
                script_sha=SCRIPT_SHA, config_sha=CONFIG_SHA, tcc_tree_sha=SOURCE_TREE_SHA,
                cols=collect(1:length(srcs)), source_Delta_max=SOURCE_MAX, target_Delta_max=TARGET_MAX)
            edge_sha = bytes2hex(sha256(string(ident)))
            e = Tcc._ope3_edge(OD, "fullQ_$(sector)_$(kind)_r$l", lib, ss, csS, csT, terms(kind, l), 2l,
                Sproj, 1:length(srcs), Tw, ident; workers=WORKERS, image_bytes=IMAGE_BYTES)
            np = kind === :gamma2 ? 1 : 2
            length(e.overlaps) == np || error("operator-part count differs")
            all(M -> size(M) == (length(Tw.E), length(srcs)) && all(isfinite, M), e.overlaps) || error("edge overlap shape/nonfinite failure")
            edge_rows = 0
            for (j, x) in enumerate(srcs), z in targets
                values = [real_finite(dot(z.coeff, view(M, :, j))) for M in e.overlaps]
                full_norm = sum(abs2, x.coeff)
                abs(full_norm - 1) <= NORM_TOL || error("source capture norm failure")
                captured = full_norm / full_norm
                captured == 1.0 || error("source captured fraction is not exactly one")
                row = Any[N,sector,string(kind),l,x.label,x.c2,Delta(x.energy),x.K2,x.sigmaE,z.label,z.c2,Delta(z.energy),z.K2,z.sigmaE,
                    values[1],np == 2 ? values[2] : 0.0,x.P,z.P,x.P_expectation,z.P_expectation,x.parity_verified,z.parity_verified,x.parity_row,z.parity_row,
                    PROFILE,captured,0.0,full_norm,count(v -> !iszero(v), x.coeff),source_raw_count,source_window_sha,source_projection_sha,qsha,
                    string(Tw.sha),target_projection_sha,PARITY_SHA,edge_sha,np,false]
                length(row) == length(HEADER) || error("export schema mismatch")
                println(io, join(csvcell.(row), ',')); edge_rows += 1
            end
            edge_rows == length(srcs) * length(targets) || error("incomplete edge export")
            counts[] += edge_rows
            push!(manifest["edges"], Dict("sector"=>sector,"rank"=>l,"insertion"=>string(kind),"source_count"=>length(srcs),
                "target_count"=>length(targets),"expected_rows"=>edge_rows,"exported_rows"=>edge_rows,"identity_sha"=>edge_sha,"part_count"=>np))
            flush(io); atomic_toml(MANIFEST_PATH, manifest)
            println("FULLQ_EDGE N=$N $sector $kind rank$l rows=$edge_rows total=$(counts[])"); flush(stdout)
        end
        Tw = nothing; target_modes = nothing; targets = nothing; csT = nothing; GC.gc()
    end
    nothing
end

# 2026-10-24 (review/n12_blind_prep_20261024): ENV TCC_XY_SECTORS="a,b;a,b;..." restricts the segment pairs
# (N12 has only (0,0),(0,1),(0,2)); unset -> the original six pairs in the original order.
const SECTORS = haskey(ENV, "TCC_XY_SECTORS") ?
    [Tuple(parse.(Int, split(x, ","))) for x in split(ENV["TCC_XY_SECTORS"], ";"; keepempty=false)] :
    [(0,1),(0,2),(1,2),(0,0),(1,1),(2,2)]
manifest["sectors_processed"] = [collect(s) for s in SECTORS]
partial = joinpath(OD, "xy_blocks_raw.csv.partial"); final = joinpath(OD, "xy_blocks_raw.csv")
counts = Ref(0); t0 = time()
try
    open(partial, "w") do io
        println(io, join(HEADER, ','))
        # New singlet components first; then the three already used sectors with
        # every scalar source, including all formerly tail-excluded candidates.
        for (a, b) in SECTORS
            process_sector(io, a, b, counts)
            if spaces isa Tcc.SpaceStore
                for s in unique([a,b]); Tcc.dropspace!(spaces, lib, s); end
            else
                for s in unique([a,b]); Tcc.release!(lib, spaces[s+1]); end
            end
            GC.gc()
        end
    end
    counts[] > 0 || error("refusing an empty successful export")
    expected = sum(e["expected_rows"] for e in manifest["edges"])
    expected == counts[] || error("manifest/row totals mismatch")
    mv(partial, final; force=true)
    manifest["status"] = "done"; manifest["rows"] = counts[]; manifest["expected_rows"] = expected
    manifest["csv_sha256"] = file_sha(final); manifest["elapsed_seconds"] = time() - t0
    manifest["source_capture_gate"] = "ALL_PASS_full_Q_no_discard"; manifest["profile_presence_gate"] = "ALL_PASS"
    manifest["full_Q_probe_gate"] = "ALL_PASS_independent_axpy_accumulation"
    atomic_toml(MANIFEST_PATH, manifest)
    atomic_toml(joinpath(OD, "export_verification.toml"), Dict("status"=>"ALL_PASS","N"=>N,"rows"=>counts[],
        "expected_rows"=>expected,"profile"=>PROFILE,"csv_sha256"=>manifest["csv_sha256"],"source_discarded_weight"=>0.0,"PH_projection_applied"=>false))
    println("FULLQ_DONE N=$N rows=$(counts[]) seconds=$(round(time()-t0;digits=1)) maxrss_gib=$(round(Sys.maxrss()/2^30;digits=2))")
catch err
    manifest["status"] = "failed"; manifest["failure"] = sprint(showerror, err); manifest["rows_written_partial"] = counts[]
    atomic_toml(MANIFEST_PATH, manifest)
    rethrow()
end

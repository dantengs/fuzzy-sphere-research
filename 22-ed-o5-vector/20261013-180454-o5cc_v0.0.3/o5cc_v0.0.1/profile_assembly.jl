# v0.0.2: stage-by-stage time and memory of block assembly (where does the peak come from?).
# usage: julia --threads=16,1 profile_assembly.jl N channel mode out.toml
#   mode = baseline | o5cc   (o5cc = target reflection sector, same as bench.jl)
# A sampler on the interactive thread records the maximum working set inside every stage.
include(joinpath(@__DIR__, "common_cc.jl"))

const SAMPLE = Ref(0)            # running maximum of the current working set (bytes)
const RUN = Ref(true)
cur_rss() = memory()["current_rss_bytes"]
function sampler()
    while RUN[]
        r = cur_rss(); r > SAMPLE[] && (SAMPLE[] = r)
        sleep(0.2)
    end
end

function pstage(f, r, name; gc_after=true)
    GC.gc(); before = cur_rss(); SAMPLE[] = before
    t = @timed f()
    inside = max(SAMPLE[], cur_rss())
    after_nogc = cur_rss()
    gc_after && GC.gc()
    after = cur_rss()
    G = 2.0^30
    r["stages"][name] = Dict("seconds" => t.time, "allocated_GiB" => t.bytes / G, "gc_seconds" => t.gctime,
        "rss_before_GiB" => before / G, "rss_max_inside_GiB" => inside / G,
        "rss_after_nogc_GiB" => after_nogc / G, "rss_after_gc_GiB" => after / G,
        "peak_process_GiB" => memory()["peak_rss_bytes"] / G)
    push!(r["order"], name)
    println(rpad(name, 22), " t=", round(t.time; digits=1), "s  before=", round(before / G; digits=2),
            " max=", round(inside / G; digits=2), " after=", round(after / G; digits=2), " GiB"); flush(stdout)
    t.value
end
osize(x) = Base.summarysize(x) / 2.0^30

function components(space, cpd, r, tag, native)
    ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
    sgop = pstage(r, "$(tag)_segment_ops") do
        BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=native, disp_std=false)
    end
    r["sizes"]["$(tag)_segment_ops_GiB"] = osize(sgop)
    op = pstage(r, "$(tag)_composite_9j"; gc_after=false) do
        first(build_cached_rectangular(space, cpd, sgop; num_th=1))
    end
    r["sizes"]["$(tag)_composite_op_GiB"] = osize(op)
    r["sizes"]["$(tag)_mat9j_only_GiB"] = osize(op.mat9j)
    prep = pstage(r, "$(tag)_prepare"; gc_after=false) do
        prepare_action(op)
    end
    r["sizes"]["$(tag)_prepared_GiB"] = osize(prep)
    r["sizes"]["$(tag)_prepared_tasks"] = length(prep.tasks)
    act = pstage(r, "$(tag)_release_op") do
        op = nothing; sgop = nothing
        thread_action(prep; workers=Threads.nthreads())
    end
    r["sizes"]["$(tag)_final_action_GiB"] = osize(act)
    act
end

function main(args)
    n = parse(Int, args[1]); chname = args[2]; mode = args[3]; out = args[4]
    ch = only(c for c in CHANNELS if c[1] == chname)
    _, L, q1, q2, p, c, count = ch
    native = Threads.nthreads(); cc_setup!(native)
    r = Dict{String,Any}("n" => n, "channel" => chname, "mode" => mode, "threads" => native,
                         "stages" => Dict{String,Any}(), "sizes" => Dict{String,Any}(), "order" => String[])
    smp = Threads.@spawn :interactive sampler()
    y1 = mode == "o5cc" && q1 == 0 ? 1 : nothing
    y2 = mode == "o5cc" && q2 == 0 ? 1 : nothing
    seg = pstage(r, "basis") do
        mode == "baseline" ? build_pruned_segments(n; L, q1, q2, parity=p, num_th=native) :
                             build_reflected_segments(n; L, q1, q2, parity=p, y1, y2, num_th=native)
    end
    space = mode == "baseline" ? build_pruned_space(seg) : build_reflected_space(seg)
    r["dim"] = space.dim; r["sizes"]["segment_spaces_GiB"] = osize(seg)
    terms = pstage(r, "model_terms") do
        (build_model(n).hamiltonian, build_casimir(n).couplings)
    end
    H = components(space, terms[1], r, "H", native)
    C = components(space, terms[2], r, "C2", native)
    r["sizes"]["H_plus_C2_actions_GiB"] = osize((H, C))
    x = normalize(randn(MersenneTwister(1), space.dim))
    pstage(r, "one_H_and_C2_action") do
        H(x); C(x); nothing
    end
    RUN[] = false; wait(smp)
    r["peak_process_GiB"] = memory()["peak_rss_bytes"] / 2.0^30
    save_atomic(out, r)
    println("dim=", space.dim, " peak=", round(r["peak_process_GiB"]; digits=2), " GiB")
end
main(ARGS)

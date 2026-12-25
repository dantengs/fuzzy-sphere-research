include(joinpath(@__DIR__, "common.jl"))
N = parse(Int, ARGS[1]); c = Symbol(ARGS[2]); l = parse(Int, ARGS[3]); act = Threads.nthreads()
spaces = build_segment_spaces(N); half = build_half_segment(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=8)
WB = PointSplit.weight_basis(); M = WB[c][1][1]
pf, _ = PointSplit.component_parts(N, M); pr, _ = PointSplit.component_parts(N, conj(M))
ssd = [spaces[1], spaces[1]]; ssf, qn = PointSplit.target_sector(c, N, spaces, half)
cs0 = BuildCompSpace(ssd, [2N, 0, 0], 0; disp_std=false); csT = BuildCompSpace(ssf, qn, 2l; disp_std=false)
cf = PointSplit.component_cpd(pf, l); cr = PointSplit.component_cpd(pr, l)
sg, fac = segops_shared!(lib, ssd, cf; spaces_f=ssf); opf = absorb!(BuildCompOperator(cs0, csT, cf, sg, 2l; disp_std=false, num_th=act), fac)
sg2, fac2 = segops_shared!(lib, ssf, cr; spaces_f=ssd); opr = absorb!(BuildCompOperator(csT, cs0, cr, sg2, 2l; disp_std=false, num_th=act), fac2)
Fm = Tcc.act_block!(zeros(csT.dim, cs0.dim), opf, Matrix(1.0I, cs0.dim, cs0.dim); workers=act)
Rm = Tcc.act_block!(zeros(cs0.dim, csT.dim), opr, Matrix(1.0I, csT.dim, csT.dim); workers=act)
k = argmax(abs.(Fm)); cst = Rm'[k] / Fm[k]
D = Rm' - cst * Fm
println("dims ", cs0.dim, " -> ", csT.dim, "  const ", cst, "  max|R^T - c F| ", maximum(abs, D), " (max|F| ", maximum(abs, Fm), ")")
# locate offending target rows by (composite sector, channel)
bad = findall(x -> abs(x) > 1e-8 * maximum(abs, Fm), D)
rowsbad = unique(i[1] for i in bad); colsbad = unique(i[2] for i in bad)
function where_(cs, i)
    for isec in axes(cs.idsec, 2), ich in eachindex(cs.chs[isec])
        cs.ptr_st[isec][ich] <= i < cs.ptr_st[isec][ich+1] || continue
        secs = [cs.sgsp[p].sec[:, cs.idsec[p, isec]] for p in 1:2]
        return (isec=isec, secA=secs[1], secB=secs[2], ch=cs.chs[isec][ich])
    end
end
println("bad entries ", length(bad), " rows ", length(rowsbad), " cols ", length(colsbad))
for w in unique([where_(csT, i) for i in rowsbad])[1:min(end, 20)]; println("  target ", w); end
for w in unique([where_(cs0, i) for i in colsbad])[1:min(end, 10)]; println("  source ", w); end
# per-entry ratio pattern
rat = [Rm'[i] / Fm[i] for i in bad if abs(Fm[i]) > 1e-10]
println("ratios on bad entries: ", unique(round.(rat ./ cst; digits=6))[1:min(end, 10)])
println("bad entries with F == 0: ", count(i -> abs(Fm[i]) < 1e-12, bad), "  with R == 0: ", count(i -> abs(Rm'[i]) < 1e-12, bad))

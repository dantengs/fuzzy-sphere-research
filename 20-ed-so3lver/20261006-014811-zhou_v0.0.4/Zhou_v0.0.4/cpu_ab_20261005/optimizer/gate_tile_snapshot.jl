#!/usr/bin/env julia
# Run with JULIA_LOAD_PATH="<this directory>/vendor/FuzzifiED.jl:@stdlib".
# The pinned original segment source is read and renamed in memory, never edited.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA

length(ARGS) in (2, 3) || error("usage: gate_tile.jl N pinned_seg_operator.jl [tile_width]")
nm = parse(Int, ARGS[1])
nm in (4, 6) || error("N4/N6 physics gates only")
original_source = abspath(ARGS[2])
tile_width = length(ARGS) == 3 ? parse(Int, ARGS[3]) : 3
tile_width > 0 || error("tile_width must be positive")
FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = 1
BLAS.set_num_threads(1)

original = read(original_source, String)
begin_marker = "function BuildSegOperator(sgspd :: AbstractSegSpace{T}"
end_marker = "\nBuildSegOperator(sgspd :: AbstractSegSpace"
a = findfirst(begin_marker, original)
a === nothing && error("original builder start not found")
b = findnext(end_marker, original, last(a) + 1)
b === nothing && error("original builder end not found")
reference = original[first(a):prevind(original, first(b))]
reference = replace(reference, "function BuildSegOperator(" =>
                    "function BuildSegOperatorReference("; count=1)
Base.include_string(FuzzifiED.SO3lver, reference, original_source)
ref_build = FuzzifiED.SO3lver.BuildSegOperatorReference
println("pinned_seg_sha256=", bytes2hex(open(sha256, original_source)))
println("tiled_seg_sha256=", bytes2hex(open(sha256,
    joinpath(dirname(pathof(FuzzifiED)), "so3lver", "core", "seg_operator.jl"))))

ne = 2nm
s = (nm - 1) / 2
qnd = [GetNeQNDiag(ne), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
lzlp = GetLzLpTerms(nm, 2)
c2terms = GetC2Terms(nm, 2, :SU)
sectors = stack([[n, ((nm + 1) * n) % 2, 0] for n in 0:ne])
total_sector = [ne, 0, 0]
delta = GetPairingMod(nm, 2, [0 1; 0 0])
density = GetDensityMod(nm, 2, [1 0; 0 1])
nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
     SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
     2 * CoupleDecomps([density, density], ConvPsPot(RecoupleAngMom(s, [1]))...,
                       [0 0; 0 0; 0 0])
dd = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
     SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
     CoupleDecomps([delta', delta], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
     CoupleDecomps([delta, delta'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
hamiltonian = nn - 0.9437 * dd
sgc2 = GetC2Terms(nm, 2, :SU) + 0.5 * GetPolTerms(nm, 2)
cross_phase = isodd(nm) ? -0.5 : 0.5
casimir = SingleSegCouple(2, 1, sgc2, [0, 0, 0]) +
          SingleSegCouple(2, 2, sgc2, [0, 0, 0]) +
          CoupleDecomps([density, density],
              ConvPsPot(Dict([2s-l => cross_phase for l in 0:2s]))...,
              [0 0; 0 0; 0 0]) +
          CoupleDecomps([delta', delta],
              ConvPsPot(Dict([2s-l => -1 for l in 0:2:2s]))...,
              [2 -2; 0 0; 0 0]) +
          CoupleDecomps([delta, delta'],
              ConvPsPot(Dict([2s-l => -1 for l in 0:2:2s]))...,
              [-2 2; 0 0; 0 0])

segspaces = BuildSegSpaces(ne, sectors, qnd, lzlp, c2terms,
                          [Float64[x*(x+1)] for x in 0:2])
selected = [segspaces[2], segspaces[3]]

function reference_ops(cpd)
    result = Matrix{SegOperator}(undef, 2, length(cpd))
    for d in eachindex(cpd), p in 1:2
        result[p, d] = ref_build(selected[p], selected[p], cpd[d].amd[p],
                                 cpd[d].ch[1, p], cpd[d].sec[:, p]; num_th=1)
    end
    result
end

function check_segments(name, cpd)
    ref = reference_ops(cpd)
    tile = BuildSegOperators(selected, cpd; num_th=1, tile_width, disp_std=false)
    populated = 0
    fallback = 0
    maxabs = 0.0
    for d in eachindex(cpd), p in 1:2
        a, b = ref[p, d], tile[p, d]
        a.colptr == b.colptr || error("$name colptr differs p=$p d=$d")
        a.rowid == b.rowid || error("$name rowid differs p=$p d=$d")
        for j in axes(selected[p].sec, 2)
            for e in a.colptr[j]:(a.colptr[j+1]-1)
                i = a.rowid[e]
                ra, rb = a.elmat[e], b.elmat[e]
                for jl in axes(ra, 2), il in axes(ra, 1)
                    isassigned(ra, il, jl) == isassigned(rb, il, jl) ||
                        error("$name assigned pattern differs p=$p d=$d e=$e")
                    isassigned(ra, il, jl) || continue
                    size(ra[il,jl]) == size(rb[il,jl]) || error("$name reduced shape differs")
                    maxabs = max(maxabs, maximum(abs, ra[il,jl] .- rb[il,jl]; init=0.0))
                    populated += 1
                    ld, lf = selected[p].l_rng[j][jl], selected[p].l_rng[i][il]
                    md, mf = selected[p].sec[2,j], selected[p].sec[2,i]
                    ll = cpd[d].ch[1,p]
                    mm = mf - md
                    if md == 0 && mf == 0 && ll > 0 &&
                       iszero(FuzzifiED.SO3lver.clebschgordan(ld/2, md/2,
                            ll/2, mm/2, lf/2))
                        fallback += 1
                    end
                end
            end
        end
    end
    populated > 0 || error("$name has no populated reduced blocks")
    maxabs <= 1e-9 || error("$name reduced error $maxabs")
    println("$name reduced_blocks=$populated fallback_blocks=$fallback maxabs=$maxabs")
    return ref, tile, fallback
end

rh, th, fh = check_segments("H", hamiltonian)
rc, tc, fc = check_segments("C2", casimir)
fh + fc > 0 || error("N=$nm did not exercise zero-CG fallback")
for l in 0:2
    space = BuildCompSpace(selected, total_sector, 2l)
    space.dim == 0 && continue
    href = BuildCompOperator(space, hamiltonian, rh)
    htile = BuildCompOperator(space, hamiltonian, th)
    cref = BuildCompOperator(space, casimir, rc)
    ctile = BuildCompOperator(space, casimir, tc)
    psi = [sin(0.17*k) + cos(0.11*k) for k in 1:space.dim]
    psi ./= norm(psi)
    for (name, base, test) in (("H", href, htile), ("C2", cref, ctile))
        y0, y1 = base * psi, test * psi
        maxabs = maximum(abs, y0 .- y1; init=0.0)
        rel = norm(y0-y1) / max(norm(y0), eps())
        maxabs <= 1e-9 && rel <= 1e-9 || error("$name Hpsi gate failed L=$l")
        a = Matrix(base; disp_std=false)
        b = Matrix(test; disp_std=false)
        eva = eigvals(Hermitian((a+a')/2))
        evb = eigvals(Hermitian((b+b')/2))
        energy_error = maximum(abs, eva .- evb; init=0.0)
        energy_error <= 1e-8 || error("$name energy gate failed L=$l")
        println("$name L=$l dim=$(space.dim) Hpsi_maxabs=$maxabs Hpsi_relL2=$rel energy_maxabs=$energy_error")
    end
end
println("PASS N=$nm tile_width=$tile_width")

# o5cc_v0.0.10: C2 through the four positive root operators.
#
# C2 = 1/2 sum_g G_g^2 (o5_v0.0.6 build_casimir, generators G_g in the weight basis
# (+e1,-e1,+e2,-e2,z,s)).  Split every generator by weight, G_g = sum_alpha G_{g,alpha}.  Invariance of
# sum_g G_g (x) G_g kills all products with alpha + alpha' != 0, each root space is one-dimensional
# (G_{g,beta} = a_g E_beta with E_beta real) and G_{g,-beta} = G_{g,beta}^dagger, hence
#     C2 = 1/2 sum_g (G_{g,0})^2 + 1/2 sum_{beta>0} kappa_beta (E_b E_b^+ + E_b^+ E_b),   kappa_b = sum_g |a_g|^2.
# On a block of fixed Cartan charges q = (Q1,Q2) the zero-weight part is the number q^T M q, and
# E_b E_b^+ = E_b^+ E_b + [E_b,E_b^+] with [E_b,E_b^+] = d_b . q, so
#     C2|_q = c0(q) + sum_{beta>0} kappa_beta E_beta^+ E_beta,
#     c0(q) = 1/2 q^T M q + 1/2 sum_b kappa_b (d_b . q).
# E_beta is a one-body, orbital-rank-0 operator between two segments (A-C, B-C, A-B, A-B), mapping
# block q to block q + beta.  Instead of the full two-body C2 (three segment pairs x n orbital ranks
# x three channel modes) only 4 forward and 4 backward one-body transitions are assembled.
# Intermediate blocks keep the reflection that commutes with E_beta (Y2 for e1, Y1 for e2).

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra

const RC_WEIGHTS = ((1, 0), (-1, 0), (0, 1), (0, -1), (0, 0), (0, 0))   # +e1 -e1 +e2 -e2 z s
const RC_SEG = (1, 1, 2, 2, 3, 3)
const RC_LOC = (1, 2, 1, 2, 1, 2)
const RC_ROOTS = ((1, 0), (0, 1), (1, 1), (1, -1))

"""Root vectors E_beta (real), kappa_beta, d_beta and the Cartan metric M from the frozen generators."""
function root_data()
    gens = O5Observables222.casimir_generators()
    roots = NamedTuple[]
    for b in RC_ROOTS
        Gs = [ComplexF64[(RC_WEIGHTS[i] .- RC_WEIGHTS[j]) == b ? G[i, j] : 0 for i in 1:6, j in 1:6] for G in gens]
        k = argmax(norm.(Gs)); E = Gs[k] / norm(Gs[k])
        idx = findfirst(x -> abs(x) > 1e-10, E); E = E .* (abs(E[idx]) / E[idx])
        maximum(abs, imag.(E)) < 1e-12 || error("root vector $b is not real up to a phase")
        Er = real.(E)
        a = [sum(conj.(Er) .* G) / sum(abs2, Er) for G in Gs]
        maximum(norm(Gs[g] - a[g] * Er) for g in eachindex(Gs)) < 1e-12 || error("root space $b not one-dimensional")
        kappa = sum(abs2, a)
        D = Er * Er' - Er' * Er
        d = (D[1, 1], D[3, 3])
        norm(D - Diagonal([d[1], -d[1], d[2], -d[2], 0, 0])) < 1e-12 || error("[E,E+] not in the Cartan algebra for $b")
        push!(roots, (beta=b, E=Er, kappa=kappa, d=d))
    end
    M = zeros(2, 2)
    for G in gens
        z = ComplexF64[(RC_WEIGHTS[i] == RC_WEIGHTS[j]) ? G[i, j] : 0 for i in 1:6, j in 1:6]
        x = (real(z[1, 1]), real(z[3, 3]))
        norm(z - Diagonal([x[1], -x[1], x[2], -x[2], 0, 0])) < 1e-12 || error("zero-weight part not Cartan")
        M .+= [x[1] * x[1] x[1] * x[2]; x[2] * x[1] x[2] * x[2]]
    end
    roots, M
end

rc_c0(q, roots, M) = 0.5 * dot(collect(q), M * collect(q)) + 0.5 * sum(r.kappa * (r.d[1] * q[1] + r.d[2] * q[2]) for r in roots)

"""Self-check: c0 on highest weights must be C2(a,b) = (a(a+3)+b(b+1))/2."""
function rc_selfcheck()
    roots, M = root_data()
    err = maximum(abs(rc_c0((a, b), roots, M) - (a * (a + 3) + b * (b + 1)) / 2) for a in 0:4 for b in 0:a)
    err < 1e-12 || error("root C2 constants inconsistent: $err")
    roots, M
end

function _factor(n, f, create::Bool)
    s = RC_SEG[f]; l = RC_LOC[f]; sg = create ? 1 : -1
    op = GetElectronMod(n, 2, l; mom_incr=true); op = create ? op' : op
    sh = zeros(Int64, 5); sh[1] = sg
    s == 1 && (sh[3] = sg * (l == 1 ? 1 : -1))
    s == 2 && (sh[4] = sg * (l == 1 ? 1 : -1))
    f <= 5 && (sh[5] = sg)
    (op, s, sh)
end

"""Couplings of the one-body operator sum_{ij} E[i,j] c+_i c_j (cross-segment entries only)."""
function onebody_couplings(n::Int, E::AbstractMatrix)
    full = GetPolTerms(n, 6, Matrix{Float64}(E))
    rank2 = n - 1
    candidates = CoupleDecomp[]
    for i in 1:6, j in 1:6
        abs(E[i, j]) < 1e-14 && continue
        RC_SEG[i] == RC_SEG[j] && error("intra-segment root entry")
        fi = _factor(n, i, true); fj = _factor(n, j, false)
        lo, hi = RC_SEG[i] < RC_SEG[j] ? (fi, fj) : (fj, fi)
        shift = hcat(lo[3], hi[3])
        two = CoupleDecomps([lo[1], hi[1]], [[rank2 rank2; rank2 0]], [1.0], shift)
        append!(candidates, InsertSegment(3, [lo[2], hi[2]], two))
    end
    couplings = O5Observables222._project_channels(full, candidates)
    err = O5Observables222.Model.coefficient_error(O5Observables222.Model.expand_couplings(couplings), full)
    err < 2e-11 || error("one-body reconstruction failed: $err")
    couplings
end

struct RootC2
    dim::Int
    c0::Float64
    kappa::Vector{Float64}
    fwd::Vector{Any}
    bwd::Vector{Any}
    tin::Vector{Vector{Float64}}
    tout::Vector{Float64}
    info::Dict{String,Any}
end
Base.size(a::RootC2) = (a.dim, a.dim); Base.size(a::RootC2, k::Int) = a.dim
Base.eltype(::RootC2) = Float64
function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::RootC2, x::AbstractVector{Float64})
    @. y = a.c0 * x
    for b in eachindex(a.fwd)
        mul!(a.tin[b], a.fwd[b], x)
        mul!(a.tout, a.bwd[b], a.tin[b])
        k = a.kappa[b]
        @inbounds @simd for i in eachindex(y); y[i] += k * a.tout[i]; end
    end
    y
end
(a::RootC2)(x::AbstractVector) = mul!(similar(x), a, x)

"""Root C2 on the block (L,q1,q2,p,y1,y2); `space`/`seg` are the block's own; `keep` = X-half predicate."""
function build_root_c2(n, L, q1, q2, p, y1, y2, seg, space; keep=nothing, th=Threads.nthreads(), backend=:stream)
    roots, M = rc_selfcheck()
    c0 = rc_c0((q1, q2), roots, M)
    fwd = Any[]; bwd = Any[]; kap = Float64[]; tin = Vector{Float64}[]
    info = Dict{String,Any}("c0" => c0, "roots" => Any[])
    for r in roots
        b = r.beta
        ty1 = b[1] == 0 ? y1 : 0; ty2 = b[2] == 0 ? y2 : 0
        t = @elapsed begin
            iseg = build_reflected_segments(n; L, q1=q1 + b[1], q2=q2 + b[2], parity=p,
                                            y1=ty1 == 0 ? nothing : ty1, y2=ty2 == 0 ? nothing : ty2, num_th=th)
            ispace = build_reflected_space(iseg)
            cf = onebody_couplings(n, r.E); cb = onebody_couplings(n, transpose(r.E))
            if backend == :stream
                of = BuildSegOperators(seg.spaces, iseg.spaces, cf; ident_seg=[1, 2, 3], num_th=th, disp_std=false)
                F = O5ccStreaming.build_streaming_action(space, ispace, cf, of); of = nothing
                ob = BuildSegOperators(iseg.spaces, seg.spaces, cb; ident_seg=[1, 2, 3], num_th=th, disp_std=false)
                B = O5ccStreaming.build_streaming_action(ispace, space, cb, ob; keep); ob = nothing
            else   # vendor rectangular path (o5_v0.0.6 cached_rectangular + prepare), reference only
                F = cc_transition(seg, space, iseg, ispace, cf)
                B = cc_transition(iseg, ispace, seg, space, cb)
            end
            GC.gc()
        end
        push!(fwd, F); push!(bwd, B); push!(kap, r.kappa); push!(tin, zeros(ispace.dim))
        push!(info["roots"], Dict{String,Any}("beta" => collect(b), "kappa" => r.kappa, "inter_dim" => ispace.dim,
              "inter_y" => [ty1, ty2], "build_s" => t, "bytes" => Base.summarysize(F) + Base.summarysize(B)))
    end
    RootC2(space.dim, c0, kap, fwd, bwd, tin, zeros(space.dim), info)
end

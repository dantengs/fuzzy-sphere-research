#!/usr/bin/env julia
# julia --project=... reference.jl N g output.json [--sparse]
# Model and discrete sectors adapted from dqcp_reproduction/src/so5_dqcp_spectrum.jl
# and FuzzifiED.jl v1.3.0 examples/so5_dqcp_spectrum.jl (MIT notice below).
using FuzzifiED
using LinearAlgebra
using Random

const TOL = 1.0e-8
const LOW_ROOTS = 24

# The two target sectors need a window of H eigenvectors. Elsewhere only the
# minimum is needed to check the vacuum rank. Do not label the final cluster
# of a truncated spectrum, since its degeneracy may be only partly resolved.
function low_spectrum(h, target, rng)
    k = target ? LOW_ROOTS + 1 : 1
    # A full Krylov space saves nothing. In near-complete windows the
    # general ARPACK driver can return nonorthogonal degenerate eigenvectors.
    ncv = max(2k + 8, k + 20)
    full = h.dimd <= ncv
    if full
        e, v = eigen(Symmetric(Matrix(h)))
    else
        e, v = GetEigensystem(h, k; tol=1e-13, ncv=ncv,
                              initvec=randn(rng, h.dimd))
        # ARPACK may give linearly independent but nonorthogonal eigenvectors
        # at a degeneracy. Check every raw pair, then diagonalize H in their
        # original span with the measured Gram matrix as metric.
        hv = h * v
        maximum(norm, eachcol(hv - v * Diagonal(e))) < TOL || error("Bad sparse H eigenpair")
        gram = Symmetric(v' * v)
        eigmin(gram) > TOL || error("Rank loss in sparse H eigenvectors")
        ritz, q = eigen(Symmetric(v' * hv), gram)
        maximum(abs, ritz - sort(e)) < TOL || error("Low band changed under orthogonalization")
        e, v = ritz, v * q
    end
    norm(v' * v - I, Inf) < TOL || error("Low states not orthonormal")
    for i in eachindex(e)
        psi = v[:, i]
        norm(h * psi - e[i] * psi) < TOL || error("Low state H residual failed")
    end
    if target && !full
        cut = findlast(>(TOL), diff(e))
        isnothing(cut) && error("No resolved edge of low spectrum")
        return e[1:cut], v[:, 1:cut]
    end
    return e, v
end

# Resolve a commuting label inside the low band, rejecting a band that is
# not invariant under the label (e.g. an incomplete degenerate eigenspace).
function select_label(op, u, value)
    image = op * u
    block = u' * image
    maximum(norm, eachcol(image - u * block)) < TOL || error("Incomplete symmetry subspace")
    return u * eigen(Symmetric(block), value - TOL, value + TOL).vectors
end

# Resolve the two commuting labels before H. Even exactly degenerate states of
# different L or SO(5) representation then have unambiguous quantum numbers.
function labeled_states(basis, h, l2terms, c2terms, ell, casimir, count, band)
    l2 = OpMat(Operator(basis, l2terms))
    c2 = OpMat(Operator(basis, c2terms))
    spin = ell * (ell + 1)
    if isnothing(band)
        l2, c2 = Matrix(l2), Matrix(c2)
        u = eigen(Symmetric(l2), spin - TOL, spin + TOL).vectors
        isempty(u) && error("Missing angular momentum sector")
        v = u * eigen(Symmetric(u' * c2 * u), casimir - TOL, casimir + TOL).vectors
    else
        u = select_label(l2, band, spin)
        isempty(u) && error("Missing angular momentum in low spectrum")
        v = select_label(c2, u, casimir)
    end
    size(v, 2) >= count || error("Insufficient states with required Casimir")
    e, q = eigen(Symmetric(v' * (h * v)))
    for i in 1:min(count, length(e) - 1)
        e[i+1] - e[i] > TOL || error("Unresolved levels with identical labels")
    end
    return map(1:count) do i
        psi = normalize(v * q[:, i])
        r = norm(h * psi - e[i] * psi)
        rl = norm(l2 * psi - spin * psi)
        rc = norm(c2 * psi - casimir * psi)
        maximum((r, rl, rc)) < TOL || error("H, L² or Casimir residual failed")
        (; energy=e[i], residual=r, ell, casimir, rl, rc)
    end
end

function reference(n, g; sparse=n >= 7)
    rng = Xoshiro(0x534f3503)
    nf = 4
    cfs = Confs(nf * n, [2n, 0, 0, 0], [
        GetNeQNDiag(nf * n), GetLz2QNDiag(n, nf),
        GetFlavQNDiag(n, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(n, nf, Dict(2 => 1, 4 => -1), 2),
    ])
    symmetries = [
        GetParityQNOffd(n, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(n, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(n, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(n, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(n, nf),
    ]
    # U0 = 1 and the attractive package coefficient V0 = -g.
    omega = [i - j == 2 ? 1 : 0 for i in 1:nf, j in 1:nf]
    terms = SimplifyTerms(GetDenIntTerms(n, nf, [1.0]) + GetPairIntTerms(n, nf, [-g], omega))
    l2, c2 = GetL2Terms(n, nf), GetC2Terms(n, nf, :Sp)
    sectors = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))
    scalar, current = nothing, nothing
    other_min = Inf
    for p in (1, -1), (z1, z2, x) in sectors, ry in (1, -1)
        labels = [p, z1, z2, x, ry]
        basis = Basis(cfs, labels, symmetries)
        basis.dim == 0 && continue
        is_scalar = labels == [1, 1, 1, 1, 1]
        is_current = labels == [1, 1, -1, 0, -1]
        h = OpMat(Operator(basis, terms))
        if sparse
            low, band = low_spectrum(h, is_scalar || is_current, rng)
        else
            h, band = Matrix(h), nothing
            low = is_scalar ? eigvals(Symmetric(h), 1:2) : [eigmin(Symmetric(h))]
        end
        if is_scalar
            scalar = labeled_states(basis, h, l2, c2, 0, 0, 2, band)
            abs(first(low) - scalar[1].energy) < TOL || error("Vacuum is not lowest")
            other_min = min(other_min, low[2])
        else
            # The exchanged Cartan component (-1,+1) is an equivalent copy of
            # (+1,-1). X=0 leaves exchange unresolved, selecting just one copy.
            if is_current
                current = only(labeled_states(basis, h, l2, c2, 1, 3, 1, band))
            end
            other_min = min(other_min, first(low))
        end
    end
    isnothing(scalar) && error("No positive-parity scalar sector")
    isnothing(current) && error("No positive-parity current sector")
    other_min - scalar[1].energy > TOL || error("Vacuum ambiguous or lower level found")
    return [scalar[1], scalar[2], current]
end

function main(args)
    (length(args) == 3 || (length(args) == 4 && args[4] == "--sparse")) ||
        error("Usage: reference.jl N g output.json [--sparse]")
    n, g, path = parse(Int, args[1]), parse(Float64, args[2]), abspath(args[3])
    n in 4:8 && isfinite(g) || error("Expected 4 ≤ N ≤ 8 and finite g")
    sparse = n >= 7 || length(args) == 4
    ispath(path) && error("Refusing to overwrite existing reference")
    Base.pkgversion(FuzzifiED) == v"1.3.0" || error("Requires FuzzifiED 1.3.0")
    FuzzifiED.ElementType = Float64
    FuzzifiED.SilentStd = true
    BLAS.set_num_threads(FuzzifiED.NumThreads)
    states = reference(n, g; sparse)
    # Fixed numeric JSON schema. Keep reference values out of scheduler logs.
    mkpath(dirname(path))
    mktemp(dirname(path)) do tmp, io
        println(io, """{"N":$n,"g":$g,"order":["E0","Es","EJ"],"P":[1,1,1],""")
        sparse && println(io, """ "solver":"sparse","low_roots":$LOW_ROOTS,""")
        fields = (energies=:energy, residuals=:residual, L=:ell, C2=:casimir,
                  L2_residuals=:rl, C2_residuals=:rc)
        rows = [string('"', name, "\":[", join(getproperty.(states, field), ","), "]")
                for (name, field) in pairs(fields)]
        println(io, join(rows, ",\n"), "}")
        close(io)
        mv(tmp, path)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)

# MIT License
# Copyright (c) 2024--2025 Zheng Zhou (周正) and FuzzifiED.jl contributers
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

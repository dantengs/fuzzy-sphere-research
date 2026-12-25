module SafeFuzzifiedCPU

using FuzzifiED

export safe_native_get_eigensystem, effective_ncv

"""Adapted from the audited O(5) hotstart wrapper (2026-09-07)."""
function effective_ncv(requested::Integer, count::Integer, dim::Integer)
    value = requested == 0 ? min(max(2 * count, count + 10), dim) : min(requested, dim)
    value >= count + 2 || error("ncv must be at least nstates + 2")
    return value
end

"""
FuzzifiED 1.3.0's native wrapper allocates only `dim × nst`, while the audited
native `*neupd` path may write one additional scratch column.  Preserve a
`dim × (nst+1)` buffer and return an owned copy of requested columns.
"""
function safe_native_get_eigensystem(mat::FuzzifiED.OpMat{Float64}, nst::Integer;
    tol::Real=1e-8, ncv::Integer=0, initvec::AbstractVector{<:Real}=Float64[],
    num_th::Integer=FuzzifiED.NumThreads, disp_std::Bool=false)
    dim, count = Int(mat.dimd), Int(nst)
    1 <= count <= dim - 2 || error("safe native ARPACK requires 1 <= nst <= dim-2")
    actual_ncv = effective_ncv(ncv, count, dim)
    initial = Vector{Float64}(initvec)
    isempty(initial) || length(initial) == dim || error("initvec length mismatch")
    eigval = Vector{Float64}(undef, count + 1)
    eigbuf = Matrix{Float64}(undef, dim, count + 1)
    colptr, rowid, elval = mat.colptr, mat.rowid, mat.elval
    native_count, native_ncv = Int64(count), Int64(actual_ncv)
    tolerance, threads, display = Float64(tol), Int64(num_th), Int64(disp_std ? 1 : 0)
    GC.@preserve colptr rowid elval initial eigval eigbuf begin
        if isempty(initial)
            @ccall FuzzifiED.Libpath.__diag_re_MOD_diagonalisation_re(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{Float64},
                native_count::Ref{Int64}, tolerance::Ref{Float64}, native_ncv::Ref{Int64},
                eigval::Ref{Float64}, eigbuf::Ref{Float64}, threads::Ref{Int64},
                display::Ref{Int64})::Nothing
        else
            @ccall FuzzifiED.Libpath.__diag_re_MOD_diagonalisation_init_re(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{Float64},
                native_count::Ref{Int64}, tolerance::Ref{Float64}, native_ncv::Ref{Int64},
                initial::Ref{Float64}, eigval::Ref{Float64}, eigbuf::Ref{Float64},
                threads::Ref{Int64}, display::Ref{Int64})::Nothing
        end
    end
    return copy(eigval[1:count]), copy(eigbuf[:, 1:count])
end

end # module

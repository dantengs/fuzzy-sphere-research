#!/usr/bin/env julia
# Standard-library-only validation; never creates a completion marker.
using Serialization
using LinearAlgebra
using Printf

require(ok, message) = ok || error(message)
finite_number(x) = x isa Real && isfinite(x)
valid_residual(x) = finite_number(x) && 0 <= x <= 5e-7

function read_sector_csv(path, kind, sector)
    require(isfile(path) && !islink(path), "missing or symlink CSV: $path")
    lines = readlines(path)
    require(length(lines) == 51, "CSV must contain one header and exactly 50 states")
    names = split(lines[1], ',')
    require(length(unique(names)) == length(names), "duplicate CSV columns")
    dimkey = kind == "spectrum" ? "basis_dimension" : "basis_dim"
    required = ["nm", "sector_index", "state_index", "energy", "l2", "c2", "h_residual", dimkey]
    require(all(name in names for name in required), "missing required CSV columns")
    rows = [Dict(names .=> split(line, ','; keepempty=true)) for line in lines[2:end]
            if length(split(line, ','; keepempty=true)) == length(names)]
    require(length(rows) == 50, "malformed CSV row")
    dims = Int[]
    for (index, row) in enumerate(rows)
        require(parse(Int, row["nm"]) == 10 && parse(Int, row["sector_index"]) == sector, "CSV N/sector mismatch")
        require(parse(Int, row["state_index"]) == index, "CSV states must be exactly 1:50 in order")
        require(all(isfinite(parse(Float64, row[key])) for key in ("energy", "l2", "c2")), "nonfinite CSV observable")
        require(valid_residual(parse(Float64, row["h_residual"])), "CSV residual outside [0, 5e-7]")
        push!(dims, parse(Int, row[dimkey]))
    end
    require(all(==(first(dims)), dims) && first(dims) > 0, "inconsistent/nonpositive basis dimension")
    return rows, first(dims)
end

function validate_vector(state, dim)
    require(state isa AbstractVector && length(state) == dim, "saved vector dimension mismatch")
    require(all(isfinite, state), "nonfinite saved vector")
    magnitude = norm(state)
    require(isfinite(magnitude) && abs(magnitude - 1) <= 1e-6, "saved vector is not unit normalized")
end

function validate_run(kind, sector, root)
    require(kind in ("spectrum", "ope"), "unknown calculation kind")
    require(isdir(root) && !islink(root), "missing or symlink run root")
    require(!any(startswith(name, "jl_") for name in readdir(root)), "unpublished jl_* temporary file remains")
    csvname = kind == "spectrum" ? @sprintf("sector_%02d.csv", sector) : "weight11_sector_$(sector).csv"
    rows, dim = read_sector_csv(joinpath(root, csvname), kind, sector)
    if kind == "ope"
        paths = [joinpath(root, "weight11_sector_$(sector)_states.jls"), joinpath(root, "weight11_sector_$(sector).jls")]
        require(all(isfile(path) && !islink(path) for path in paths), "missing or symlink JLS checkpoint")
        states, compact = [open(deserialize, path) for path in paths]
        expected_sector = (particle_hole=sector <= 4 ? 1 : -1,
                           exchange_x=mod(sector - 1, 4) < 2 ? 1 : -1,
                           rotation_y=isodd(sector) ? 1 : -1)
        for data in (states, compact)
            require(data.nm == 10 && data.sector_index == sector && data.basis_dim == dim, "JLS N/sector/dimension mismatch")
            require(data.u0 == 1.0 && data.v0 == -0.9437 && data.sector == expected_sector, "JLS coupling/symmetry mismatch")
        end
        require(length(states.levels) == 50 && compact.ncv == 110 && compact.h_nnz > 0, "JLS state count/Krylov/operator mismatch")
        for (index, level) in enumerate(states.levels)
            require(level.state_index == index && level.operator_id == "nm10_w11_s$(sector)_k$(index)", "saved level identity mismatch")
            require(all(finite_number(getproperty(level, key)) for key in (:energy, :l2, :c2)) && valid_residual(level.h_residual), "invalid saved level observables")
            validate_vector(level.state, dim)
            for key in (:energy, :l2, :c2, :h_residual)
                require(isapprox(getproperty(level, key), parse(Float64, rows[index][string(key)]); atol=1e-10, rtol=1e-12), "CSV/JLS observable mismatch")
            end
            require(rows[index]["operator_id"] == level.operator_id, "CSV/JLS operator identity mismatch")
        end
        for candidate in compact.candidates
            require(candidate.target in ("phi", "current", "tensor") && 1 <= candidate.state_index <= 50, "invalid compact candidate")
            require(all(finite_number(getproperty(candidate, key)) for key in (:energy, :l2, :c2)) && valid_residual(candidate.h_residual), "invalid compact observables")
            validate_vector(candidate.state, dim)
            reference = states.levels[candidate.state_index]
            require(isapprox(candidate.energy, reference.energy; atol=1e-10, rtol=1e-12), "compact/level energy mismatch")
        end
    end
    println("VALIDATION=PASS kind=$kind nm=10 sector=$sector states=50 basis_dim=$dim residual_limit=5e-7")
    return nothing
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    length(ARGS) == 3 || error("usage: validate.jl spectrum|ope SECTOR RUN_ROOT")
    validate_run(ARGS[1], parse(Int, ARGS[2]), ARGS[3])
end

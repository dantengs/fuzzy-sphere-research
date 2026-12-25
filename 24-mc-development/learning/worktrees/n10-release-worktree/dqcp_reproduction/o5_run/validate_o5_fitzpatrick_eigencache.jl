#!/usr/bin/env julia

# Bounded N=4 tests; no generator include, production run, or remote access.
# julia --project=dqcp_reproduction o5_run/validate_o5_fitzpatrick_eigencache.jl
using Test
include(joinpath(@__DIR__, "o5_vector_scan.jl"))
include(joinpath(@__DIR__, "o5_fitzpatrick_hotstart.jl"))
include(joinpath(@__DIR__, "o5_fitzpatrick_eigencache.jl"))

const EC_TEST_POINT = (u1=0.197, h1=-0.0985)
const EC_TEST_OPTIONS = (nstates=6, eig_tol=1e-9, ncv=16)

function ec_test_workspace(; threads=1)
    FuzzifiED.NumThreads = threads
    BLAS.set_num_threads(1)
    workspace = build_workspace(4; sector_mode=:highest, highest_weights=((0, 0, 0),))
    sector = only(filter(s -> s.ry == 1, workspace.sectors))
    return workspace, sector
end

# Synthetic orthonormal states in a real FuzzifiED Basis. These are fixtures,
# not claimed eigenstates of the O(5) Hamiltonian. A DCT in canonical physical
# coordinates makes the expected state independent of basis order and phase.
# Deliberately unsorted energies exercise energy/vector/label pairing.
function ec_test_states(sector)
    basis = sector.basis
    reps = _fitz_ec_basis(basis).representatives
    dim = Int(basis.dim)
    energies = [6.0, 1.0, 5.0, 2.0, 4.0, 3.0]
    levels = NamedTuple[]
    for j in 1:6
        state = zeros(ComplexF64, dim)
        for (r, id) in enumerate(reps)
            value = j == 1 ? inv(sqrt(dim)) :
                sqrt(2 / dim) * cospi((r - 0.5) * (j - 1) / dim)
            state[basis.cfgr[id]] = value * abs(basis.cffac[id]) / basis.cffac[id]
        end
        if all(iszero, imag.(state))
            state = real.(state)
        end
        push!(levels, (energy=energies[j], state=state,
            ell=j-1, l2=Float64((j-1)*j), c2=Float64(j),
            h_residual=j*1e-12, l2_residual=j*2e-12, c2_residual=j*3e-12))
    end
    diag = (tag=fitz_sector_tag(sector), basis_dimension=dim, state_count=6,
        warm_started=false, operator_seconds=1.0, eigensolve_seconds=2.0,
        label_seconds=3.0, seed_read_seconds=0.0, seed_write_seconds=0.0,
        seed_read_bytes=0, seed_write_bytes=0, max_h_residual=6e-12, total_seconds=6.0)
    return levels, diag
end

function ec_test_pairing(actual, expected)
    @test length(actual) == length(expected)
    for (left, right) in zip(actual, expected)
        for key in (:energy, :ell, :l2, :c2, :h_residual, :l2_residual, :c2_residual)
            @test getproperty(left, key) == getproperty(right, key)
        end
        @test left.state ≈ right.state atol=2e-13 rtol=2e-13
    end
end

function ec_test_marker!(path)
    marker = _fitz_ec_marker(path)
    parts = split(strip(read(marker, String)))
    open(marker, "w") do io
        println(io, _fitz_ec_filehash(path), ' ', filesize(path), ' ', parts[3])
    end
end

function ec_test_copy(root, source, name)
    path = joinpath(root, name * ".fitzec")
    cp(source, path)
    cp(_fitz_ec_marker(source), _fitz_ec_marker(path))
    return path
end

# Re-sign a changed test header to get past the digest gate and exercise the
# independent metadata validation. Production never updates either file.
function ec_test_header!(change, path)
    header, tail = open(path, "r") do io
        read(io, ncodeunits(FITZ_EIGENCACHE_MAGIC))
        size_header = read(io, UInt64)
        header = TOML.parse(String(read(io, Int(size_header))))
        return header, read(io)
    end
    change(header)
    text = _fitz_ec_text(header)
    open(path, "w") do io
        write(io, FITZ_EIGENCACHE_MAGIC, UInt64(ncodeunits(text)), text, tail)
    end
    ec_test_marker!(path)
end

function ec_test_regauge!(basis)
    permutation = reverse(collect(1:Int(basis.dim)))
    inverse = invperm(permutation)
    basis.grel = basis.grel[:, permutation]
    basis.grsz = basis.grsz[permutation]
    for id in eachindex(basis.cfgr)
        old = basis.cfgr[id]
        if old > 0
            basis.cfgr[id] = inverse[old]
            basis.cffac[id] *= cis(0.37 * old)
        else
            # Poison only excluded storage. Production must not inspect it.
            basis.cffac[id] = ComplexF64(NaN, Inf)
        end
    end
    for g in 1:basis.dim
        reverse!(@view basis.grel[1:basis.grsz[g], g])
        for m in (basis.grsz[g]+1):basis.szz
            basis.grel[m, g] = typemin(Int64)
        end
    end
end

function ec_test_child(root)
    @testset "independent process; rebuilt Basis; two native threads" begin
        workspace, sector = ec_test_workspace(; threads=2)
        path = fitz_eigencache_path(root, workspace, sector, EC_TEST_POINT; EC_TEST_OPTIONS...)
        @test isfile(path)
        levels, diag = load_fitz_eigencache(path, workspace, sector, EC_TEST_POINT; EC_TEST_OPTIONS...)
        expected, _ = ec_test_states(sector)
        ec_test_pairing(levels, expected)
        @test diag.eigencache_hit
        ec_test_regauge!(sector.basis)
        @test fitz_eigencache_path(root, workspace, sector, EC_TEST_POINT; EC_TEST_OPTIONS...) == path
        levels, _ = load_fitz_eigencache(path, workspace, sector, EC_TEST_POINT; EC_TEST_OPTIONS...)
        expected, _ = ec_test_states(sector)
        ec_test_pairing(levels, expected)
        GC.gc()
    end
end

function ec_test_actual_solve(root, workspace, sector)
    @testset "actual N4 solve; native guard; dense Hermitian reload" begin
        point = EC_TEST_POINT
        options = merge(EC_TEST_OPTIONS, (ncv=Int(sector.basis.dim),))
        terms = SimplifyTerms(workspace.density_terms - point.u1 * workspace.gradient_terms +
            point.h1 * workspace.field_terms)
        hmat = OpMat(Operator(sector.basis, terms); num_th=1, disp_std=false)
        energies, states = safe_fitz_get_eigensystem(hmat, options.nstates;
            tol=options.eig_tol, ncv=options.ncv, num_th=1, disp_std=false)
        GC.gc()  # the padded native eigenvector buffer remains owned by states
        function label_states(evalues, evectors)
            result = NamedTuple[]
            for i in eachindex(evalues)
                state = evectors[:, i]  # OpMat requires Vector, not a view
                hstate = hmat * state
                lstate, cstate = sector.l2mat * state, sector.c2mat * state
                energy = real(evalues[i])
                l2, c2 = real(dot(state, lstate)), real(dot(state, cstate))
                residual = norm(hstate-energy*state) / max(norm(hstate), abs(energy), 1.0)
                push!(result, (energy=energy, state=state, ell=spin_from_l2(l2), l2=l2, c2=c2,
                    h_residual=residual, l2_residual=norm(lstate-l2*state),
                    c2_residual=norm(cstate-c2*state)))
            end
            return result
        end
        levels = label_states(energies, states)
        native_overlap = maximum(abs(dot(levels[i].state, levels[j].state))
            for i in 1:(length(levels)-1) for j in (i+1):length(levels))
        max_residual = maximum(row.h_residual for row in levels)
        @test max_residual <= 1e-7
        diagnostics = (basis_dimension=sector.basis.dim, state_count=options.nstates,
            max_h_residual=max_residual)
        path = fitz_eigencache_path(root, workspace, sector, point; options...)
        if native_overlap > 1e-6
            @test_throws ErrorException write_fitz_eigencache(path, workspace, sector,
                point, levels, diagnostics; options...)
            @test !ispath(path)
        end
        # Independent small-N Hermitian reference, not a production solver
        # workaround. Preserve the raw-ARPACK rejection above when reproduced.
        dense = eigen(Hermitian(Matrix(hmat)))
        levels = label_states(dense.values[1:options.nstates], dense.vectors[:, 1:options.nstates])
        max_residual = maximum(row.h_residual for row in levels)
        diagnostics = merge(diagnostics, (max_h_residual=max_residual, validation_backend="dense-N4",))
        @test max_residual <= 1e-10
        write_fitz_eigencache(path, workspace, sector, point, levels, diagnostics; options...)
        rebuilt = Basis(sector.basis.cfs, [sector.ry], [GetRotyQNOffd(workspace.nm, workspace.nf)];
            num_th=2, disp_std=false)
        rebuilt_sector = merge(sector, (basis=rebuilt,))
        loaded, _ = load_fitz_eigencache(path, workspace, rebuilt_sector, point; options...)
        @test [row.energy for row in loaded] == [row.energy for row in levels]
        # Check physical amplitudes directly; raw coordinate signs/order need
        # not agree between independent Basis constructors.
        reps = _fitz_ec_basis(sector.basis).representatives
        for (before, after) in zip(levels, loaded), id in reps
            @test before.state[sector.basis.cfgr[id]] * sector.basis.cffac[id] ≈
                after.state[rebuilt.cfgr[id]] * rebuilt.cffac[id] atol=2e-13 rtol=2e-13
        end
        @info "Actual N4 cache solve" dim=sector.basis.dim states=options.nstates ncv=options.ncv native_overlap=native_overlap dense_max_h_residual=max_residual
    end
end

# Diagnostic experiment only: this does not change the solver or cache. It
# measures degeneracies and compares raw, cluster-orthogonalized, and jointly
# symmetry-resolved states. Invoke explicitly with --diagnose-n6.
function ec_diagnose_n6()
    FuzzifiED.NumThreads = 1
    BLAS.set_num_threads(1)
    workspace = build_workspace(6; sector_mode=:highest, highest_weights=((0, 0, 0),))
    sector = only(filter(s -> s.ry == 1, workspace.sectors))
    point = EC_TEST_POINT
    hterms = SimplifyTerms(workspace.density_terms - point.u1 * workspace.gradient_terms +
        point.h1 * workspace.field_terms)
    hmat = OpMat(Operator(sector.basis, hterms); num_th=1, disp_std=false)
    elapsed = @elapsed energies, states = safe_fitz_get_eigensystem(hmat, 48;
        tol=1e-8, ncv=0, num_th=1, disp_std=false)
    vectors = Matrix(states)
    function measure(matrix, given_energies=nothing)
        rows = NamedTuple[]
        for j in axes(matrix, 2)
            state = matrix[:, j]
            hv, lv, cv = hmat * state, sector.l2mat * state, sector.c2mat * state
            n2 = dot(state, state)
            energy = given_energies === nothing ? dot(state, hv)/n2 : given_energies[j]
            l2, c2 = dot(state, lv)/n2, dot(state, cv)/n2
            push!(rows, (energy=energy, norm=sqrt(n2), l2=l2, c2=c2, ell=spin_from_l2(l2),
                hres=norm(hv-energy*state)/max(norm(hv), abs(energy), 1.0),
                lres=norm(lv-l2*state), cres=norm(cv-c2*state)))
        end
        return rows
    end
    function clusters(values; tolerance=1e-7)
        permutation = sortperm(values)
        result = Vector{Int}[]
        for j in permutation
            if isempty(result) || abs(values[j]-values[first(last(result))]) > tolerance
                push!(result, [j])
            else
                push!(last(result), j)
            end
        end
        return result
    end
    function summary(name, matrix, rows)
        gram = matrix' * matrix
        max_offdiagonal = maximum(abs(gram[i,j])/sqrt(gram[i,i]*gram[j,j])
            for i in 1:47 for j in (i+1):48)
        @printf("%s max_overlap=%.12g norm_error=%.3e max_H_res=%.3e max_L2_res=%.3e max_C2_res=%.3e\n",
            name, max_offdiagonal, maximum(abs(r.norm-1) for r in rows),
            maximum(r.hres for r in rows), maximum(r.lres for r in rows), maximum(r.cres for r in rows))
    end
    raw = measure(vectors, energies)
    @printf("N6 q1=q2=parity=0 Ry=+1 dim=%d states=48 tol=1e-8 ncv=%d solve_seconds=%.3f\n",
        sector.basis.dim, fitz_effective_ncv(0, 48, sector.basis.dim), elapsed)
    summary("RAW", vectors, raw)
    gram = vectors' * vectors
    pairs = [(i=i, j=j, overlap=abs(gram[i,j])/sqrt(gram[i,i]*gram[j,j]),
        gap=abs(energies[i]-energies[j])) for i in 1:47 for j in (i+1):48]
    sort!(pairs; by=p -> -p.overlap)
    for pair in first(pairs, 12)
        i, j = pair.i, pair.j
        @printf("PAIR %d %d overlap=%.12g gap=%.3e E=(%.15g,%.15g) L2=(%.9g,%.9g) C2=(%.9g,%.9g) Lres=(%.3e,%.3e) Cres=(%.3e,%.3e)\n",
            i, j, pair.overlap, pair.gap, energies[i], energies[j], raw[i].l2, raw[j].l2,
            raw[i].c2, raw[j].c2, raw[i].lres, raw[j].lres, raw[i].cres, raw[j].cres)
    end
    @printf("NONDEGENERATE max_overlap=%.3e pairs_above_1e-6=%d\n",
        maximum(p.overlap for p in pairs if p.gap > 1e-7), count(p -> p.overlap > 1e-6, pairs))
    orthogonal = copy(vectors)
    resolved = copy(vectors)
    for indices in clusters(energies)
        length(indices) == 1 && continue
        decomposition = svd(vectors[:, indices])
        q = decomposition.U
        orthogonal[:, indices] = q
        # Resolve L2, then C2 only within equal-L2 blocks. Keep this experiment
        # inside the measured equal-energy cluster, never mix separated E.
        lsub = q' * (sector.l2mat * q)
        leigen = eigen(Hermitian((lsub+lsub')/2))
        q = q * leigen.vectors
        for lindices in clusters(leigen.values)
            cq = q[:, lindices]
            csub = cq' * (sector.c2mat * cq)
            ceigen = eigen(Hermitian((csub+csub')/2))
            q[:, lindices] = cq * ceigen.vectors
        end
        resolved[:, indices] = q
        @printf("CLUSTER indices=%s E=%.15g spread=%.3e singular_min=%.9g L2=%s C2=%s\n",
            join(indices, ':'), energies[first(indices)], maximum(energies[indices])-minimum(energies[indices]),
            minimum(decomposition.S), string([r.l2 for r in measure(q)]), string([r.c2 for r in measure(q)]))
    end
    orth_rows, resolved_rows = measure(orthogonal), measure(resolved)
    summary("ORTHOGONAL_ONLY", orthogonal, orth_rows)
    summary("L2_C2_RESOLVED", resolved, resolved_rows)
    @printf("SORTED_ENERGY_CHANGE orthogonal=%.3e resolved=%.3e\n",
        maximum(abs.(sort([r.energy for r in orth_rows])-sort(energies))),
        maximum(abs.(sort([r.energy for r in resolved_rows])-sort(energies))))
    GC.gc()
end

function ec_test_main()
    @testset "O(5) completed eigensystem cache N=4" begin
        workspace, sector = ec_test_workspace()
        levels, diag = ec_test_states(sector)
        mktempdir() do temp_root
            root = create_fitz_eigencache_root(temp_root)
            @test root != create_fitz_eigencache_root(temp_root)
            path = fitz_eigencache_path(root, workspace, sector, EC_TEST_POINT; EC_TEST_OPTIONS...)
            load_entry(p=path; w=workspace, s=sector, point=EC_TEST_POINT, opts=EC_TEST_OPTIONS) =
                load_fitz_eigencache(p, w, s, point; opts...)
            write_entry(p=path; rows=levels, diagnostics=diag) =
                write_fitz_eigencache(p, workspace, sector, EC_TEST_POINT, rows, diagnostics;
                    EC_TEST_OPTIONS...)
            @test load_entry() === nothing
            # Legacy ground/previous artifacts are never a completion source.
            open(path * ".previous", "w") do io
                write(io, "old seed, not a completed eigensystem")
            end
            @test load_entry() === nothing
            @test_throws ErrorException write_entry(; rows=levels[1:end-1])
            duplicate = copy(levels)
            duplicate[2] = merge(duplicate[2], (state=levels[1].state,))
            @test_throws ErrorException write_entry(; rows=duplicate)
            @test_throws ErrorException write_entry(; diagnostics=merge(diag, (state_count=5,)))
            bad = copy(levels)
            bad[2] = merge(bad[2], (h_residual=0.1,))
            @test_throws ErrorException write_entry(; rows=bad)
            bad[2] = merge(levels[2], (energy=NaN,))
            @test_throws ErrorException write_entry(; rows=bad)
            bad[2] = merge(levels[2], (ell=9,))
            @test_throws ErrorException write_entry(; rows=bad)
            @test !ispath(path)
            saved = write_entry()
            @test saved.bytes == filesize(path)
            @test isfile(_fitz_ec_marker(path))
            loaded, hit = load_entry()
            ec_test_pairing(loaded, levels)
            @test eltype(loaded[1].state) == Float64
            @test hit.eigencache_hit && !hit.warm_started
            @test hit.eigensolve_seconds == hit.operator_seconds == hit.label_seconds == 0
            @test hit.eigencache_read_bytes == saved.bytes
            original_hash = _fitz_ec_filehash(path)
            @test_throws ErrorException write_entry()
            @test _fitz_ec_filehash(path) == original_hash
            @test !ispath(joinpath(root, ".fitz-eigencache-writer.lock"))

            lock = joinpath(root, ".fitz-eigencache-writer.lock")
            mkdir(lock)
            @test_throws Base.IOError write_entry(joinpath(root, "locked.fitzec"))
            @test isdir(lock) && !ispath(joinpath(root, "locked.fitzec"))
            rm(lock)

            wrongpoint = (u1=nextfloat(EC_TEST_POINT.u1), h1=EC_TEST_POINT.h1)
            @test fitz_eigencache_path(root, workspace, sector, wrongpoint; EC_TEST_OPTIONS...) != path
            @test_throws ErrorException load_entry(; point=wrongpoint)
            for changed in ((nstates=5,), (eig_tol=nextfloat(EC_TEST_OPTIONS.eig_tol),),
                            (ncv=17,), (ncv=0,))
                options = merge(EC_TEST_OPTIONS, changed)
                @test fitz_eigencache_path(root, workspace, sector, EC_TEST_POINT; options...) != path
                @test_throws ErrorException load_entry(; opts=options)
            end
            odd_sector = only(filter(s -> s.ry == -1, workspace.sectors))
            @test_throws ErrorException load_entry(; s=odd_sector)
            @test_throws ErrorException load_entry(; w=merge(workspace, (ne=3,)))
            for changes in ((nf=5,), (no=23,), (sector_mode=:weyl,), (nm=11,))
                @test_throws ErrorException load_entry(; w=merge(workspace, changes))
            end
            for changes in ((q1=4,), (q1=3, parity=1), (ry=0,), (z1=1,))
                @test_throws ErrorException load_entry(; s=merge(sector, changes))
            end
            current_workspace = build_workspace(4; sector_mode=:highest,
                highest_weights=((1, 1, 0),))
            current_sector = only(filter(s -> s.ry == -1, current_workspace.sectors))
            current_levels, current_diag = ec_test_states(current_sector)
            current_path = fitz_eigencache_path(root, current_workspace, current_sector,
                EC_TEST_POINT; EC_TEST_OPTIONS...)
            write_fitz_eigencache(current_path, current_workspace, current_sector,
                EC_TEST_POINT, current_levels, current_diag; EC_TEST_OPTIONS...)
            current_loaded, _ = load_fitz_eigencache(current_path, current_workspace,
                current_sector, EC_TEST_POINT; EC_TEST_OPTIONS...)
            ec_test_pairing(current_loaded, current_levels)
            @test_throws ErrorException load_entry(current_path)
            changed_terms = copy(workspace.field_terms)
            term = changed_terms[1]
            changed_terms[1] = Term(term.coeff + 1e-6, copy(term.cstr))
            @test_throws ErrorException load_entry(; w=merge(workspace, (field_terms=changed_terms,)))

            rebuilt, rebuilt_sector = ec_test_workspace()
            @test fitz_eigencache_path(root, rebuilt, rebuilt_sector, EC_TEST_POINT; EC_TEST_OPTIONS...) == path
            rebuilt_levels, _ = load_entry(; w=rebuilt, s=rebuilt_sector)
            ec_test_pairing(rebuilt_levels, first(ec_test_states(rebuilt_sector)))
            ec_test_regauge!(rebuilt_sector.basis)
            @test fitz_eigencache_path(root, rebuilt, rebuilt_sector, EC_TEST_POINT; EC_TEST_OPTIONS...) == path
            gauged, _ = load_entry(; w=rebuilt, s=rebuilt_sector)
            @test eltype(gauged[1].state) == ComplexF64
            ec_test_pairing(gauged, first(ec_test_states(rebuilt_sector)))
            # Write in complex gauge/order, then read in the original real basis.
            complex_path = joinpath(root, "complex-gauge.fitzec")
            write_fitz_eigencache(complex_path, rebuilt, rebuilt_sector, EC_TEST_POINT,
                gauged, diag; EC_TEST_OPTIONS...)
            regauged, _ = load_entry(complex_path)
            ec_test_pairing(regauged, levels)

            # Relative phases inside an orbit change the physical subspace and
            # must fail even when dimensions, reps, and structural hash match.
            group = findfirst(>(1), rebuilt_sector.basis.grsz)
            member = rebuilt_sector.basis.grel[1, group]
            rebuilt_sector.basis.cffac[member] *= -1
            @test_throws ErrorException load_entry(; w=rebuilt, s=rebuilt_sector)

            no_marker = ec_test_copy(root, path, "missing-marker")
            rm(_fitz_ec_marker(no_marker))
            @test_throws ErrorException load_entry(no_marker)
            @test_throws ErrorException write_entry(no_marker)
            marker_only = ec_test_copy(root, path, "missing-data")
            rm(marker_only)
            @test_throws ErrorException load_entry(marker_only)
            tampered = ec_test_copy(root, path, "same-size-tamper")
            open(tampered, "r+") do io
                seekend(io)
                seek(io, position(io)-1)
                byte = read(io, UInt8)
                seek(io, position(io)-1)
                write(io, byte ⊻ 0x01)
            end
            @test_throws ErrorException load_entry(tampered)
            broken_digest = ec_test_copy(root, path, "bad-digest")
            open(_fitz_ec_marker(broken_digest), "w") do io
                println(io, repeat("0", 64), ' ', filesize(broken_digest), ' ',
                    split(strip(read(_fitz_ec_marker(path), String)))[3])
            end
            @test_throws ErrorException load_entry(broken_digest)
            truncated = ec_test_copy(root, path, "truncated")
            open(truncated, "r+") do io
                truncate(io, filesize(truncated)-8)
            end
            ec_test_marker!(truncated)
            @test_throws Exception load_entry(truncated)
            wrong_rep = ec_test_copy(root, path, "wrong-representative")
            open(wrong_rep, "r+") do io
                read(io, ncodeunits(FITZ_EIGENCACHE_MAGIC))
                size_header = read(io, UInt64)
                skip(io, Int(size_header))
                write(io, Int64(-1))
            end
            ec_test_marker!(wrong_rep)
            @test_throws ErrorException load_entry(wrong_rep)

            for field in ("julia_version", "fuzzified_version", "manifest_sha256",
                          "project_sha256", "model", "u1_bits", "eig_tol_bits")
                altered = ec_test_copy(root, path, "wrong-" * field)
                ec_test_header!(altered) do header
                    header["identity"][field] = "tampered"
                end
                @test_throws ErrorException load_entry(altered)
            end
            for source in ("o5_vector_scan.jl", "o5_fitzpatrick_hotstart.jl",
                           "o5_fitzpatrick_eigencache.jl", "o5_fitzpatrick_generator.jl")
                altered = ec_test_copy(root, path, "source-" * source)
                ec_test_header!(altered) do header
                    header["identity"]["sources"][source] = "tampered"
                end
                @test_throws ErrorException load_entry(altered)
            end
            missing_meta = ec_test_copy(root, path, "missing-metadata")
            ec_test_header!(missing_meta) do header
                delete!(header["identity"], "manifest_sha256")
            end
            @test_throws ErrorException load_entry(missing_meta)
            bad_diag = ec_test_copy(root, path, "bad-diagnostics")
            ec_test_header!(bad_diag) do header
                header["diagnostics"]["state_count"] = 1
            end
            @test_throws ErrorException load_entry(bad_diag)

            # Fresh Julia process rebuilds all native-backed objects; it inherits
            # the parent's depot/project and uses two FuzzifiED native threads.
            child = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) $(@__FILE__) --child $root`
            @test success(child)
            @test _fitz_ec_filehash(path) == original_hash
            ec_test_actual_solve(root, workspace, sector)
            GC.gc()
        end
    end
end

function ec_validate_resolution()
    @testset "N6 degeneracy helper and complete cache" begin
        FuzzifiED.NumThreads = 1
        BLAS.set_num_threads(1)
        workspace = build_workspace(6; sector_mode=:highest, highest_weights=((0, 0, 0),),
            materialize_observables=false)
        sector = only(filter(s -> s.ry == 1, workspace.sectors))
        @test sector.l2mat === sector.c2mat === nothing
        point = EC_TEST_POINT
        options = (nstates=48, eig_tol=1e-8, ncv=0)
        terms = SimplifyTerms(workspace.density_terms - point.u1*workspace.gradient_terms +
            point.h1*workspace.field_terms)
        hmat = OpMat(Operator(sector.basis, terms); num_th=1, disp_std=false)
        energies, states = safe_fitz_get_eigensystem(hmat, 48; tol=options.eig_tol,
            ncv=options.ncv, num_th=1, disp_std=false)
        function labels(evalues, vectors; b=sector.basis)
            lop, cop = Operator(b, workspace.l2_terms), Operator(b, workspace.c2_terms)
            rows = NamedTuple[]
            for j in eachindex(evalues)
                state = vectors[:, j]
                lv = *(lop, state; num_th=1, disp_std=false)
                cv = *(cop, state; num_th=1, disp_std=false)
                hv = *(hmat, state; num_th=1)
                l2, c2 = real(dot(state, lv)), real(dot(state, cv))
                push!(rows, (state=state, energy=evalues[j], l2=l2, c2=c2,
                    ell=spin_from_l2(l2), l2_residual=norm(lv-l2*state),
                    c2_residual=norm(cv-c2*state),
                    h_residual=norm(hv-evalues[j]*state)/max(norm(hv), abs(evalues[j]), 1.0)))
            end
            return rows
        end
        before = labels(energies, states)
        old_energies = copy(energies)
        diagnostics = fitz_resolve_degenerate_eigenvectors!(
            energies, states, hmat, workspace, sector; eig_tol=options.eig_tol, num_th=1)
        GC.gc()
        after = labels(energies, states)
        @test diagnostics.max_overlap_after < 1e-8
        @test diagnostics.max_intercluster_overlap_before <= 1e-6
        @test diagnostics.clusters_resolved > 0
        @test diagnostics.min_cluster_singular_value > 1e-8
        @test diagnostics.energy_cluster_tolerance == 1e-9
        @test sort(energies) ≈ sort(old_energies) atol=1e-10 rtol=0
        labelset(rows) = sort([(r.ell, round(r.c2; digits=6)) for r in rows])
        @test labelset(before) == labelset(after)
        @test maximum(r.h_residual for r in after) <= 1e-7
        @test maximum(r.l2_residual for r in after) <= 1e-7
        @test maximum(r.c2_residual for r in after) <= 1e-7
        @test maximum(abs(norm(r.state)-1) for r in after) < 1e-12

        # Enforce the non-mixing and full-rank contracts on actual N6 vectors.
        bad_states = copy(states[:, 1:2])
        bad_states[:, 2] .+= 0.1 .* bad_states[:, 1]
        bad_energies = [0.0, 1.0]
        untouched = copy(bad_states)
        @test_throws ErrorException fitz_resolve_degenerate_eigenvectors!(
            bad_energies, bad_states, hmat, workspace, sector; eig_tol=1e-8, num_th=1)
        @test bad_states == untouched && bad_energies == [0.0, 1.0]
        duplicated = hcat(states[:, 1], states[:, 1])
        @test_throws ErrorException fitz_resolve_degenerate_eigenvectors!(
            zeros(2), duplicated, hmat, workspace, sector; eig_tol=1e-8, num_th=1)
        singleton = 3 .* states[:, 1:1]
        singleton_energy = [energies[1]]
        singleton_diag = fitz_resolve_degenerate_eigenvectors!(singleton_energy, singleton,
            hmat, workspace, sector; eig_tol=1e-8, num_th=1)
        @test norm(singleton) ≈ 1 atol=1e-13
        @test singleton_diag.clusters_resolved == 0 && singleton_diag.max_overlap_after == 0
        chain = copy(states[:, 1:3])
        chain[:, 3] .+= 0.1 .* chain[:, 2]
        @test_throws ErrorException fitz_resolve_degenerate_eigenvectors!(
            [0.0, 0.75e-9, 1.5e-9], chain, hmat, workspace, sector; eig_tol=1e-8, num_th=1)

        # Deliberately mix distinct (L2,C2) labels in a synthetic identity-H
        # degeneracy, using physical N6 vectors. Both symmetry steps are needed.
        selected = [findfirst(r -> r.ell == 0 && abs(r.c2) < 1e-7, after),
            findfirst(r -> r.ell == 0 && abs(r.c2-5) < 1e-7, after),
            findfirst(r -> r.ell == 2, after)]
        @test all(!isnothing, selected)
        identity_h = OpMat(Operator(sector.basis, one(Terms)); num_th=1, disp_std=false)
        mixed = hcat((after[j].state for j in selected)...) * [1.0 0.3 0.2; 0.2 1.0 0.1; 0.1 0.2 1.0]
        mixed_energy = ones(3)
        mixed_diag = fitz_resolve_degenerate_eigenvectors!(mixed_energy, mixed, identity_h,
            workspace, sector; eig_tol=1e-8, num_th=1)
        mixed_labels = labels(mixed_energy, mixed)
        @test mixed_diag.max_overlap_after < 1e-12
        @test mixed_energy ≈ ones(3) atol=1e-12
        @test labelset(mixed_labels) == labelset(after[selected])
        @test maximum(r.l2_residual for r in mixed_labels) <= 1e-7
        @test maximum(r.c2_residual for r in mixed_labels) <= 1e-7

        mktempdir() do root
            rows = sort(after; by=r -> r.energy)
            cache_diag = merge(diagnostics, (basis_dimension=sector.basis.dim,
                state_count=48, max_h_residual=maximum(r.h_residual for r in rows)))
            path = fitz_eigencache_path(root, workspace, sector, point; options...)
            write_fitz_eigencache(path, workspace, sector, point, rows, cache_diag; options...)
            rebuilt = Basis(sector.basis.cfs, [1], [GetRotyQNOffd(6, 6)]; num_th=2, disp_std=false)
            rebuilt_sector = merge(sector, (basis=rebuilt,))
            loaded, hit = load_fitz_eigencache(path, workspace, rebuilt_sector, point; options...)
            @test hit.eigencache_hit
            @test labelset(loaded) == labelset(rows)
            @test [r.energy for r in loaded] == [r.energy for r in rows]
            for (r, s) in zip(rows, loaded)
                for id in _fitz_ec_basis(sector.basis).representatives
                    @test r.state[sector.basis.cfgr[id]] * sector.basis.cffac[id] ≈
                        s.state[rebuilt.cfgr[id]] * rebuilt.cffac[id] atol=1e-13 rtol=1e-13
                end
            end
        end
        @info "N6 production helper verified" diagnostics=diagnostics sorted_energy_change=maximum(abs.(sort(energies)-sort(old_energies))) max_h_residual=maximum(r.h_residual for r in after) max_l2_residual=maximum(r.l2_residual for r in after) max_c2_residual=maximum(r.c2_residual for r in after)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    if length(ARGS) == 2 && ARGS[1] == "--child"
        ec_test_child(ARGS[2])
    elseif ARGS == ["--diagnose-n6"]
        ec_diagnose_n6()
    elseif ARGS == ["--validate-resolution"]
        ec_validate_resolution()
    else
        isempty(ARGS) || error("usage: validate_o5_fitzpatrick_eigencache.jl [--child ROOT | --diagnose-n6 | --validate-resolution]")
        ec_test_main()
    end
end

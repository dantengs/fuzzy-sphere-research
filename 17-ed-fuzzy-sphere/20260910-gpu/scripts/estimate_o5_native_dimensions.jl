include(joinpath(@__DIR__, "O5NativeExactLMinimal.jl"))
using .O5NativeExactLMinimal

const Native = O5NativeExactLMinimal

function native_dimension(N::Int; sector="00p", ell=0)
    spec = Native._sector_spec(sector)
    orbit = Native.J.orbit(N)
    towers = [Native.J.multiplets(orbit, n) for n in 0:N]
    dimension = 0
    angular_channels = 0
    occupation_channels = 0
    for occ in Native._occupations(N)
        Native._allowed_occupation(occ, spec) || continue
        occupation_channels += 1
        multiplicity = Native._product_multiplicity(
            ntuple(f -> towers[occ[f] + 1], Native.NFLAVOURS), 2ell)
        multiplicity == 0 && continue
        angular_channels += 1
        dimension += multiplicity
    end
    return (; N, sector, ell, dimension, occupation_channels, angular_channels)
end

function raw_mzero_configuration_count(N::Int; q1=0, q2=0, parity=0)
    local_patterns = Dict{NTuple{4,Int},Int}()
    for mask in 0:63
        occupied = ntuple(f -> (mask >> (f - 1)) & 1, 6)
        key = (sum(occupied), occupied[1] - occupied[2],
               occupied[3] - occupied[4], mod(sum(occupied[1:5]), 2))
        local_patterns[key] = get(local_patterns, key, 0) + 1
    end
    # (particle number, doubled Lz, q1, q2, parity) => multiplicity
    states = Dict{NTuple{5,Int},BigInt}((0, 0, 0, 0, 0) => BigInt(1))
    for orbital in 0:N-1
        two_m = 2orbital - (N - 1)
        next = Dict{NTuple{5,Int},BigInt}()
        for ((ne, lz, a, b, p), count) in states,
            ((dn, da, db, dp), multiplicity) in local_patterns
            ne2 = ne + dn
            ne2 <= N || continue
            key = (ne2, lz + dn * two_m, a + da, b + db, mod(p + dp, 2))
            next[key] = get(next, key, BigInt(0)) + count * multiplicity
        end
        states = next
    end
    return get(states, (N, 0, q1, q2, parity), BigInt(0))
end

function balanced_channel_stats(N::Int; sector="00p", ell=0)
    spec = Native._sector_spec(sector)
    orbit = Native.J.orbit(N)
    towers = [sort!(collect(Native.J.multiplets(orbit, n)); by=first) for n in 0:N]
    paths = 0
    dimension = 0
    max_block = 0
    for occ in Native._occupations(N)
        Native._allowed_occupation(occ, spec) || continue
        local_towers = ntuple(f -> towers[occ[f] + 1], 6)
        for (J1,m1) in local_towers[1], (J2,m2) in local_towers[2],
            (J3,m3) in local_towers[3], (J4,m4) in local_towers[4],
            (J5,m5) in local_towers[5], (J6,m6) in local_towers[6]
            block = m1*m2*m3*m4*m5*m6
            for J12 in abs(J1-J2):2:J1+J2,
                J34 in abs(J3-J4):2:J3+J4,
                J56 in abs(J5-J6):2:J5+J6,
                J1234 in abs(J12-J34):2:J12+J34
                abs(J1234-J56) <= 2ell <= J1234+J56 || continue
                paths += 1
                dimension += block
                max_block = max(max_block, block)
            end
        end
    end
    return (; paths, dimension, max_block)
end

for arg in (isempty(ARGS) ? ["9"] : ARGS)
    N = parse(Int, arg)
    @show native_dimension(N)
    @show N balanced_channel_stats(N)
    @show N raw_mzero_configuration_count(N)
end

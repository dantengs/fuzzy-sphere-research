"""
    scalar_seed(model, sites, name; seed=2718)

Return an exact-charge MPS with two particles per orbital. Every untouched
orbital is the SO(5) singlet `( |13> + |24> ) / sqrt(2)`, in the ascending
Fock convention. For V replace one orbital by `|12>`; for T14 replace two.
These scalar seeds have respectively C2 = 0, 2, 5, physical scalar parity
+, -, +, and Lz = 0. For current replace two adjacent orbitals by |1> and
|124>, giving Lz = 1, (Q13,Q24) = (2,0), C2 = 3. For stress replace them
by empty and full, giving Lz = 2, (Q13,Q24) = (0,0), C2 = 0. No seed is
guaranteed to be an L2 eigenstate. S uses the vacuum seed family; the solver
must still impose orthogonality to its converged vacuum.

The construction uses disjoint, charge-neutral four-site rotations, not
two-site random gates (which cannot grow a product state with all four
U(1) charges conserved). It does not enumerate the 2^N product expansion.
`seed` is accepted for the common initialization interface; this family is
deterministic. Unsupported names return nothing.
"""
function scalar_seed(model, sites, name; seed=2718)
    name in ("vacuum", "S", "V", "T14", "current", "stress") || return nothing
    N = model.N
    length(sites) == 4N || throw(ArgumentError("scalar_seed requires four sites per orbital"))
    name in ("T14","current","stress") && N < 2 && throw(ArgumentError("$name seed requires N >= 2"))
    # Prefer central orbitals for the vector insertions; particle number
    # stays two at every orbital, so every choice preserves total Lz = 0.
    middle = sort(collect(1:N); by=m -> (abs(2m-N-1),m))
    vector_orbitals = name == "V" ? middle[1:1] : name == "T14" ? middle[1:2] : Int[]
    occupied = [m in vector_orbitals ? (1,2) : (1,3) for m in 1:N]
    anchor_orbitals = Int[]
    if name in ("current","stress")
        a=max(1,N÷2); b=a+1; anchor_orbitals=[a,b]
        occupied = Any[occupied...]
        occupied[a] = name == "current" ? (1,) : ()
        occupied[b] = name == "current" ? (1,2,4) : (1,2,3,4)
    end
    occ = [f in occupied[m] ? "1" : "0"
           for m in 1:N for f in 1:4]
    psi = MPS(sites,occ)
    for m in 1:N
        (m in vector_orbitals || m in anchor_orbitals) && continue
        ss = sites[4m-3:4m]
        gate = ITensor(Float64,prime.(ss)...,dag.(ss)...)
        values(b) = [Int((b >> (j-1)) & 1)+1 for j in 1:4]
        for b in 0:15
            v = values(b); gate[vcat(v,v)...] = 1.0
        end
        a = values(5); b = values(10); c = inv(sqrt(2.0))
        gate[vcat(a,a)...] = c; gate[vcat(b,a)...] = c
        gate[vcat(a,b)...] = -c; gate[vcat(b,b)...] = c
        psi = apply(gate,psi;cutoff=1e-14,maxdim=16)
    end
    normalize!(psi)
    psi
end

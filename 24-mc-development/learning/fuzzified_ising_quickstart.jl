# Minimal exact-diagonalization example for the 3D Ising fuzzy-sphere model.
#
# Based on the MIT-licensed FuzzifiED.jl tutorial, simplified for a first run.
# Checked and executed on Windows with Julia 1.10.11, FuzzifiED.jl 1.3.0,
# FuzzifiED_jll 1.2.4+0, and 4 threads on 2026-08-17 (exit code 0).

using FuzzifiED

const sigma1 = [1 0; 0 0]
const sigma2 = [0 0; 0 1]
const sigmax = [0 1; 1 0]
const sigmaz = [1 0; 0 -1]

# Start with nm = 8.  The official paper-reproduction examples commonly use
# nm = 12 or larger, whose Hilbert spaces cost substantially more memory/time.
nm = 8
nf = 2
nstates = 6

# Fix total particle number Ne = nm and angular momentum Lz = 0.
qndiag = [
    GetNeQNDiag(nf * nm),
    GetLz2QNDiag(nm, nf),
]
confs = Confs(nf * nm, [nm, 0], qndiag)

# Resolve particle-hole parity, Ising flavour Z2, and pi rotation about y.
qnoffd = [
    GetParityQNOffd(nm, nf, [2, 1], [-1, 1]),
    GetFlavPermQNOffd(nm, nf, [2, 1]),
    GetRotyQNOffd(nm, nf),
]

# Parameters used near the improved Ising critical point in the pioneering
# fuzzy-sphere work: (V0, V1, h) = (4.75, 1.0, 3.16).
terms_h = SimplifyTerms(
    GetDenIntTerms(nm, nf, 2 .* [4.75, 1.0], sigma1, sigma2) -
    3.16 * GetPolTerms(nm, nf, sigmax)
)

# Even (+++) sector: vacuum and epsilon-family states.
basis_even = Basis(confs, [1, 1, 1], qnoffd)
h_even = Operator(basis_even, terms_h)
energy_even, state_even = GetEigensystem(OpMat(h_even), nstates)

# Measure total L^2.  Values near ell(ell+1) identify SO(3) angular momentum.
l2_even = OpMat(Operator(basis_even, GetL2Terms(nm, nf)))
l2_values = [
    real(state_even[:, i]' * l2_even * state_even[:, i])
    for i in eachindex(energy_even)
]

println("even-sector energies = ", real.(energy_even))
println("even-sector <L^2>   = ", l2_values)

# Ising-Z2-odd sector: its lowest state approximates the sigma primary.
basis_odd = Basis(confs, [1, -1, 1], qnoffd)
h_odd = Operator(basis_odd, basis_odd, terms_h; red_q = 1, sym_q = 1)
energy_odd, state_odd = GetEigensystem(OpMat(h_odd), nstates)
println("odd-sector energies  = ", real.(energy_odd))

# A first conformal observable: f_{sigma sigma epsilon}.  At small nm this is
# only a finite-size estimate; use several nm values for quantitative work.
vacuum = state_even[:, 1]
epsilon_state = state_even[:, 2]
sigma_state = state_odd[:, 1]

density_z = GetDensityObs(nm, nf, sigmaz)
terms_nz00 = SimplifyTerms(GetComponent(density_z, 0.0, 0.0))
nz00 = Operator(basis_even, basis_odd, terms_nz00; red_q = 1)
f_sigma_sigma_epsilon = abs(
    (sigma_state' * nz00 * epsilon_state) /
    (sigma_state' * nz00 * vacuum)
)

println("finite-size f_sigma_sigma_epsilon = ", f_sigma_sigma_epsilon)

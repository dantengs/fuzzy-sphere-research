# Ising finite-time benchmark r1

Run N=5 first, then 10 and 15 conditionally. Ne=N fermions, orbital
spin s=(N-1)/2, i=0,...,N-1, m_i=i-s. Modes in ascending orbital order,
up before down. Fix M=0. X exchanges flavors with invariant vacuum,
including fermionic reordering signs. Use Zhou's pinned FuzzifiED.jl
as independent reference. No fitted shifts, signs or scale factors.

    H = -h sum_i (c†_iu c_id + h.c.) + sum_abij U_abij c†_au c†_bd c_jd c_iu

U on ordered up/down orbital pairs is V0 times the total J=N-1 projector
plus V1 times J=N-2 projector. Other channels zero. At equal pair sum
the two normalized vectors are proportional to y_ij =
sqrt(binomial(N-1,i) binomial(N-1,j)) and (i-j)y_ij respectively.
Omit a vanishing second vector. No extra half, background or same-flavor
term. V0=9.5. Point p=3r+c (zero-based) uses h=[2.844,3.160,3.476][r]
and V1=[1.8,2.0,2.2][c], all nine combinations at every size.

## Ordered boundaries and targets

D is the determinant with one + spinor per orbital, creators in
ascending i. D_i replaces only spinor i by minus, keeping creator order.
Spinors are (+,-)=(up+down,up-down)/sqrt(2). Columns of V in order:

| label | column |
|---|---|
| L0+ | D |
| L0- | sum_i D_i / sqrt(N) |
| L1- | sum_i m_i D_i / norm(m) |
| L2- | sum_i (3m_i²-s(s+1)) D_i / norm(3m²-s(s+1)) |

Use Euclidean coefficient norms. For each label target the lowest
absolute energy in that (L,X) sector, one M=0 representative. Report
differences from the L0+ target, including signed negative differences.
No assumption that this sector contains the global ground state.

At beta=0.01 and 0.02 use continuous imaginary time with W=exp(-beta H/2)V.
Return unnormalized G=W†W, K=W†HW as full ordered 4 by 4 matrices,
including symmetry zeros. Check sector and normalization conventions.
The finite-time target for each column a is K_aa/G_aa. Report its
differences from L0+ separately from the true sector-lowest differences.
No trace normalization. Compare separately at each time. Finite-time
Ritz bias is the finite target minus the sector minimum.

## Outputs

Separate role directories. Plain CSV or JSON with N, point, h, V0, V1,
beta, label, absolute energies, signed differences and failure or missing
reasons. Include reference residuals, convergence information, source and
package versions. Store G,K in JSON or NPZ with the column order above.
Keep every computable target, with explicit unavailable entries on failure.
No reference eigenvectors or numbers go to the sampling author.

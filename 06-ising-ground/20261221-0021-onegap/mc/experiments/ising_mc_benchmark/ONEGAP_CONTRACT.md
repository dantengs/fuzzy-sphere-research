# One gap v1 | shared result-free specification

N=Ne=5, i=0..4 ascending, m=i-2, up before down. Take the center
of both inherited coupling lists, h=3.160, V0=9.5, V1=2.0 only.

    H = -h sum_i (c+_iu c_id + c+_id c_iu)
        + sum_abij U_abij c+_au c+_bd c_jd c_iu

On ordered up/down pairs U=V0 P(J=4)+V1 P(J=3). Within each fixed
i+j normalize y=sqrt(C(4,i) C(4,j)) and (i-j)y separately and take
the corresponding outer products, skipping zero vectors. No half,
offset, background or rescaling. Use total energies.

Let d+/-_i create (up +/- down)/sqrt(2). D fills d+ in ascending i.
D_i replaces only factor i by d- in place. Even trial T+=D.
Odd trial T-=sum_i D_i/sqrt(5), same signs on bra and ket, all
25 cross and diagonal terms included. Equivalently apply the orbital
scalar sum_i d-_i^dagger d+_i /sqrt(5) (creation times annihilation)
to D. Exchange fixes the vacuum. Both trials are orbital singlets.

Independent continuous FuzzifiED references for beta=0.5 (first),
1 and 2. Total beta = number of layers times dt. Each half theta=beta/2.
For each T use W=exp(-theta H)T and return norm squared, E=<W|H|W>/
<W|W>, and odd minus even E at equal beta. MC first uses dt=0.025,
then checks 0.0125 at beta=2 only. Same continuous target for both.

Independently resolve global fixed-Ne ground E0 (check across symmetries)
and lowest L=0 exchange-odd Eodd, Eodd-E0, multiplicities and squared
trial projections onto respective target eigenspaces. Check symmetry,
support, residuals and uncertainty including degeneracies. Flag unresolved
or absent support. Record coupling, conventions, beta, version and all
failures. No reference values or states passed to MC. Lock independently.
Finite projection estimates alone do not establish asymptotic energies.

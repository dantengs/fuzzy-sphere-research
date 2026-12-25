# Ground projection r1 | N=Ne=5

Ascending orbitals i=0..4, m=i-2, up before down. At p=3r+c
(zero based), h=[2.844,3.160,3.476][r], V1=[1.8,2.0,2.2][c],
V0=9.5. Use all nine points.

    X = sum_i (c†_iu c_id + c†_id c_iu)
    H = -h X + sum_abij U_abij c†_au c†_bd c_jd c_iu

On ordered up/down orbital pairs U=V0 P(J=4)+V1 P(J=3).
For each fixed pair sum normalize y_ij=sqrt(binomial(4,i) binomial(4,j))
and (i-j)y_ij separately and use their respective outer products.
Omit zero vectors. No other channels, half factor, background or constant.
Absolute energy zero unchanged.

D is the product in ascending i of (c†_iu+c†_id)/sqrt(2) on vacuum.
Total beta=0.5,1,2,4. Each half theta=beta/2. At each beta compare
both dt=0.025 and 0.0125 to one continuous-time FuzzifiED reference.
For W=exp(-theta H)D return <W|O|W>/<W|W> for O=H (total energy)
and X/5 (transverse polarization per orbital, no factor 1/2).

Separately verify global fixed-particle ground energy E0 across all
symmetries, multiplicity, and squared projection q=<D|P0|D> on its
eigenspace. Do not assume the scalar exchange-even trial reaches E0.
Report polarization in normalized P0 D if supported, otherwise unavailable.
Resolve degeneracies and document residuals and uncertainty in support.

Return named rows with p,V0,V1,h,beta,E_beta,x_beta,E0,x0,q,multiplicity,
reference residuals, version and failure reasons. Preserve partial rows.
Independent pinned Julia FuzzifiED reference only. No fitted offsets,
trial changes or eigenvectors shared with the sampler.

# Zhou SO(3)lver SO(5) DQCP: exact low-spin block dimensions

At half filling there are `2N` fermions in four species: two flavor states in
each of segments A and B. Each species has `N` orbitals with
`m=-(N-1)/2,...,(N-1)/2`. The A and B populations are summed subject to
`n_A+n_B=2N`; fixing either population separately gives the wrong answer.

Let `F_N(a,b,l)` count occupation states with `2S_A^z=a`, `2S_B^z=b`, and
`L_z=l`. It is the coefficient of `z^(2N) u^a v^b t^(2l)` in

```
product_m (1+z*u*t^(2m)) (1+z/u*t^(2m))
          (1+z*v*t^(2m)) (1+z/v*t^(2m)).
```

The irreducible block dimension is the three highest-weight differences

```
d_N(s_A,s_B,L) = Delta_a Delta_b Delta_l F_N(a,b,l)
                 at (a,b,l)=(2s_A,2s_B,L),

Delta_a F(a,b,l) = F(a,b,l)-F(a+2,b,l),
Delta_b F(a,b,l) = F(a,b,l)-F(a,b+2,l),
Delta_l F(a,b,l) = F(a,b,l)-F(a,b,l+1).
```

This counts each `SU(2)_A x SU(2)_B x SO(3)` multiplet once, matching the
composite dimensions printed by the production solver. The orbital and flavor
magnetic degeneracies are therefore not multiplied into the displayed blocks.

| N | (s_A,s_B) | L=0 | L=1 | L=2 |
|---:|:---:|---:|---:|---:|
| 11 | (0,0) | 1,280,172 | 3,785,172 | 6,235,308 |
| 11 | (0,1) | 2,107,440 | 6,295,212 | 10,323,096 |
| 11 | (0,2) | 1,046,222 | 3,103,550 | 5,098,606 |
| 11 | (1,1) | 3,513,968 | 10,446,552 | 17,155,256 |
| 11 | (1,2) | 1,738,024 | 5,179,662 | 8,488,658 |
| 11 | (2,2) | 869,902 | 2,583,110 | 4,234,386 |
| 12 | (0,0) | 10,806,640 | 32,155,445 | 53,036,905 |
| 12 | (0,1) | 18,626,026 | 55,612,834 | 91,573,232 |
| 12 | (0,2) | 10,066,254 | 29,978,632 | 49,381,800 |
| 12 | (1,1) | 32,263,343 | 96,165,089 | 158,405,709 |
| 12 | (1,2) | 17,435,371 | 52,004,833 | 85,580,546 |
| 12 | (2,2) | 9,485,919 | 28,253,127 | 46,485,529 |

`count_dimensions.py` evaluates the character with Gaussian-binomial
polynomials and integer convolution; `verify_independently.py` uses a separate
occupation-bit DP with Python arbitrary-precision integers. Both reproduce
all 18 N=10 Job 2833 dimensions and agree on all 36 N=11/12 values.

Run from this folder:

```
python count_dimensions.py
python verify_independently.py
```

The machine-readable receipt is `dimensions.json`. Neither script constructs
the solver block basis or performs diagonalization.

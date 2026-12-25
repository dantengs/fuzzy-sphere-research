# Independent scalar and vector moment derivation

A direct calculation of the two outer pair transfers in [scalar.py](scalar.py). Here the symbol z means the rotation probability 1−y. The Wick implementation uses a different z equal to the tangent of the half-angle.

## 1. Coherent-orbital representation of the contact Hamiltonian

Write L=n-1 and U=2L+1. Let w be a normalized spin-L/2 coherent
orbital with uniform spherical probability measure dw.

Its components in the orbital basis are

    w_k = sqrt(binomial(L,k)) alpha^(L-k) beta^k.

The tensor square lies entirely in the maximum-spin pair space.
Its components at fixed total orbital index have precisely the
normalized contact CG coefficients of states.contact.

Consequently, if P is the maximum-spin pair projector,

    integral |w,w><w,w| dw = P/U.

The normalization follows by taking the trace, since rank(P)=U.

At this orbital introduce two flavor doublets, with basis phases
chosen exactly as follows.

    Doublet A = (0,-2)
    Doublet B = (3, 1)

Denote their first and second annihilators by a and b, respectively,
with a doublet subscript where needed. All operators below are at w.

The invariant pair creator is

    Delta^+ = a_A^+ a_B^+ + b_A^+ b_B^+.

Indeed b_A^+ b_B^+ = -c_2^+ c_1^+ = c_1^+ c_2^+.
This fixes the relative pair sign.

The local contact operator and the shifted Hamiltonian are

    h_w = 2 sum_{f<h} n_f n_h - Delta^+ Delta
    C   = integral (h_w-I) dw.

Define E_w=b^+(w)a(w) in a single doublet. Let f denote the filled
first component of that doublet, and |w> = E_w |f>.

For the full pole F=f tensor f,

    E_{w,A} E_{w,B}
      = b_A^+ a_A b_B^+ a_B
      = b_A^+ b_B^+ a_B a_A.

Two fermionic exchanges give the positive sign. The minus sign of
the pair transfer comes from -Delta^+ Delta in h_w.

The diagonal term of h_w on F is exactly one. Hence

    (h_w-I)|F> = -|w,w>
    C|F>       = -integral |w,w> dw.

All local operators used to factor the two doublets have even
fermion parity, so the tensor factorization introduces no further
signs.

## 2. Relative rotation and the first two powers

In each doublet R maps

    a^+ -> c a^+ + s b^+
    b^+ -> -s a^+ + c b^+.

Put y=c^2 and z=s^2=1-y. Write

    M_p(y) = <F|C^p R|F>.

Since each doublet has n occupied orbitals,

    <f|R|f> = c^n
    <u|R|f> = s c^(n-1)
    <f|R|v> = -s c^(n-1).

For coherent orbitals u,v let T=|<u|v>|^2. Then

    <u|R|v> = c^(n-2)(T-z).

To see this, decompose v into components along u and perpendicular
to u. A flip in the same orbital contributes c^n. A flip in an
orthogonal orbital contributes -s^2 c^(n-2), with the minus coming
from the reverse flip. Terms changing total occupancy at an orbital
have zero overlap.

Define the two orbital averages

    a = E[T]   = 1/n
    b = E[T^2] = 1/U.

They follow from the one-orbital and pair resolutions of identity.

Thus

    M_0 = y^n
    M_1 = -z y^(n-1).

The K11 contraction is the overlap of two transferred poles,

    M_11 = y^(n-2) (b - 2a z + z^2).

An alternative K02 contraction follows from inserting h_w-I
between <u,u| and R|F>. For A=|<w|u>|^2, the one-doublet matrix
elements of I,n_a,n_b,n_a n_b,b^+a,a^+b are respectively

    d, (1-A)d, A d, 0, A c^n, (1-A)s^2 c^(n-2),

where d=s c^(n-1).

Substituting these into h_w-I gives

    -y^(n-2) [A y - (1-A)z]^2.

The outer transfer in <F|C supplies the second minus sign. Therefore

    M_02 = b y^n
           - 2(a-b) y^(n-1) z
           + (1-2a+b) y^(n-2) z^2.

This proves M_02=M_11 using y+z=1. The implementation integrates
the two expressions separately.

## 3. Cubic moment and fermionic signs

The two outer C insertions each supply a minus sign. They cancel,

    M_3 = E_{u,v,w} <u,u| (h_w-I) R |v,v>.

Use the orbital invariants

    T = |<u|v>|^2
    A = |<w|u>|^2
    B = |<v|w>|^2
    G = <u|v><v|w><w|u>.

Write Gbar for the complex conjugate of G.

In a single doublet take matrix elements between <u| and R|v>.
Divide each matrix element by c^(n-2), and denote the resulting
quantities for I,n_a,n_b,n_a n_b,b^+a,a^+b by d,l,r,D,q,p.

Direct CAR reduction gives

    d = T-z
    l = d-G+z A
    r = Gbar-z A
    D = Gbar-A B
    q = -A s c
    p = (s/c) [T+B-G-Gbar-z(1-A)].

Here is a derivation of the reductions.

For arbitrary orbital vectors i,j, polarization of the one-flip
overlap gives

    <f|a^+(i)b(j)R|v> / c^(n-2)
        = <j|v><v|i> - z <j|i>.

Moving b(w) through b^+(w), and using the empty b sea, gives

    <u|n_b = <u|w> <f|a^+(u)b(w).

Using n_a=1-aa^+ and the filled a sea gives

    <u|n_a = <u| - <w|u> <f|a^+(w)b(u).

Their joint projection is

    <u|n_a n_b = <u|n_b - A <w|.

These identities yield l,r,D above. The reverse transfer has

    <u|b^+(w)a(w) = A <f|,

so q inherits the negative sign in <f|R|v>.

For p the bra contains two flips, at u and w. Orthogonalizing
those orbitals produces the factor 1-A, one square root from
the particle wedge and one from the hole wedge. Let W be their
span. A right flip in W contributes s c^(n-1), while a right
flip outside W contributes -s^3 c^(n-3). The projector identity

    (1-A)<v|P_W|v> = T+B-G-Gbar

gives p, with the collinear case defined by continuity.

Expanding Delta^+ Delta, the two same-doublet density products
contribute 4 D d. The inter-doublet densities contribute
2(l+r)^2. The invariant pair term subtracts l^2+r^2+p^2+q^2.
Finally the shift subtracts d^2.

The cubic integrand is consequently

    y^(n-2) [4 D d + l^2+r^2+4 l r - p^2-q^2-d^2].

The products here are ordinary squares of transition amplitudes.
The left bra already contains the required complex conjugation.
Taking absolute squares instead would change the contraction.

## 4. Reduction to one rational orbital sum

Independent uniform coherent orbitals give

    E[T] = E[A] = E[B] = a
    E[T^2] = E[A^2] = E[B^2] = b
    E[TA] = E[TB] = E[AB] = a^2
    E[G] = a^2
    E[TG] = E[AG] = E[BG] = a b
    E[G^2] = b^2.

The last identity is Tr[(P/U)^3]. The conjugate identities are
identical. The sole remaining invariant is

    tau = E[G Gbar] = E[T A B].

Fix w by rotational invariance and define

    Q_w = integral |<w|u>|^2 |u><u| du.

Then tau=Tr(Q_w^2). Aligning w with orbital index zero gives
Q_w as the partial matrix element of P/U, diagonal with entries

    binomial(L,k) / [U binomial(2L,k)],  0 <= k <= L.

Reversing the summation index yields the exact rational sum

    tau = sum_{j=0}^L binomial(L+j,j)^2
          / [U binomial(2L,L)]^2.

The implementation builds the binomials by an exact integer
recurrence and performs only one rational division for tau.

For clarity, before collecting powers of z the cubic average is

    M_3 = y^(n-3) [y P(z) - z Q(z)],

    P(z) = 6ab - 8tau + 2b^2
           + (4ab-4a^2-b)z + (2a-b)z^2,

    Q(z) = 2b + 2a^2 - 8ab + 2b^2 + 2tau
           - 4(a-2a^2+ab)z + (1-2a+b)z^2.

Q(z) comes exclusively from the square of the two-flip amplitude
p. Collecting y=1-z gives the four coefficients used below.

## 5. Projection and normalization

The vacuum seed is the uniform orbit average of F. Invariance of
C reduces both orbit integrals to the single relative measure

    6 y(1-y) dy.

For a shell coefficient with p occupied 03 pairs, q occupied 12
pairs and 2k transverse pairs, the angular dependence after phase
averaging is proportional to y^(p+k) (1-y)^(q+k). Its x=2y-1
insertion multiplies the integral by (p-q)/(n+4).

The original diagonal phi operator multiplies that coefficient by
2(p-q). Thus phi=2(n+4) times the x-weighted orbit average.
Isotropy of the five-vector contributes the additional factor 1/5
when reducing the two orientations to one relative coordinate.

For a monomial y^i z^j the exact vacuum integral is

    6 Beta(i+2,j+2).

The phi integral is the same quantity times

    4(n+4)^2 (i-j) / [5(i+j+4)].

Even when the cubic expression has i=-1, the projected integral
is well-defined because the measure supplies a factor y.
No case-specific continuation or numerical regularization is used.

**CLEAN.** Full available context checked before reading. Only the eleven authorized files were read. No empirical information, execution, Git inspection, or numerical evaluation entered this derivation.

## 1. Complete vector sector

Let \(k\) count down spins, \(V\) denote the orbital spin-2 representation, \(X\) the vacuum-fixed exchange, and \(S_-=\sum_i c^\dagger_{id}c_{iu}\).

At fixed \(k\), the orbital representation is
\[
\bigwedge^k V\otimes(\bigwedge^k V)^*.
\]
The filled up shell supplies the natural hole convention. Since
\[
\bigwedge^2V=V_3\oplus V_1,
\]
the multiplicities of orbital \(L=1\) for \(k=0,\ldots,5\) are
\[
(0,1,2,2,1,0).
\]
The mixed \(3\otimes1\) products cannot contain \(L=1\). Exchange pairs complementary \(k\)'s, leaving **three states at fixed \(M=0,p=-1\)**. Rotational degeneracy is separate.

Write \(F\) for the filled up shell. Choose
\[
A_1=-\frac1{\sqrt{10}}\sum_i m_i c^\dagger_{id}c_{iu}F,
\qquad A_2=S_-A_1/\sqrt3.
\]
The minus sign fixes the coherent trial gauge. The one-body orbital matrix is proportional to \(J_z\), hence a pure rank-one tensor acting on a singlet. Its trace vanishes, so \(S_+A_1=0\). Consequently these states belong to flavor spin \(3/2\).

For ordered wedge indices \(x=(r,s),r<s\), define the isometric particle-hole map
\[
|C\rangle=\sum_{x,y}C_{xy}
c^\dagger_{rd}c^\dagger_{sd}c_{y_2u}c_{y_1u}F.
\]
In particular, diagonal entries replace spinors in place without an extra sign.

Let \(T_{xx}=m_r+m_s\), and let \(P_J\) be the orbital wedge projectors. Define
\[
C_A=-T/\sqrt{30},\qquad
C_B=-\frac{T}{\sqrt{30}}
\left(\frac{P_3}{\sqrt{14}}-\sqrt{14}P_1\right).
\]
Then \(A_2=|C_A\rangle,\ B_2=|C_B\rangle\). Indeed,
\[
\operatorname{tr}(T^2P_3)=28,\quad
\operatorname{tr}(T^2P_1)=2.
\]
These tensors are orthonormal and span both rank-one copies. Orthogonality to \(S_-A_1\) implies \(S_+B_2=0\), hence flavor spin \(1/2\).

Fold each representative as \((C-XC)/\sqrt2\), in order \(A_1,A_2,B_2\).

## 2. Field, interaction and trial

For five particles, \(X=i^5 e^{-i\pi S_x}\). The flavor-spin ladder phases therefore give
\[
S_-A_2=-2XA_2,\qquad S_-B_2=XB_2.
\]
This exchange sign is crucial. The folded Hamiltonian is
\[
H=
\begin{pmatrix}
u_1&-\sqrt3h&0\\
-\sqrt3h&u_A-2h&v\\
0&v&u_B+h
\end{pmatrix}.
\]

An exact implementation needs only ordered pair and wedge tensors. Put
\[
g=(9V_0+7V_1)/5,\quad
W_{(r,s),ij}=\delta_{ri}\delta_{sj}-\delta_{rj}\delta_{si},
\quad F_{ij,xu}=\sum_k W_{x,ik}W_{u,jk}.
\]
With contract \(U\), define
\[
\mathcal U(C)=2gC-\sum_{abij}U_{abij}F_{bj}CF_{ai}.
\]
The subtraction follows from the up-hole anticommutator. The first term uses the rotational partial trace of \(U\). No pair half-factor enters.

The exact coefficients are
\[
u_1=g-\frac1{10}\sum_{ij}m_im_j U_{ijji},
\quad
u_A=\langle C_A,\mathcal U(C_A)\rangle_F,
\quad u_B=\langle C_B,\mathcal U(C_B)\rangle_F,
\quad v=\langle C_B,\mathcal U(C_A)\rangle_F.
\]

An independent sign check follows by applying the interaction to the diagonal tensor \(T\):
\[
\mathcal U(T)=(u_1+7V_1/5)T-2V_1TP_3.
\]
For diagonal elements, sum the two single-flip actions and the spectator exchange contributions, removing the internal occupied pair twice. For distinct equal-weight wedge pairs, the four antisymmetrized contractions cancel the symmetric channel and give the last term. Unequal weights vanish by orbital conservation. Thus
\[
u_A=u_1+7V_1/5-28V_1/15,\qquad
v=-2\sqrt{14}\,V_1/15<0.
\]
Retain the direct contraction for \(u_B\).

For a down subset \(I\), the coherent trial amplitude is
\[
-\frac{2\sum_{i\in I}m_i}{\sqrt{10}\,2^{5/2}}.
\]
This proves odd exchange parity and yields the normalized folded trial
\[
t=(1,\sqrt3,0)^T/2.
\]
All coherent cross terms survive. The connected negative off-diagonal chain guarantees a unique lowest fixed-\(M\) state with strictly positive components and nonzero trial support by Perron–Frobenius.

## 3. Recommended stochastic representation

Use the certified dyadic block-rate construction of `BOUNDARY_PLAN.md`, generalized to dimension three. Preserve \(a=\max H_{ii}\), \(G=aI-H\), the frozen power selection, least covering binary64 \(q\), and \(R=G/q\).

**Use two uniform physical boundary labels**, with groups
\[
S_0=\{A_1\},\qquad S_1=\{A_2,B_2\}.
\]
These correspond to complementary down-count pairs. The scalar three-label partition is structurally unsuitable because the vector sector has only two trial-supported coordinates.

For each draw generate the complete prescribed Poisson layer vector, then exactly one uniform integer in \(\{0,1\}\). With \(n=L+M,\ w=R^nt,\ c=Ht\), return
\[
D=2\sum_{i\in S_J}t_iw_i,\qquad
K=2\sum_{i\in S_J}c_iw_i.
\]
Keep \(c_Bw_B\), including its sign.

Both supported coordinates remain positive by their mutual link, and \(w_B>0\) after one step. Consequently every allowed draw has \(D>0\). Label averaging restores the complete contraction, including the midpoint insertion by commutation. Poisson composition restores both absolute moments with \(e^{\beta(q-a)}\).

The inherited block bound gives \(D\le2,\ |K|\le2\|H\|_\infty\). At long projection, physical label variation survives even when order-conditioned ratios concentrate, provided the two trial-supported insertion ratios differ. Here their difference is \(u_1-u_A\ne0\). This is genuine boundary sampling with no injected noise. Statistical passage remains unguaranteed.

## 4. Independent verification and freeze

Before coding approval, independently check signed wedge orientation, both central exchange phases, the tensor identity above, orbital closure, coherent determinant expansion, and every Hamiltonian entry. Independently verify label averaging, zero-order support, adjacent-order identity after averaging, midpoint composition, certified rate rounding and absolute restoration.

Retain the exact vector scope schedule and seeds, using trial identifier 2 independently of parity calculation. Preserve all paired jackknife windows, concentration gates, Poisson tails, per-label diagnostics, scale and arithmetic failures, sealed records and separate authorization gates. No scalar remeasurement or adaptive changes.

This is a static analytical proposal. Source revision identity was supplied by the contract and was not independently verified through Git. No implementation or stage is authorized.
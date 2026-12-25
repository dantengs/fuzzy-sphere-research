# arXiv:2512.02234 对通用 $O(N)$ fuzzy-sphere 模型的 $O(5)$ 推广备忘录

## 来源与结论边界

本文核对的来源是 Wenhan Guo、Zheng Zhou、Tzu-Chieh Wei、Yin-Chen He, *The $O(N)$ Free-Scalar and Wilson-Fisher Conformal Field Theories on the Fuzzy Sphere*, arXiv:2512.02234（当前 PDF 共 17 页，PDF 日期 2026-06-05）。下文同时核对了开放获取 PDF 与 arXiv TeX 源 `resubmit.tex`。

最重要的边界是：论文只数值实现了 $O(2)$、$O(3)$、$O(4)$；$O(5)$ 是其通用公式的直接推广，但论文没有给出 $O(5)$ 的最优参数或最大可达尺寸。因此，下面把“论文明确给出”与“用于 $O(5)$ 首跑的推论”分开标记。

这套六-flavour $O(5)$ 模型也不是四-flavour 的 $SO(5)$ DQCP/WZW 模型。前者瞄准普通 $O(5)$ Wilson–Fisher 或自由标量 CFT；后者瞄准带 WZW 项的 DQCP 伪临界物理。二者虽共享 $mathbf 1,mathbf 5,mathbf{10},mathbf{14}$ 等表示标签，却不能共用 Hamiltonian 或临界参数。

## 1. 六 flavour 与适合 ED 的基底

论文对一般 $O(N)$ 使用 $(N+1)$ 个费米子 flavour：$psi_0$ 是 $O(N)$ singlet，$psi_{1},\ldots,psi_N$ 构成 $O(N)$ vector；总填充固定为

\[
N_e=N_{\rm orb}=2s+1,
\]

即每个 Landau orbital 平均一个费米子。取 $l_B=1$ 后，$R=\sqrt{N_{\rm orb}}$。（PDF pp.2–3；TeX Sec. II）

因此 $O(5)$ 恰好需要六个 flavour，按原论文的指标约定为

\[
(c_{m,0},c_{m,1},c_{m,2},c_{m,3},c_{m,4},c_{m,5}) .
\]

为把 $SO(5)$ 的 rank-2 Cartan 子群对角化，应对 vector flavours $(1,2)$ 与 $(3,4)$ 分别做复基变换，而让 singlet $0$ 与剩余 vector flavour $5$ 不变：

\[
\widetilde{\mathbf c}_m
=\operatorname{diag}(1,U_2,U_2,1)\mathbf c_m,
\qquad
U_2=\frac1{\sqrt2}
\begin{pmatrix}1&i\\1&-i\end{pmatrix}.
\]

两个可直接用于 block diagonalization 的 Cartan charges 是

\[
Q_1=\sum_m(\tilde n_{m,1}-\tilde n_{m,2}),\qquad
Q_2=\sum_m(\tilde n_{m,3}-\tilde n_{m,4}).
\]

$\tilde c_{m,5}$ 对这两个 $U(1)$ 荷均为中性。这个结论来自论文对奇数 $N$ 的通式 $U=\operatorname{diag}(1,U_2,\ldots,U_2,1)$，而不是额外猜测。（PDF pp.11–12；TeX Appendix “Basis Transformation”）

实现时应以这里的 number difference 为准。TeX 后面重述 $O(2)$ 的 $Q$ 和 $O(3)$ 的 $S_z$ 时各有一个明显下标笔误，把第二个 number operator 写成了混合双线性；前面的基底变换式和通用 $Q_i$ 公式是彼此一致的。

## 2. Hamiltonian、符号与尺度约定

定义

\[
n_{\alpha\beta}=\psi_\alpha^\dagger\psi_\beta+\psi_\beta^\dagger\psi_\alpha,
\quad
\omega_{\alpha\beta}=i(\psi_\alpha^\dagger\psi_\beta-\psi_\beta^\dagger\psi_\alpha),
\quad
V_a=n_{0a},
\]

以及 $n_{\rm tot}=\frac12\sum_{\alpha=0}^{N}n_{\alpha\alpha}$。论文固定 $(n_{\rm tot})^2$ 的系数为 $+1$，它同时定义了其余耦合的微观能量单位。

Wilson–Fisher ansatz 为

\[
\mathcal H_1=(n_{\rm tot})^2
-U_1\sum_{a=1}^{N}V_a\nabla^2V_a+h_1n_{00}.
\]

自由标量（Gaussian）ansatz 为

\[
\mathcal H_2=(n_{\rm tot})^2
+U_2\sum_{0\leq\alpha<\beta\leq N}
\omega_{\alpha\beta}\nabla^2\omega_{\alpha\beta}
+\frac{h_2}{R^2}n_{00}.
\]

必须保留的三个符号差异是：

1. WF 梯度项前是 $-U_1$，Gaussian 项前是 $+U_2$；不要把两者机械写成相同符号。
2. WF tuning field 是 $h_1n_{00}$，没有 $R^{-2}$；Gaussian 的 curvature/mass tuning 是 $(h_2/R^2)n_{00}$。
3. 论文最优点均满足 $U_{1,2}>0$、$h_{1,2}<0$。由于球面 $\nabla^2Y_{\ell m}=-\ell(\ell+1)Y_{\ell m}/R^2$，代码中若改用正定的 $-\nabla^2$，耦合符号也必须同步改写。（PDF p.3；TeX Eqs. `WFAnsatz`, `GaussianAnsatz`）

## 3. $O(5)$ generators、Casimir 与低表示标签

论文采用 Hermitian $SO(N)$ generators

\[
T_{ab}=\frac{i}{\sqrt2}\sum_m
\left(c_{m,a}^\dagger c_{m,b}-c_{m,b}^\dagger c_{m,a}\right),
\qquad 1\leq a<b\leq N,
\]

以及

\[
C_2=\sum_{a<b}T_{ab}T_{ab}.
\]

其归一化是 $T(\square)=1$、$C_2(\square)=(N-1)/2$。故 $O(5)$ 首跑最常用的 Casimir 字典为：

| $SO(5)$ 内容 | 物理算符 | $C_2$ |
|---|---|---:|
| singlet $\mathbf1$ | $S$、stress tensor | $0$ |
| vector $\mathbf5$ | $\phi_a$ | $2$ |
| antisymmetric rank-2 $\mathbf{10}$ | current $J^\mu_{[ab]}$ | $3$ |
| symmetric traceless rank-2 $\mathbf{14}$ | $t_{(ab)}$ | $5$ |

Casimir 只识别 connected $SO(5)$ 表示。完整 $O(5)$ 还包含 improper reflection；对于限制到 $SO(5)$ 后相同、但相差 determinant twist 的表示，必须另测一个 reflection quantum number。对六-flavour 基底，一个方便的 improper operation 是对单个 vector flavour（例如 $c_5$）变号。Cartan charges 与 Weyl/reflection operators 并非总能同时对角化；应像论文 Appendix 的通用策略一样，只在相容的 weight sectors 中追加离散量子数。（PDF pp.12–13）

论文没有给出完整的 $O(5)$ Weyl-sector 枚举。实现上的自然推广是使用 $(Q_1,Q_2)$、$SO(5)$ Casimir 与 signed permutations/reflections 联合标记；这是群论推广，必须用预期简并度做单元测试，不能把论文的 $O(4)$ 五类 $D_8$ sectors 原样照搬。

## 4. 能标定标：不要只固定一个能级

主文使用 state–operator correspondence

\[
\Delta_{\mathcal O}=\frac{v}{R}(E_{\mathcal O}-E_0)
\equiv\alpha(E_{\mathcal O}-E_0),
\qquad \alpha=\frac vR.
\]

论文不是先验指定 $v$，而是把 $\alpha$ 与 Hamiltonian 参数一起优化。Appendix 的目标向量包含

\[
(T,J,\phi,S,t,
\partial\phi-\phi,\partial S-S,\partial t-t,
\partial\partial\phi-\phi),
\]

对应的 CFT 目标为

\[
(3,2,\Delta_\phi^{\rm ref},\Delta_S^{\rm ref},
\Delta_t^{\rm ref},1,1,1,2).
\]

其加权 cost 为

\[
Q_{\rm cost}=
\left[\frac{\sum_iW_i(\Delta_i-\alpha E_i)^2}
{\sum_iW_i}\right]^{1/2},
\qquad
\alpha_*=
\frac{\sum_iW_iE_i\Delta_i}{\sum_iW_iE_i^2}.
\]

权重随参考标度维数的平方反比衰减，从而强调低能态。主公式要求 primary energies 先减去 $E_0$；Appendix 的紧凑 $E$ 向量省略了这一记号，但明确保留了 descendant 与 primary 的能量差。（PDF pp.4–5, 11）

对 $O(5)$，应使用 $O(5)$ 自身的 $\Delta_\phi^{\rm ref},\Delta_S^{\rm ref},\Delta_t^{\rm ref}$。论文没有提供这些数值，不能用 $O(4)$ bootstrap targets 代替。即使暂时缺少高精度 target，也至少可先用 $\Delta_T=3$、$\Delta_J=2$ 和后裔间隔 $1,1,1,2$ 做受限 cost，再逐步加入可信的 $O(5)$ 数据。

## 5. $O(2)$/$O(3)$/$O(4)$ 的优化方法与可用于 $O(5)$ 的经验

论文在每个 $N_{\rm orb}$ 上联合优化 $(U_1,h_1,v)$ 或 $(U_2,h_2,v)$；最大尺寸分别为 $O(2):11$、$O(3):10$、$O(4):9$。最大尺寸的结果是：

| 模型 | $U$ | $h$ |
|---|---:|---:|
| $O(2)$ WF | 0.270 | -0.084 |
| $O(3)$ WF | 0.264 | -0.096 |
| $O(4)$ WF | 0.255 | -0.106 |
| $O(2)$ Gaussian | 0.148 | -0.070 |
| $O(3)$ Gaussian | 0.140 | -0.070 |
| $O(4)$ Gaussian | 0.132 | -0.072 |

他们用四项检查降低 overfitting 风险：最小 cost 随 $1/\sqrt{N_{\rm orb}}$ 向零下降；最优参数跨尺寸稳定；沿临界线附近 cost 较平坦；未纳入 cost 的其他能级和相关函数仍与 CFT 一致。Gaussian 模型存在明显 even–odd $N_{\rm orb}$ 效应，因此主分析优先偶数尺寸。（PDF pp.4–5）

对 $O(5)$ 的安全做法是把上表趋势只作为搜索初值：保持 $U_1>0,h_1<0$ 与 $U_2>0,h_2<0$，然后重新逐尺寸优化。线性趋势大致指向 WF $(U_1,h_1)\sim(0.245,-0.115)$、Gaussian $(U_2,h_2)\sim(0.124,-0.072)$，但这两个数是外推种子，不是论文结果，也不能作为最终临界参数引用。

## 6. 建议的 $O(5)$ 首跑验收顺序

1. 先验证六 flavour、$N_e=N_{\rm orb}$、$Q_1,Q_2$ 和 reflection sectors 的维数总和等于未分块 Hilbert 空间。
2. 用 $C_2=0,2,3,5$ 与角动量 $\ell$ 找到 $S/\phi/J/t/T$ 候选态，并核对表示简并度。
3. 对每个可承受的 $N_{\rm orb}$ 联合扫描 $(U,h)$，解析消去 $\alpha=v/R$，再最小化谱 cost。
4. WF 与 Gaussian 必须分开使用各自 Hamiltonian 符号和 $h/R^2$ 约定；Gaussian 优先比较偶数尺寸。
5. 最后才检查未进入 cost 的共形塔与二点函数。若只有被拟合的几个能级正确，而其他塔不收敛，不能宣称已实现 $O(5)$ CFT。

这一路线直接继承论文已经在 $O(2)$、$O(3)$、$O(4)$ 上验证的优化框架，同时把 $O(5)$ 尚未由论文验证的部分明确隔离出来。

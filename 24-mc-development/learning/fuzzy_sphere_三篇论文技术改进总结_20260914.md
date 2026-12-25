# 三篇论文对 fuzzy sphere 计算的技术改进：从共形生成元、primary 净化到认证降阶仿真

> 阅读对象：arXiv:2409.02998v2、arXiv:2602.04958v1、arXiv:2609.11675v1  
> 整理日期：2026-09-14  
> 目标：提炼可复用的数值方法，而不是只复述论文结论。本文中的章节、公式和图号均指对应 arXiv 版本。

## 1. 一页结论

这三篇论文解决的是 fuzzy sphere 计算链条上三个不同、但可衔接的瓶颈：

1. **arXiv:2409.02998** 解决“如何从微观 fuzzy-sphere Hamiltonian 构造红外 CFT 的 \(P_A,K_A\)”：它把 Hamiltonian density 的 \(\ell=1\) 球谐矩变成 \(\Lambda_A=P_A+K_A\)，并把“调临界 Hamiltonian”和“调生成元”分开，从而消除谱中看不见、却会污染生成元的 descendant 项。
2. **arXiv:2602.04958** 解决“高能谱变密以后怎样稳定地区分 primary 与 descendant，并据此提取 OPE”：“小 \(|K|^2\) 子空间”与普通 descendant 之间存在 \(O(1)\) 谱隙，因而可以先投影到 primary 子空间，再在其中重对角化 Hamiltonian。这显著减轻了 primary–descendant 混合和 avoided crossing 对大-\(N\) 外推的破坏。
3. **arXiv:2609.11675** 解决“在多维耦合空间里反复 ED 太贵”：以 exact-\(L\) 的角动量耦合基替代只固定 \(L_z\) 的 m-scheme，再用带残差证书的 reduced-basis method（RBM）从少量 ED snapshots 连续重建能量、观测量及其耦合导数。作者报告搜索成本降低约两个数量级。

最重要的综合认识是：**第三篇降低“找到临界区域并生成低能谱”的成本；第一篇把低能谱升级为可检验的近似共形表示；第二篇再从该表示中净化 primary 并稳定提取 OPE。** 三者并非互相替代，而是分别优化 solver、symmetry/operator reconstruction 和 state/data extraction。

## 2. 精读版本与术语约定

| 论文 | 本文采用版本 | 主要对象 | 核心贡献 |
|---|---|---|---|
| [Constructing the Infrared Conformal Generators on the Fuzzy Sphere](https://arxiv.org/abs/2409.02998) | v2，2025-08-21；最初提交于 2024-09-04 | 3d Ising fuzzy sphere | 从微观算符构造并调优红外共形生成元 |
| [Improving 3d Ising OPE Coefficients with Fuzzy Sphere Conformal Generators](https://arxiv.org/abs/2602.04958) | v1，2026-02-04 | 3d Ising fuzzy sphere | 用 \(|K|^2\) 谱隙提取 primary，改进 OPE 外推 |
| [Certified reduced-basis emulation of conformal field theories on the fuzzy sphere](https://arxiv.org/abs/2609.11675) | v1，2026-09-10 | Ising 与三 flavor \(O(2)\) fuzzy sphere | exact-\(L\) ED + certified RBM，加速临界参数扫描 |

| 本文固定用语 | 含义 |
|---|---|
| fuzzy-sphere regularization | 模糊球正则化；LLL 投影给出的保持 \(SO(3)\) 的有限 Hilbert 空间 |
| primary / descendant | 共形初级态 / 后裔态 |
| \(\Lambda_A\) | \(P_A+K_A\)，由能量密度的 \(\ell=1\) 矩构造 |
| \(|K|^2\) | \(\sum_A K_A^\dagger K_A\)，用于识别接近被 \(K_A\) 湮灭的态 |
| exact-\(L\) | 从建基开始就固定总角动量 \(L\)，而非只固定 \(L_z\) 后再测量 \(\langle L^2\rangle\) |
| RBM / eigenvector continuation | 由少量精确本征态 snapshots 张成低维子空间，在耦合空间中做投影求解 |
| certificate | RBM Ritz pair 的精确残差范数及由此得到的后验误差界 |

## 3. 三篇论文处在同一计算链条的什么位置

| 计算环节 | 传统瓶颈 | 论文给出的改进 | 改善的主要量 |
|---|---|---|---|
| 建立 Hilbert-space block | 固定 \(L_z\) 的 block 混入所有 \(L\)，维数大且近简并时 \(L\) 判定不稳 | 2609.11675 的 exact-\((L,Q)\) / exact-\((L,\mathbb Z_2)\) 基 | block 维数、ED 时间、量子数可靠性 |
| 扫描临界耦合 | 每个网格点、每个 \(N\) 都做一次 ED | 2609.11675 的 certified greedy RBM | 参数扫描总成本、连续性、导数 |
| 构造红外共形对称性 | 只有 \(H\simeq D\)，没有可直接使用的 \(P,K\) | 2409.02998 的 \(\Lambda=P+K\) 构造与独立 generator tuning | 共形代数、matrix element、CFT cutoff |
| 识别 conformal multiplet | 依赖 \(\Delta+n\) 的近整数间隔；密谱中混合严重 | 2409.02998 的 \(K\)-annihilation/Casimir；2602.04958 的小-\(|K|^2\) 投影与重对角化 | primary 判别、跨 \(N\) 态追踪 |
| 提取 OPE | 使用单个能量本征态，受 primary–descendant 混合和微观算符污染 | 2602.04958 的 primary-subspace states、球谐矩、Ward identity 检查和污染扣除 | OPE 大-\(N\) 外推稳定性 |

## 4. arXiv:2409.02998：把“谱接近 CFT”升级为“显式近似共形代数”

### 4.1 原有问题

早期 fuzzy-sphere 工作主要利用 state–operator correspondence：把球面 Hamiltonian 的低能级解释为算符维数，并以 \(\Delta_{\mathrm{desc}}\simeq\Delta_{\mathrm{primary}}+n\) 组织 conformal tower。这个方法在低能、稀疏谱中有效，但有三个缺陷：

- 它不能直接检验某个候选态是否被 \(K_A\) 湮灭。
- 高能处不同 conformal multiplet 的能级接近，微小 irrelevant deformation 就能造成强混合。
- 仅从能谱无法看见 Hamiltonian density 中的总空间导数；这些项不改变 \(H\)，却会改变含位置权重的共形生成元。

第三点是这篇论文最关键的洞察：**对 Hamiltonian 的调参正确，不代表对 conformal generator 的调参也正确。**

### 4.2 只从 \(T^{00}\) 一侧构造 \(\Lambda_A=P_A+K_A\)

在 \(\mathbb R\times S^2\) 上，CFT 生成元满足

$$
P^A=\int d^2\Omega\,\bigl(\hat x^A T^0{}_0+iT^{0A}\bigr),\qquad
K^A=\int d^2\Omega\,\bigl(\hat x^A T^0{}_0-iT^{0A}\bigr).
$$

论文不尝试分别重建 \(T^{00}\) 与 \(T^{0A}\)，而先构造

$$
\Lambda^A\equiv P^A+K^A=2\int d^2\Omega\,\hat x^A T^0{}_0.
$$

数值上以微观 Hamiltonian density \(\mathcal H\) 近似 \(T^0{}_0\)，因此 \(\Lambda_A\) 就是 \(\mathcal H\) 的 \(\ell=1\) 球谐分量。这样做有两项实际收益：

- 不需要单独求一个在 RG flow 上并不受 Lorentz invariance 保护的 \(T^{0A}\) 微观表达式。
- 只需计算 \(j_z=0,1\) sector 的少量矩阵元，其余分量可由 Wigner–Eckart 定理恢复。

论文还解释了为什么从精确旋转 Noether current 直接构造 \(P-K\) 会失败：LLL 投影把局域反对易关系变成非局域 kernel，使朴素 current 的相关积分成为零；要修复它等价于重新构造一个含无限局域算符展开的红外 stress tensor（Appendix B）。因此实际算法在 \(H\) 本征基中，按能量差的正负把 \(\Lambda\) 的矩阵元分成升能的 \(P\) 与降能的 \(K\)。这避免了数值求 \([D,\Lambda]\) 所带来的误差放大。

### 4.3 用 conformal perturbation theory 调 Hamiltonian

论文把微观能量密度写为

$$
\mathcal H=\gamma T^0{}_0+\sum_{\mathcal O}g_{\mathcal O}\mathcal O.
$$

积分到 \(H\) 后，空间总导数消失，只剩 primary deformation。作者利用已知 bootstrap 维数和 OPE 数据，拟合 \(\sigma,\epsilon,\epsilon',\partial\sigma,\partial\epsilon\) 等低能态的一阶能移，提取 \(\gamma,g_\epsilon,g_{\epsilon'}\)，并以

$$
g_\epsilon=g_{\epsilon'}=0
$$

定义改进的临界点。在 \(V_1=1\) 的规范下得到

$$
V_0=4.825,\qquad h=3.158.
$$

与直接最小化若干能级相对 bootstrap 偏差相比，这种调法的优势不是某一个有限 \(N\) 点上误差必然更小，而是它直接消除了最 relevant 与最低 irrelevant primary deformation，因而更有理由获得更快、更可解释的大-\(N\) 收敛。

### 4.4 把 generator tuning 与 Hamiltonian tuning 分离

即使 \(g_\epsilon=g_{\epsilon'}=0\)，\(\mathcal H\) 仍含 \(\nabla^{2n}\mathcal O\) descendant。它们在 \(H=\int\mathcal H\) 中积分为零，却在 \(\Lambda_A\) 中不为零。利用

$$
\nabla^2\hat x^A=-2\hat x^A,
$$

论文得到

$$
2\int d^2\Omega\,\hat x^A\sum_{n\ge 0}g_{\nabla^{2n}\mathcal O}\nabla^{2n}\mathcal O
=2\left[\sum_{n\ge0}(-2)^n g_{\nabla^{2n}\mathcal O}\right]
\int d^2\Omega\,\hat x^A\mathcal O.
$$

因此，在固定 \(N\) 时，同一 primary family 的所有 scalar descendants 对 \(\Lambda_A\) 的污染都坍缩到一个系数中。**不必为每个 descendant 新增一个微观算符；只需在构造 \(\Lambda\) 时，把原 Hamiltonian 的耦合视为一组独立于 \(H\) 的新参数。** 这是该文最有复用价值的 operator-improvement 技巧。

作者用 \(V_0,V_1,h\) 的三个独立组合（等价于两个相对 shift 加一个整体归一化）满足

$$
\langle 0|\widetilde\Lambda_z|\partial\epsilon\rangle=0,
\qquad
\langle 0|\widetilde\Lambda_z|\partial\partial^2\epsilon\rangle=0,
\qquad
\langle\epsilon|\widetilde\Lambda_z|\partial\epsilon\rangle=\sqrt{2\Delta_\epsilon}.
$$

这会同时压低 \(\nabla^2\epsilon,\nabla^4\epsilon,\ldots\) family 的综合污染，并用第三个条件校准 stress-tensor descendant 引起的整体归一化误差。

为什么这比单纯增加 \(N\) 更有效？领先污染 \(\nabla^2\epsilon\) 的收敛约为 \(N^{-0.206}\)，极慢。Fig. 6 显示，在未做额外 generator tuning 时，某些本应趋于零的矩阵元到 \(N=16\) 仍可能表面上“越算越差”，只有带理论幂次的外推才回到零。直接消掉该方向，比等待极大的 \(N\) 现实得多。

### 4.5 从生成元得到新的诊断量

论文把此前“看能级”的判断升级成四种直接的共形检验：

1. **矩阵元检验**：低能 \(\Lambda_z\) 矩阵元通常达到约 \(1\%\) 或更好；到 \(\Delta\sim5\) 后误差增长到数个百分点。接近 shortening condition 的小矩阵元对破缺特别敏感。
2. **代数检验**：检查 \([K_z,P_z]=2D\)。在 \(N=10\) 的完整 \(j_z=0\) Hilbert space 中，约从 \(\Delta\sim5.25\) 起偏差大幅增长；跨 \(N\) 的经验 cutoff 为

   $$
   \Lambda_{\mathrm{CFT}}\approx1.66\sqrt N.
   $$

   这把“哪些高能态仍可信”从主观能谱判读变成可量化的代数误差。
3. **primary 判别**：对 \(|K|^2=\sum_AK_A^\dagger K_A\) 对角化，寻找小本征值态；候选态不必是单个能量本征态。
4. **Casimir / multiplet 重建**：先用 \(K\) 找 primary，再反复施加 \(P\) 生成 descendants。对于 \(T'\)、\(C_{\mu\nu\rho\sigma}\) 这类被多个能量本征态强烈混合的对象，重建态的生成元矩阵元与 Casimir 明显改善。

### 4.6 该方法没有解决什么

- \(K\) 本身在接近 UV cutoff 时失真，小 \(|K|^2\) 不再自动可信，必须同时检查 commutator。
- 接近 conserved-current 或 free-field shortening 的 descendants 也可能有很小的 \(|K|^2\)，会伪装成 primary。
- generator tuning 依赖若干已知 CFT 低能数据；它不是完全无先验的临界点搜索器。
- 该文改进的是 operator/state 质量，不是 ED 的时间和内存复杂度。

## 5. arXiv:2602.04958：把 \(K\) 变成有谱隙保护的 primary-subspace filter

### 5.1 相对前作的实质推进

2024 工作已经展示“小 \(|K|^2\)”可找 primary，但仍带有经验性。2026 OPE 论文给出更强的 representation-theory 论证，并把它变成完整的数值投影流程：

1. 构造调优后的 \(\Lambda=K+P\)。
2. 仅保留降低能量的矩阵元得到 \(K\)，令 \(P=K^\dagger\)。
3. 由 \(j_z=0,1\) 的 \(K_z\) 矩阵元与 Wigner–Eckart 关系构造完整 \(|K|^2\)，避免显式计算更昂贵的 \(K_\pm\)。
4. 取小-\(|K|^2\) 子空间。
5. 在该子空间中重对角化 \(H\)，得到更接近 CFT primary 的态，而不是继续使用原始能量本征态。

重对角化是关键：\(|K|^2\) 负责把 primary 与 descendant 分开，\(H\) 再负责在剩余的 primary–primary 混合中选取平滑的近似 scaling operators。

### 5.2 \(O(1)\) 谱隙为何存在

对维数 \(\Delta_0\)、spin \(\ell_0\) 的 primary，其 level-\(n\)、spin-\(\ell\) descendant 满足

$$
|K|^2|n,\ell\rangle
=\lambda(\Delta_0,n,\ell,\ell_0)|n,\ell\rangle,
$$

$$
\lambda=(2\Delta_0+n-3)n+(\ell+\ell_0+1)(\ell-\ell_0).
$$

结合 3d unitary bound，论文证明：除 shortening 附近的少数例外外，primary 的本征值为 0，而 descendant 满足 \(|K|^2\ge1\)，且大多数远大于 1。Ising 中 \(|K|^2<1\) 的主要例外被明确分类：

- 近自由标量的 \(\partial^2\sigma\)，\(|K|^2=2(2\Delta_\sigma-1)\simeq0.0726\)；
- 近守恒高自旋流的 divergence，特别是 leading double-twist \([\sigma,\sigma]_{\ell_0}\) 的 \(\partial\cdot C\)；
- 某些 leading triple-twist descendants 的值接近 1。

数值上作者采用 \(|K|^2\le0.17\) 作为 primary 候选阈值，并显式剔除理论上已知的 almost-primary descendants。Fig. 2 显示，随着 \(N\) 增大，有限-\(N\) 落在 \(0.17<|K|^2<1\) 的中间态逐步离开该窗口。

还有一个额外稳定性：若

$$
K=K_{\mathrm{CFT}}+\mathcal O_{\mathrm{irr}},
$$

则在 primary 子空间内 \(K_{\mathrm{CFT}}\) 湮灭态，\(|K|^2\) 的前三个线性项都消失，primary 小本征值的偏差从 \(\mathcal O_{\mathrm{irr}}^\dagger\mathcal O_{\mathrm{irr}}\) 才开始，即对 irrelevant deformation 是二阶的。primary 与 descendant 的态混合仍是一阶，但有限谱隙阻止其在远离 cutoff 时变成强混合。

### 5.3 对谱和态追踪的改进

- 作者在可达能区恢复了 bootstrap 已知的 primary，并把可靠识别推进到约 \(\Delta\lesssim8\)；文中比较集合覆盖到 \(\Delta\simeq8.7\)，最靠近 cutoff 的结果误差明显更大。
- 对近邻的 \(\epsilon'',\epsilon'''\) 和 \(C',C''\) 等 pair，先取两个小-\(|K|^2\) eigenvectors 张成的二维空间，再在其中对角化 \(H\)，使维数随 \(N\) 的轨迹更平滑。
- 由 \(P_z\) 从净化后的 primary 生成 conformal multiplet 后，早期工作中随 \(N\) 出现的 avoided crossings 基本消失，算符身份可连续追踪。
- 新识别了 6 个 primary；其中 3 个是通常标量 bootstrap 不易看见的 parity-odd 态：

| 论文记号 | \(\Delta\) | \(\ell\) | \(\mathbb Z_2\) | parity |
|---|---:|---:|---:|---:|
| \(\sigma'_{\mu_1\mu_2\mu_3}\) | \(7.53(6)\) | 3 | odd | even |
| \(\sigma^-_{\mu_1\mu_2\mu_3\mu_4}\) | \(6.53(5)\) | 4 | odd | odd |
| \(\sigma'_{\mu_1\cdots\mu_5}\) | \(8.37(10)\) | 5 | odd | even |
| \(\sigma'_{\mu_1\cdots\mu_6}\) | \(7.73(5)\) | 6 | odd | even |
| \(T^-_{\mu_1\mu_2}\) | \(7.41(18)\) | 2 | even | odd |
| \(C^-_{\mu_1\cdots\mu_4}\) | \(8.04(2)\) | 4 | even | odd |

### 5.4 OPE 提取的改进

论文把微观密度算符视为 CFT operator expansion，而不是把它们直接等同于单一 CFT 算符：

$$
n_z=a_\sigma(R)\sigma+a_{\partial_0^2\sigma}(R)\partial_0^2\sigma
+a_{\nabla^2\sigma}(R)\nabla^2\sigma+\cdots,
$$

$$
n_x=a_1(R)\mathbf 1+a_\epsilon(R)\epsilon+a_T(R)T^{00}
+a_{\partial_0^2\epsilon}(R)\partial_0^2\epsilon+a_{\nabla^2\epsilon}(R)\nabla^2\epsilon+\cdots.
$$

改进点包括：

1. **用净化后的 primary 态做矩阵元。** Fig. 11 与 Fig. 14 中，原始能量本征态给出的 OPE 随 \(1/N\) 可出现强烈弯折或非单调；小-\(|K|^2\) primary 的结果通常呈清晰、可拟合的趋势。
2. **用归一化球谐矩消去未知 operator normalization。** 例如 \(n_z\) 的矩阵元除以 \(\langle0|\int Y_{00}n_z|\sigma\rangle\)，大-\(N\) 极限直接给出相应 OPE/tensor-structure 系数。
3. **显式处理 \(n_x\) 的 identity 与 \(T^{00}\) 污染。** 对角矩阵元先减 vacuum；\(T^{00}\) 项可作为次领先幂拟合，也可用独立测得的 \(a_T\) 直接扣除。后一做法使 \(\lambda_{\epsilon\sigma\sigma}\) 有小但可见的改善。
4. **纳入曲率项。** 在 \(S^2\times\mathbb R\) 上允许 \(\mathcal R\mathcal O,\mathcal R^2\mathcal O,\ldots\) 修正 Wilson coefficient，并用 \(R=\sqrt N\) 的约定把半径定义的次领先歧义吸收到曲率系数中，使 finite-size ansatz 更完整。
5. **处理 spinning 与 parity-odd tensor structures。** 多个球谐积分通过解析 basis-change matrix 转成标准 CFT tensor structures；parity-odd 结构在 \(j_z=0\) 消失，需使用 \(j_z=1\) sector。
6. **以 Ward identities 作内部校准。** 对含 stress tensor 的三点函数，球谐矩之间的比例通常比单个 tensor coefficient 更稳定；它们既检验态质量，也检验从球谐基到 CFT tensor basis 的变换。
7. **固定 OPE 符号约定。** 数值本征向量可任意 rephase，论文固定一组 eigenstates，并强调只有闭合矩阵元乘积等 rephasing-invariant 组合携带物理符号。

代表性定量结果是：由 \(n_z\) 提取并线性外推的 \(\lambda_{\epsilon\sigma\sigma}\) 与 bootstrap 相差约 \(0.03\%\)。论文还给出大量包含高维、spinning 及 parity-odd primary 的 OPE/球谐矩数据；这些是传统少数标量 correlator bootstrap 较难直接提供的部分。

### 5.5 局限与新的误差主导项

- \(|K|^2\) 只净化**态**，不会自动净化插入的微观算符。高维目标算符仍受 operator mixing 污染。
- \(n_z\to\sigma\) 的效果明显优于 \(n_x\to\epsilon\)，因为 \(n_x\) 含较强的 identity、\(T^{00}\) 与 \(\epsilon\) descendants。
- \(\nabla^{2n}\epsilon\) 在 \(Y_{\ell0}\) 矩中被约 \(\ell^{2n}\) 放大，因此 \(n_x\) 的高-spin OPE 偏差会迅速变差。
- 反复施加 \(P\) 构造高 level descendants 会逐步积累误差。
- near-cutoff 态、almost-primary descendants 和 primary–primary 近简并仍需单独诊断。
- 论文使用 \(N=14,15,16\) 做许多线性 \(1/N\) 外推；这是一种稳健的统一选择，但不等于已经解析了所有 correction exponent。

## 6. arXiv:2609.11675：从求解器和参数扫描侧降本

### 6.1 exact-\(L\) ED：不再在 \(L_z\) block 中携带所有总角动量

常用 FuzzifiED/m-scheme 固定 \(L_z\) 与内部 Cartan charge，再由本征态的 \(\langle L^2\rangle\) 事后赋予 \(L\)。这会产生两个问题：

- 一个固定 \(L_z\) block 同时包含许多 \(L\)，远大于目标低-\(L\) CFT sector。
- 不同 \(L\) 能级近简并时，事后测量 \(L^2\) 可能发生数值歧义。

新工作从一开始就在角动量耦合基中固定 \(L\) 和内部量子数。Ising 模型在 \(\sigma_x\) basis 中映射成两个等 \(s\)、相反 parity 的 shell-model orbit；\(O(2)\) 三 flavor 模型用三个 angular-momentum towers，并固定

$$
Q=n_+-n_-.
$$

两体相互作用通过 Pandya recoupling 化成各 flavor reduced density matrix 的乘积，再由一个 \(6j/9j\) 系数连接。小型 tower-level tensor 只计算一次并复用；Lanczos matvec 时按需生成矩阵元，无需存完整 Hamiltonian。

值得注意的工程细节：

- \(Q=0\) 中的 charge conjugation 不另建对称化 basis，而在 Lanczos 起始向量和每次 matvec 后投影，并把补空间抬高；保留 factorization 的代价约为额外 \(2\times\) 计算。
- 所有 \(6j\) 先用精确有理数计算再转浮点，避免大角动量 Racah alternating sum 的灾难性消去。
- phase convention 不从公式盲信，而与显式 Clebsch–Gordan state 拟合。
- 小尺寸逐能级与 m-scheme/FuzzifiED 对照到约 \(10^{-13}\)，matvec 另以随机向量验证。

定量收益：

- 对 \(O(2)\) 的 \((L=0,Q=0)\) sector，exact-\(L\) block 相对实际使用的 m-scheme block 的缩小因子从 \(N=8\) 的 15 增长到 \(N=16\) 的 124。
- Ising \(N=16\) 时，\((L,\mathbb Z_2)=(0,+)\) 的 block 小约 \(180\times\)，运行时间为 10.9 s 对 78 s；\((2,+)\) block 小约 \(74\times\)，时间为 28 s 对 567 s。
- exact-\(L\) 的建基开销使 FuzzifiED 在 \(N\lesssim13\) 仍可能更快；交叉约在 \(N=14\)。因此 block 缩小比例不能直接等同于 wall-clock 加速比例。

### 6.2 certified greedy RBM：用少量 snapshots 生成连续耦合曲面

fuzzy-sphere Hamiltonian 对 pseudopotentials 和 one-body fields 天然是 affine 的：

$$
H(\boldsymbol\theta)=H_0+\sum_{i=1}^{p}\theta_iH_i.
$$

离线阶段在若干耦合点 \(\boldsymbol\theta_a\) 做完整 ED，得到 snapshots \(|\phi_a\rangle\)，正交化成 \(\Psi\)，并一次性投影

$$
h_i=\Psi^\dagger H_i\Psi,
\qquad
B_{ij}=(H_i\Psi)^\dagger(H_j\Psi).
$$

在线阶段只需求解 \(r\times r\) 的稠密本征问题

$$
\left(h_0+\sum_i\theta_i h_i\right)y=Ey,
$$

其成本为 \(O(r^3)\)，在论文所需 rank 下为微秒量级。因为 affine form 是精确的，结果不是网格插值，而是投影 Hamiltonian 的连续代数函数。

Ritz pair 还带有可在 \(O(r^2)\) 计算的精确残差

$$
\rho^2(\boldsymbol\theta)
=\bigl\|[H(\boldsymbol\theta)-E]\Psi y\bigr\|^2
=y^\dagger B(\boldsymbol\theta)y-E^2.
$$

Hermitian 情形下，\(\rho\) 界定 Ritz value 到真实 spectrum 的距离；若目标能级与其余谱的 gap 为 \(\delta\)，误差可由 \(\rho^2/\delta\) 控制。greedy 算法总在候选集合中选 residual 最大的点作为下一个 snapshot，因此采样会自适应地集中到状态流形最难逼近的位置。

论文补上了几个对实际稳定性很重要的细节：

- 先做谱平移 \(H\to H-\zeta\)，抑制 \(y^\dagger By-E^2\) 中大数相消的 floor。
- snapshot 正交化采用 reorthogonalization，并设置 \(\|\Psi^\dagger\Psi-I\|\) gate；单次 Gram–Schmidt 可能破坏变分上界。
- 使用非 snapshot 点做 exact solve 验证。
- 用 RBM 预测态 warm-start Lanczos，使完整 solve 另加速约 \(1.6\)–\(1.7\times\)。
- 可直接推广到每个 sector 的前 \(k\) 个态；第 \(k\) 个 Ritz value 仍有变分界。

### 6.3 导数和观测量几乎免费

在 reduced space 内，Hellmann–Feynman 给出

$$
\frac{\partial E}{\partial\theta_i}=y^\dagger h_i y,
$$

其 Hessian 由同一次 reduced eigensolve 的其余 Ritz pairs 给出，额外成本仅 \(O(p^2r^2)\)。这使 ground-state-energy criterion 中的

$$
\chi=E_{3/2}/E_0
$$

及其 gradient/Hessian 可连续求出，再用 Newton 法找 stationary point，无需微网格、数值差分或 smoothing convention。

对 order parameter 的二阶矩，只需离线构造

$$
G=(\mathcal O\Psi)^\dagger(\mathcal O\Psi),
\qquad
\langle m^2\rangle=y^\dagger Gy,
$$

即可在整个耦合区域快速求值。

### 6.4 数值上实现了什么

- Ising 二维 \((V_0,h)\) 面上，\(N=16\) 的整张能量曲面由 28 个 snapshots 生成，并复现既有 finite-size-scaling critical line 与 ground-state-energy 分析。
- \(O(2)\) 的局部二维曲面在 \(N=13\) 只用 14 次 exact solves；更宽区域的 critical-line 图在该尺寸使用 54 个 snapshots。相对于每个 \(N\) 上约千次网格 ED，作者概括总搜索成本下降约两个数量级。
- 对 \(O(2)\)、\(V_0=4\)，只用 ground-state energy、完全不输入 CFT 数据，得到 \(D_c=2.7549\)，距 \(N=32\) DMRG 的 \(2.7677\) 约 \(0.46\%\)，而 RBM/ED 尺寸只到 \(N\le14\)。
- 三种 estimator 在 \(V_0\gtrsim2\) 的 critical line 上紧密一致，并首次把该三 flavor \(O(2)\) 模型的临界线从单点扩展到 \(V_0\in[0.7,5.5]\) 的耦合区域。
- Appendix A 使用六个 \((L,Q)\) sectors、\(N=8\ldots12\) 共 395 个 snapshots，重现已发表的 \(O(2)\) critical couplings 到其打印精度；OPE coefficients 在 \(N=12\) 相差约 \(1\)–\(4\times10^{-4}\)。这验证了 RBM 对参数导数型 observables 的可用性。

### 6.5 这篇论文同时暴露了一个重要系统误差

ground-state-energy 的 \(\chi\) ridge 能稳健定位**临界流形横向的位置**，但沿流形选择“最佳 operating point”要不可靠得多：

- 改变 ground-state finite-size fit 的截断阶，\(\chi\) 本身可变化超过 \(100\%\)，stationary point 沿 critical line 移动数个 \(0.1\) 的 \(V_0\)，甚至消失。
- 同一变化下，critical line 的 \(D_c\) 最多只移动约 0.045。
- \(\chi\) 曲率高度各向异性：横向 stiff，沿线 soft；soft correction exponent 在现有尺寸上未收敛。
- 沿 critical line 直接比较 scaling dimensions 时，与 bootstrap 最接近的点不在 \(\chi\) 选出的 stationary point。

因此该方法的正确使用方式是：**把 ground-state criterion 当成廉价、无 CFT 先验的 critical-manifold finder；不要自动把它沿临界线选出的点解释成 finite-size corrections 最小的“最优 Hamiltonian”。** 后一步仍应加入谱、共形生成元或多个 observables 的联合标准。

### 6.6 尚未解决的瓶颈

- RBM 在线阶段很便宜，但 snapshots 仍需完整 ED；若状态流形复杂、跨同一 symmetry sector 的窄 avoided crossing，所需 rank 会增加。
- 论文主要应用 ground state。高能 conformal generator/OPE 需要 multi-state RBM、跨 \(L\to L\pm1\) sector 的 operator matrix elements，以及更严格的态追踪。
- residual certificate 直接认证 Ritz pair 的谱误差；一般 observable 的误差并不自动由同一个数值以同样紧的方式认证。
- 三 flavor \(O(2)\) 的最大可达尺寸仍不足以收敛 soft correction exponent。
- exact-\(L\) solver 的模型映射和 recoupling algebra 需要针对新的内部对称性重新实现，并非对任意 FuzzifiED 模型开箱即用。

作者公开了实现：[FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl)。仓库同时提供 exact-\((L,\mathbb Z_2)\)、exact-\((L,Q)\)、greedy RBM、residual、observable Gram matrix 与对 FuzzifiED 的验证例程。

## 7. 三篇论文的“改进”不能混为一个数字

| 改进类型 | 主要指标 | 最有代表性的结果 | 不能据此声称什么 |
|---|---|---|---|
| 生成元质量（2409.02998） | \(\Lambda\) 矩阵元、\([K,P]\)、Casimir | 低能矩阵元约 sub-percent 到 \(1\%\)，\(\Delta\sim5\) 为数个百分点；得到 \(\sim1.66\sqrt N\) 的经验 CFT cutoff | 不是 ED 加速，也不保证所有 OPE 同样准确 |
| 态净化与 OPE（2602.04958） | \(|K|^2\) 谱隙、跨 \(N\) 平滑性、Ward identity、OPE 外推 | primary/descendant 之间一般有 \(O(1)\) gap；\(\lambda_{\epsilon\sigma\sigma}\) 的一个提取与 bootstrap 约差 \(0.03\%\) | 不是所有 OPE 都达到 \(0.03\%\)；\(n_x\) 和高 spin 明显更差 |
| solver/scan（2609.11675） | block 维数、wall time、snapshot 数、residual | block 小 1–2 个数量级；参数搜索成本约降 \(10^2\)；\(O(2)\) \(D_c\) 与大尺寸 DMRG 差 \(0.46\%\) | block 缩小倍数不等于运行时间倍数；RBM 不消除 finite-size error |

## 8. 三种方法怎样组合成更强的 fuzzy-sphere 工作流

下面分成“论文已经实现”与“可合理推导、但尚未由三篇论文联合演示”的部分。

### 8.1 已实现、可直接采用的原则

1. **Hamiltonian tuning 与 generator tuning 分开。** 前者消 primary deformation，后者消在谱中不可见的 descendant contamination。
2. **先建立 symmetry-resolved sector，再做低能求解。** 能直接固定 \(L\) 时，不要把所有 \(L\) 混在一个 \(L_z\) block 中。
3. **参数扫描使用 affine decomposition。** 保存 \(H_i\) 与 snapshots，不要在每个耦合点重新装配并完整求解。
4. **primary identification 使用 \(|K|^2\) 子空间，而不是只看整数能级差。** 同时显式标注 almost-primary shortening descendants。
5. **先净化态，再净化插入算符。** 二者是两个独立误差源，不能只做其中一个。
6. **critical line 与沿线 optimal point 使用不同诊断。** 前者可由 ground-state criteria；后者至少加入 spectrum、commutator、Ward identity 或 OPE stability。

### 8.2 一个可组合的算法蓝图（属于本文综合建议）

1. 把模型写成 \(H(\boldsymbol\theta)=H_0+\sum_i\theta_iH_i\)，并按 exact \(L\) 与内部 symmetry sector 建基。
2. 用 certified RBM 在多维耦合空间寻找 critical manifold；用多个 \(N\) 的 ground-state energy 与 order parameter 交叉验证。
3. 沿临界流形选少量候选 operating points，进行 multi-state exact-L/RBM 求解，覆盖 \(L\to L\pm1\) 和所需内部 irreps。
4. 在每个候选点构造 \(\Lambda_A=2\int\hat x_A\mathcal H\)，但令其耦合与 Hamiltonian 的耦合独立；用低能 Ward/conformal matrix elements 解出 generator-improvement coefficients。
5. 由 \(K\) 构造 \(|K|^2\)，在小本征值空间内重对角化 \(H\)，并用 \([K,P]\) 和 Casimir 给出每个态的 reliability score。
6. 用净化后的 primary states 评价一组微观局域算符 \(O_a\) 的矩阵元；以多算符线性组合消掉 leading unwanted CFT operators，而不是只依赖 \(n_z\) 或 \(n_x\) 单一 proxy。
7. 用 Ward identities、不同球谐矩、不同 \(N\) window 与不同 operator basis 做交叉外推；把 state error、operator contamination、finite-size ansatz error 分项报告。

这个组合的预期收益是把 RBM 的“少量精确解”同时用于三件事：临界面扫描、generator tuning 和 OPE operator matching。但应注意：三篇论文**没有**联合演示这一完整 pipeline；特别是高能 multi-state RBM 与跨 sector 共形生成元矩阵元仍需实现和验证。

## 9. 对 \(O(5)\) vector-model fuzzy sphere 的直接启示

### 9.1 最值得优先移植的部分

1. **RBM 优先级很高。** \(O(5)\) 模型往往有更多可调 pseudopotential、anisotropy 或 symmetry-breaking couplings，多维扫描比 Ising/\(O(2)\) 更昂贵；affine RBM 的收益通常随参数维数增加而更显著。
2. **exact-\(L\) 应与内部 \(O(5)\) symmetry reduction 联合设计。** 第三篇只实现了 \(\mathbb Z_2\) 与 \(O(2)\) charge；\(O(5)\) 需要选择 Cartan-charge block、完整 \(O(5)\) irrep，或二者的分层方案。目标应是让 CFT spin \(L\) 与内部 irrep 都成为可靠标签。
3. **生成元方法本身是通用的。** 只要目标是 unitary 3d CFT，\(\Lambda=P+K\)、\(|K|^2\) 与 conformal Casimir 的 representation-theory 逻辑不依赖 Ising。
4. **\(O(5)\) vector 也可能接近 free-scalar shortening。** 若基本 vector \(\phi_i\) 的维数接近 \(1/2\)，\(\partial^2\phi_i\) 会有很小的

   $$
   |K|^2=2(2\Delta_\phi-1),
   $$

   因而必须像 Ising 的 \(\partial^2\sigma\) 一样显式标成 almost-primary descendant，不能用统一阈值盲选。
5. **内部 conserved currents 需要单列。** \(O(5)\) 有非平凡的 spin-1 conserved current multiplet；其 conservation shortening 与相应 null descendants 会影响小-\(|K|^2\) 谱的解释，也可反过来成为生成元和 Ward identity 的高精度校准条件。
6. **OPE 插入算符应从一开始采用多算符 matching。** 为 vector、singlet、traceless-symmetric、antisymmetric 等 \(O(5)\) channel 分别建立微观 operator basis，解一个低能 overlap/Ward-identity matching 问题，主动消掉 identity、stress tensor 和低阶 descendants。

### 9.2 建议的实现顺序

| 阶段 | 目标 | 最小验收标准 |
|---|---|---|
| A. symmetry/backend | exact-\(L\) 或可靠的 \(L\)-projected solver | 小 \(N\) 与现有 FuzzifiED 谱逐能级一致；量子数无近简并歧义 |
| B. critical manifold | certified RBM 扫描 | snapshot 外 exact points 通过；critical line 对 fit order 稳健 |
| C. generator | 独立调优 \(\Lambda=P+K\) | 低能指定 matrix elements 与 \([K,P]\) 通过；给出 cutoff 随 \(N\) 的标度 |
| D. primary projector | 小-\(|K|^2\) 子空间 + \(H\) 重对角化 | 已知 low primaries 恢复；almost-primary descendants 被正确标记；跨 \(N\) 轨迹平滑 |
| E. OPE/operator matching | 多微观算符线性组合 | Ward identities、不同球谐矩与不同 \(N\) window 一致；高-spin 污染有单独诊断 |

如果资源有限，建议优先顺序是 **B → C → D → E**；exact-\(L\) 是否先做取决于当前 block 的实际瓶颈和内部 \(O(5)\) recoupling 的实现成本。对于 \(N\lesssim13\) 的试验，第三篇已经提醒：exact-\(L\) 的建基成本可能抵消 block 变小的收益，因此应先做小型 benchmark，而不是仅根据 Hilbert-space dimension 决策。

## 10. 最终评价

这三篇论文共同推动 fuzzy sphere 从“在少数参数点上看起来像 CFT 的 ED 谱”向更完整的数值框架演进：

- **对称性层面**：显式构造近似 conformal algebra，并用代数残差界定可相信的能区。
- **状态层面**：利用 \(|K|^2\) 的 representation-theoretic 谱隙，把 primary extraction 变成有物理保护的子空间问题。
- **观测量层面**：将 OPE 提取拆成 state purification 与 operator improvement，并以 Ward identities 和球谐结构检查。
- **计算层面**：用 exact-\(L\) 降低 block，用 certified RBM 把离散网格 ED 变成连续、可求导、有残差证书的 surrogate。

其中最应避免的误读有三个：

1. generator tuning 不是普通 critical tuning 的同义词；descendant 污染只有前者能看见。
2. 小 \(|K|^2\) 不等于无条件 primary；shortening descendants 与近 cutoff 失真必须排除。
3. RBM 消除的是重复求解成本，不是 finite-size corrections；临界线定位稳健，也不意味着沿线最佳点已被可靠确定。

## 参考来源

1. G. Fardelli, A. L. Fitzpatrick, E. Katz, [Constructing the Infrared Conformal Generators on the Fuzzy Sphere, arXiv:2409.02998v2](https://arxiv.org/abs/2409.02998). 重点：Secs. 3–5；Eqs. (3.12)–(3.13), (4.11)–(4.15), (5.1)–(5.6)；Figs. 6–13；Appendices B, D, E。
2. G. Fardelli, A. L. Fitzpatrick, E. Katz, [Improving 3d Ising OPE Coefficients with Fuzzy Sphere Conformal Generators, arXiv:2602.04958v1](https://arxiv.org/abs/2602.04958). 重点：Secs. 2.2–4, 6；Eqs. (2.15)–(2.24), (3.1)–(3.6), (4.1)–(4.14)；Figs. 2–16；Appendices A, C–E。
3. V. V. Baran, [Certified reduced-basis emulation of conformal field theories on the fuzzy sphere, arXiv:2609.11675v1](https://arxiv.org/abs/2609.11675). 重点：Secs. II–V；Eqs. (7)–(19)；Figs. 1–7；Appendix A。
4. 作者代码：[FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl)，exact-\(L\) ED、certified RBM 与 FuzzifiED 交叉验证实现。

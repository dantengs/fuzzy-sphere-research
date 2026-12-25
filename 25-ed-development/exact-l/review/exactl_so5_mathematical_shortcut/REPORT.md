# Exact-L 的数学结构，以及进一步固定 SO(5) 表示的可行捷径

研究日期：2026-09-22。范围：源码静态核查、原始文献与官方文档核查、轻量维数算术；未修改实现、未提交作业、未运行谱或性能测试。

## 结论先行

现有 Exact-L 的效率来自三个条件同时成立：**flavour 分段在轨道 SU(2) 下封闭；每个分段已经是处理好 Pauli 原理的正交楔幂空间；SU(2) 的二体张量积分解无 outer multiplicity，CG 变换是酉变换。** 因而耦合路径直接给出独立正交坐标，算符按少数张量通道分解后以小矩阵左右乘法作用。这不是“群论把所有正交化消掉”：分段最高权仍用 SVD，parent 重数上的矩阵仍可能稠密。

SO(5) 不保持原来的 flavour 分段。更强地说，单粒子空间 `V_j ⊗ 4` 是 `SU(2)_orb × Spin(5)_int` 的不可约直积表示，**不存在非平凡的单粒子模式直和分段同时在这两个群下封闭**。这排除了“保留现有分段、再原样套一层 SO(5) CG”的直接推广，却不排除新的独立正交基、CFP 或对偶群方案。

最值得进一步判别的解析路线是 **Sp(4)–Sp(2N) 对偶／Schur–Weyl 分解，先消除内部 R 和 Pauli 冗余，再在对偶空间中做物理 SU(2) 分支**。对 singlet，固定粒子层有特别明确的无重数 U(N) 分解；它比无标签的 invariant-pair candidates 提供更多结构。但 U(N)→物理 SU(2) 的重复 L、跨 Young 形的 pair 矩阵元，以及保持正交性且不储存大变换的算法仍未解决。现成 SO(5) CG 工具没有替我们完成这些步骤。

不能据此承诺加速。N8、singlet、L=2 的一个静态反例是：独立维数 1937，而 target-L 全 pair-RME 密集块估算为 649.366 MiB，完整 1937² 实矩阵仅 28.625 MiB。即使加入下文推导的 U(N) Young 选择定则，这种全 pair 因子存法仍约 524.823 MiB。**“单 R”“不存 H”“有小群 CG”均不自动意味着端到端更省。** 这些是维数型 payload 估算，不是已分配内存或 RSS。

## 1. 约定、重数与研究证据

令 `N=2j+1` 为轨道数，`n` 为物理粒子数；项目半填充为 `n=2N`。全文写普通角动量 `j,J,L`；beta 源码多数函数参数实际为两倍角动量。gamma 的 D/E 键用普通整数角动量。

内部单粒子 `4` 是 Spin(5) 的 spinor，也就是紧辛群 USp(4) 的 defining representation。这里沿项目写 `Sp(4)`，数字指 defining representation 的复维数；有的文献把同一群写成 `Sp(2)`，不得混用。偶数 n 才全部降为 SO(5) 的张量表示；奇数粒子 CFP parent 必须容许 Spin(5) spinor。

外部行长 `R=(r1,r2)` 与内部 C2 正交最高权 `(a,b)` 的关系为

\[
 (a,b)=(r_1+r_2,r_1-r_2),\qquad
 (r_1,r_2)=((a+b)/2,(a-b)/2).
\]

| 表示 | SO(5) 行长 | Sp(4) 正交权 | Sp(4) Dynkin 标签 `(a−b,b)` | 维数 |
|---|---:|---:|---:|---:|
| S | (0,0) | (0,0) | (0,0) | 1 |
| spinor | (1/2,1/2) | (1,0) | (1,0) | 4 |
| V | (1,0) | (1,1) | (0,1) | 5 |
| A | (1,1) | (2,0) | (2,0) | 10 |

\[
 \dim(a,b)=\frac{(a-b+1)(b+1)(a+b+3)(a+2)}6.
\]

必须区分四种计数：

1. **物理 multiplet multiplicity**：`H_n=⊕_(L,R) M_(n,L,R)⊗V_L⊗V_R` 中 `dim M`，即最终矩阵阶数；1937 属于此类。
2. **leaf parent multiplicity**：单 flavour `∧^n V_j` 中某 J 出现次数。
3. **outer multiplicity**：`dim Hom_G(V_R,V_A⊗V_B)`，是同一对 irrep 耦合为 R 的不同 intertwiner；SO(5) 一般不为 1。
4. **branching/weight multiplicity**：限制到子群时某子表示重复次数／单 irrep 内某 Cartan 权重复次数。SO(5)→SO(4) 的标准分支无重数，不等于完整多体空间无重数。

标签映射可对照 [Caprio–Sviratcheva–McCoy，Table II](https://arxiv.org/html/1006.2875v1)。本报告的 R 不是该文以 `(R,S)=((r1+r2)/2,(r1−r2)/2)` 表示的标签。

主要源码锚点如下。后文的数学分析均以重新读取的这些文件为据。

| 事实 | 源码锚点 |
|---|---|
| leaf Fock、SVD 最高权、Wigner–Eckart | tower.jl:58（原路径 `tower.jl:58`） |
| 四 flavour 路径、cluster RME | channels.jl:21（原路径 `channels.jl:21`） |
| 两倍角动量、CG/6j/9j | angular_momentum.jl:1（原路径 `angular_momentum.jl:1`） |
| block grouping 与因子表 | blocks.jl:99（原路径 `blocks.jl:99`） |
| Hv 的实际左右乘 | action.jl:56（原路径 `action.jl:56`） |
| 内部 flavour 算符与 Casimir | observables.jl:149（原路径 `observables.jl:149`） |
| 局部 SO(4) kernel | basis.jl:43（原路径 `basis.jl:43`） |
| gamma 独立坐标选择 | singlet_coordinates.jl:117（原路径 `singlet_coordinates.jl:117`） |
| gamma 单 R factor-Hv | reduced_action.jl:36（原路径 `reduced_action.jl:36`） |

注意：`packages/FuzzySphereCore/src/reduced.jl` 是 reduced-basis/snapshot 功能，并非这里要找的 many-body 群论重数基。beta 的 Wigner 核心在独立的 `angular_momentum.jl`。

## 2. 从源码还原 Exact-L 为什么成立

### 2.1 leaf 已经是费米子空间；CG 从这里开始

单 flavour 的 n_f 粒子空间为

\[
 \mathcal F_f(n_f)=\wedge^{n_f}V_j
 =\bigoplus_{J_f}\mathbb C^{d_{n_f,J_f}}\otimes V_{J_f}.
\]

若 `b(n_f,M)` 为固定磁量子数的 bitstring 数，则

\[
 d_{n_f,J}=b(n_f,J)-b(n_f,J+1)
 =\dim\ker\{L_+:\mathcal F_f(n_f,M=J)\to\mathcal F_f(n_f,M=J+1)\}.
\]

这里物理 M 加 1 对应源码整数 M 加 2。`blocks` 枚举占据 bitstring；`highest_weights` 对 raising matrix 求 `robust_nullspace`，其 `svd(...;full=true)` 的右零向量作为正交 leaf parent。`multiplets` 返回这些列的数量。因而所谓 parent 并不是粒子可区分的裸 coupling path，也不是每个 J 只有一个态。即使 SU(2) 两 irrep 的乘积无重数，单 flavour 的楔幂中仍可有许多 α。

固定 flavour occupations 有精确的 graded tensor-product 同构

\[
 \wedge^n(V_j\otimes\mathbb C^4)
 \cong\bigoplus_{n_1+n_3+n_2+n_4=n}
 \wedge^{n_1}V_j\widehat\otimes\wedge^{n_3}V_j
 \widehat\otimes\wedge^{n_2}V_j\widehat\otimes\wedge^{n_4}V_j.
\]

随后选择树 `((1,3)J13,(2,4)J24)L`，其态为

\[
 |\mathcal c;LM,\boldsymbol\alpha\rangle
 =\sum_{M_1M_3M_2M_4}
 C^{J_{13}M_{13}}_{J_1M_1,J_3M_3}
 C^{J_{24}M_{24}}_{J_2M_2,J_4M_4}
 C^{LM}_{J_{13}M_{13},J_{24}M_{24}}
 \bigwidehat\otimes_f|n_f,J_fM_f,\alpha_f\rangle.
\]

`four_channels` 还要求 `n=2N`、`n1−n3=q1`、`n2−n4=q2`；每个路径的坐标数是 `m1*m3*m2*m4`。正交性由不同 occupation 的正交直和、leaf 正交、每个节点 CG 正交恒等式逐层保证。**无需先展开所有全局态，再对全局候选做 Gram 或 QR。** 概念上的全局嵌入 W 当然存在，但其列不需要显式保存。

### 2.2 反对称性不是事后由 SO(3) 投影产生

`apply_ops` 用被操作轨道之前的占据数计算 CAR 符号；leaf bitstring 已经是 Slater 基。不同 flavour 虽可分段，仍是同一套反对易模式：`cluster_pair_create` 的 `phase(i.na)` 是跨 leaf 的 graded 符号；`leaf_product_global` 在把 `(1,3,2,4)` 次序转换为全局模式次序时计算 inversion parity。这些符号保证“不同 flavour 的粒子可分段计算”不等于“把它们当作可区分粒子忽略交换”。

### 2.3 源码的约化矩阵元约定

beta 的 `stretched` 乘 `sqrt(Jout+1)/CG`，所以实际采用

\[
 \langle J_oM_o,\alpha_o|T^{(k)}_q|J_iM_i,\alpha_i\rangle
 =\frac{C^{J_oM_o}_{J_iM_i,kq}}{\sqrt{2J_o+1}}
 \langle J_o\alpha_o\Vert T^{(k)}\Vert J_i\alpha_i\rangle.
 \tag{1}
\]

源码 `Jout` 是两倍值，故 `sqrt(Jout+1)` 正好对应式(1)。gamma 则采用 `matrix element = CG × E` 或 `CG × D`，**不含分母**；同一物理矩阵元的 `R_beta=√(2Jout+1)R_gamma`。官方 SO(3)lver 文档也写 CG-only 约定。三者不可直接混插。

beta density leaf 定义是

\[
 T^{(k)}_q=\sum_{m_1m_2}
 (-1)^{j+m_2}C^{kq}_{jm_1,j(-m_2)}
 c^\dagger_{m_1}c_{m_2}.
\]

gamma `orbital_tensor` 用 `(-1)^(j−m2)`；二者整体相差 `(-1)^(2j)`，在偶 N 时为负号。density×density 可抵消该整体符号，单算符/RME 对接则必须转换。gamma 的 k=0 约定给 `E_00=n/√N`；beta 不能不检查相位就直接套这个测试。

### 2.4 9j 与 6j 分别做什么

在式(1)的约定下，两个分段张量的耦合满足

\[
 \langle(J_{ao}J_{bo})J_o\Vert[A^{k_a}\otimes B^{k_b}]^k
 \Vert(J_{ai}J_{bi})J_i\rangle
 =\sqrt{(2J_i+1)(2J_o+1)(2k+1)}
 \begin{Bmatrix}J_{ai}&J_{bi}&J_i\\k_a&k_b&k\\J_{ao}&J_{bo}&J_o\end{Bmatrix}
 R_A\otimes R_B,
 \tag{2}
\]

另乘必要的 graded 符号。inactive leaf 的 rank-0 identity RME 是 `√(2Jb+1) I`，正是 `cluster_density` 比 pair-create 多出的平方根。`cluster_pair_create` 把两个 creation RME 与 9j 和 `(-1)^na` 组合；`cluster_pair_scalar` 在低一对粒子的 cluster multiplets 上插入完备性。

跨两 cluster 的 scalar contraction 用

\[
 \langle(J_{1o}J_{2o})LM|T_1^k\!\cdot T_2^k|(J_{1i}J_{2i})LM\rangle
 =(-1)^{J_{1i}+J_{2o}+L}
 \begin{Bmatrix}J_{1o}&J_{2o}&L\\J_{2i}&J_{1i}&k\end{Bmatrix}R_1\otimes R_2,
 \tag{3}
\]

与 `scalar_coef` 一致。`ninej` 本身通过三个 6j 的有限求和实现。另一个“重耦合”是 pair-channel interaction 改写成 density channels 的 Pandya 变换；本源码 `pandya_coefficients` 实际构造 N⁴ orbital coefficient arrays 做 Frobenius 投影并检查重构残差，并非所有地方都已经用闭式 6j 省去 N⁴ 缓冲。

### 2.5 真正运行的 Hv 是何种因子结构

`CoupledGroup` 把固定 `(n1,n3,n2,n4,J13,J24)` 下所有 leaf-J/α 坐标重排成 `X_g`，行是 cluster24 multiplicity，列是 cluster13 multiplicity。每个 `BlockTask` 保存系数、`R13`、`R24`；实际运算为

\[
 Y_{g_o}\mathrel{+}=c_t\,R_{24,t}X_{g_i}R_{13,t}^{\mathsf T}.
 \tag{4}
\]

即 `vec(Y)+=c_t (R13⊗R24)vec(X)`，没有形成这个 Kronecker 大块。local pair scalar 是 `P13⊗I` 或 `I⊗P24`；density 是两 rank-k 张量的 scalar product；pair transfer 含 forward 和转置 reverse。后续有限离散对称性用 `OrbitIsometry` 的小 orbit q 块 lift/restrict，也不是全局 full×compact W。

这避免的是全局 magnetic-index expansion、全局 candidate 正交化以及显式 Kronecker H。没有避免的成本包括 leaf SVD 与 RME、cluster 稠密 RME 和 identity、transition/cache 构造、N⁴ Pandya 临时量、路径数、gather/scatter、输出 workspace、有限 orbit 内的正交化以及 Krylov 向量。其优势取决于“因子维数＋通道数＋复用”而非仅最终维数。

## 3. SO(5) 为什么不能在旧树上直接再耦合

内部生成元为 `Q_A=Σ_m c†_(mα)(t_A)_(αβ)c_(mβ)`。非对角项改变 flavour occupation：一般 `Q_A` 把 `F_f(n_f)` 送到其他 flavour sectors，也会跨 `(1,3)` 与 `(2,4)` 两 cluster。整个 Fock 空间是 Spin(5) 模块，单 flavour leaf 以及单 cluster 却不是。

抽象地，若想像现有 Exact-L 那样从 `V=V_A⊕V_B` 构造 `F(V_A)⊗F(V_B)`，两群的生成元都必须保持每个 V_A/B。但 `V_j⊗4` 在直积群下不可约，由 Schur 理论无这样的非零真不变子空间。因此换个单粒子 unitary basis 也不能创造“同时完整 SO(3)、完整 Spin(5) 且非平凡”的模式分段。这一陈述只约束**模式直和分段**；没有声称多体空间不能再因子化，或任何 exact joint basis 都不可能。

### SO(4)=SU(2)×SU(2) 是有用子结构，但不能替代 SO(5)

`4↓Spin(4)=(2,1)⊕(1,2)`。标准嵌入可由两对 flavour 实现，故 local SO(4) singlet 可在两 cluster 分别取 SU(2) spin 0。`local_kernels` 正是在 `na=nb` 的零权空间求 raising operator 的核。它保留式(4)的因子结构，代价是每个 cluster 的局部 SVD/Q。

但 `5↓Spin(4)=(2,2)⊕(1,1)`，所以 vector 内也有 SO(4) singlet；SO(5) singlet与vector仅凭两局部 SU(2) spin 0 分不开。更一般地，SO(5)→SO(4) 无重数分支满足

\[
 r_1\ge p\ge r_2\ge |q|,\qquad
 (X,Y)=((p+q)/2,(p-q)/2).
\]

取 `(X,Y)=(0,0)` 只要求 `r2=0`；全部 `(r,0)` spherical irreps 都可贡献。离散 C/X 再筛选可能去掉部分，却没有普遍保证剩下唯一 R。补全 SO(5) 的四个生成元在 SO(4) 下是 `(1/2,1/2)` bitensor，连接不同 cluster 数据；其在现有 multiplicity 空间的 reduced action 正是尚未解决的部分。

Caprio 等给出的 SO(5)→SO(4) isoscalar factors 可通过已知 generator RME 与两套 SU(2) 6j 建线性 intertwining 方程求解。他们解决的是已知两个 SO(5) 模块的 CG；不能把现有并非 SO(5) 模块的两个 flavour cluster 直接当作输入。该文包含的 `SO(5)⊃SO(3)_physical` 是核结构模型内部子群，**不是本模型与内部 SO(5) 对易的轨道 SO(3)**。[原文 §III](https://arxiv.org/html/1006.2875v1)

## 4. 最有希望的解析路线：对偶群选 R，Young 标签消除 pair 冗余

以下是把标准对偶结构应用到本模型的推导；不是现成可执行 N8/N10 后端。

### 4.1 实际对易代数与可以直接使用的 CAR 公式

取实辛形式 `J^T=−J, J J^T=I_4`，定义

\[
 E_{ij}=\sum_\alpha c^\dagger_{i\alpha}c_{j\alpha},\qquad
 K_{ij}=E_{ij}-2\delta_{ij},\qquad
 P^\dagger_{ij}=\sum_{\alpha\beta}J_{\alpha\beta}c^\dagger_{i\alpha}c^\dagger_{j\beta}
 =P^\dagger_{ji}.
\]

`K, P†, P` 与内部 Sp(4) 对易，组成 `sp(2N)`：

\[
 [K_{ij},K_{kl}]=\delta_{jk}K_{il}-\delta_{il}K_{kj},\qquad
 [K_{ij},P^\dagger_{kl}]=\delta_{jk}P^\dagger_{il}+\delta_{jl}P^\dagger_{ki},
\]
\[
 [P_{ij},P^\dagger_{kl}]=-
 (\delta_{ik}K_{lj}+\delta_{il}K_{kj}+\delta_{jk}K_{li}+\delta_{jl}K_{ki}),
 \qquad [P^\dagger,P^\dagger]=0.
 \tag{5}
\]

例如同一 orbital 有 `[P_ii,P†_ii]=8−4E_ii`，检验了平移量与归一化。对 Frobenius-normalized 对称矩阵 S 定义

\[
 p^\dagger(S)=\frac1{\sqrt8}\sum_{ij}S_{ij}P^\dagger_{ij},\quad
 \rho(A)=\sum_{ij}A_{ij}E_{ij}.
\]
\[
 [p(S),p^\dagger(T)]=\operatorname{tr}(S^\dagger T)
 -\tfrac12\rho(TS^\dagger),\qquad
 [\rho(A),p^\dagger(S)]=p^\dagger(AS+SA^{\mathsf T}).
 \tag{6}
\]

这两式可直接由 CAR 推导，也与 gamma 的 `commcoeff`、`transfercoeff` 匹配。pair 的对称 orbital tensor 只允许 `ell≡2j (mod 2)`，即源码 `ell=(N−1)%2:2:N−1`。**不是所有 L 的 pair 都独立玻色子**；式(6)的密度项正是 Pauli relations 的来源。

Howe–Helmers 对偶把整个 Fock 空间无重数地配对为 `Sp(4) × Sp(2N)` irreps；需要注意此处我们把“内部4维”放在第一个对偶伙伴，orbital label 是 N 种 species。不能误拿“轨道辛群＋内部准自旋”的另一种排列套用。[Neergård，Theorem 1 与 §III.2](https://arxiv.org/html/2005.13843v4)

具体对应为

\[
 \mathcal F=\bigoplus_{0\le b\le a\le N}
 V^{Sp(4)}_{(a,b)}\otimes V^{Sp(2N)}_{\mu(a,b)},\qquad
 \mu=(2^{N-a},1^{a-b},0^b).
 \tag{7}
\]

这是两个 Young 图填满 `2×N` 矩形的规则写成行长后的结果。固定 n 不是选另一个内部 R，而是选对偶 Cartan 的 `Σ_iK_ii=n−2N` weight slice。S/V/A 对偶最高权分别为 `(2^N)`、`(2^(N−1),0)`、`(2^(N−2),1,1)`，最小粒子数为 `a+b`。本轮以 Weyl 维数公式作低阶算术核对：N=1,2,3,4 的式(7)总维数分别 16、256、4096、65536，与 `16^N` 一致；这只检查标签映射，不是矩阵元测试。

在这个观点中 gamma 的 primitive seed＋不变 pair 是对偶 irrep 的一种生成方式。其大量 pair words 线性相关，是同一有限维 irrep 的 relations；“已固定 R”不意味着“每条生成路径独立”。

式(7)也不是建议把整个 Sp(2N) irrep 装入内存：它同时包含许多 n、M、L，完整载体可能远大于最终目标。可行后端必须按目标 particle/weight slice 或可达递推边界生成数据。V/A 的最低粒子 seed 也不是一个向量，而是完整的 orbital `Sym² V_j`／`∧² V_j` 模块；漏掉其中允许的 L 会破坏完备性。

### 4.2 singlet 固定粒子层有更直接、无重数的 U(N) 标签

由费米子 Schur–Weyl 分解

\[
 \wedge^n(\mathbb C^N\otimes\mathbb C^4)
 =\bigoplus_{\lambda\vdash n,\;\ell(\lambda)\le N,\;\lambda_1\le4}
 S_\lambda(\mathbb C^N)\otimes S_{\lambda^{\mathsf T}}(\mathbb C^4).
 \tag{8}
\]

内部 GL(4) irrep 含 Sp(4) singlet 的条件是其 Young 图列高为偶数，且 singlet 一次出现；因此 orbital λ 的行长全为偶数。设 n=2p，即得到

\[
 \mathcal M_{2p,S}\cong
 \bigoplus_{a=\max(0,p-N)}^{\lfloor p/2\rfloor}
 S_{(4^a,2^{p-2a})}(\mathbb C^N).
 \tag{9}
\]

这里 `M_(2p,S)` 包含全部轨道 L。式(9)与项目 character audit 所使用的 Schur shapes 一致，但**计数正确不等于当前 pair-coordinate 实现已经利用了这些标签**。式(8)的 antisymmetry 由相共轭的 symmetric-group Young sectors 配对内建；不是生成 bosonic pair Fock space 后再假设没有 Pauli relations。

这条路线最具体的好处是：

* U(N) 的 normalized GT basis 是正交独立基，按 interlacing pattern 编号；无需对 pair words 求巨大 Gram。
* `E_ij` 是 U(N) 生成元，严格保持 λ；因此任何 total-density 乘积在 λ 间不耦合。
* `p†` 是 U(N) 的 `[2]` tensor；Pieri 规则要求 λ/ν 是 horizontal 2-strip。singlet 形只可能 `(4^a,2^b)→(4^a,2^(b+1))` 或 `(4^(a+1),2^(b−1))`。因此固定 n 层 `p†p` 仅连接相同或相邻 a，而非任意 λ。

N8、n=16、L=2 本轮按 Schur principal specialization 复算：

| orbital λ | L=2 multiplicity |
|---|---:|
| `[2^8]` | 0 |
| `[4,2^6]` | 9 |
| `[4²,2⁴]` | 271 |
| `[4³,2²]` | 1234 |
| `[4⁴]` | 423 |
| 合计 | 1937 |

复算公式为 `s_λ(1,q,…,q^(N−1))=q^b(λ)∏_(i,j)∈λ(1−q^(N+j−i))/(1−q^hij)`，系数在中心 `p(N−1)` 两侧给磁权计数，`d_λL=[q^(p(N−1)+L)]s−[q^(p(N−1)+L+1)]s`。这是轻量字符计算，未建立上述基或作用算符。

### 4.3 剩下的难点精确在哪里

U(N) 的标准 GT 链按 orbital subset 增长；本模型物理 SU(2) 却把 N 个 orbital 混合为一个 spin j：

\[
 L_z=\sum_{m=-j}^j mE_{mm},\qquad
 L_+=\sum_{m=-j}^{j-1}\sqrt{(j-m)(j+m+1)}E_{m+1,m}.
 \tag{10}
\]

GT 的 U(k) 嵌入不是式(10)的物理 SU(2) 链。故 GT labels 天然独立正交，但不天然 exact L；在每个 λ 中仍须解决 `U(N)↓SU(2)_j` 的 α 重数与分支矩阵。直接对各 λ 的 `L+` 求核可以得到它，却可能重造一个很大的 W。如果目标是不存全局 W，必须提供递推/稀疏 branching intertwiners，不能只把这一步改名为“群论系数”。

最小可实现的数据接口应是

\[
 d_{\lambda L};\quad
 \mathcal E^{\lambda}_{L_o\alpha_o,L_i\alpha_i;k};\quad
 \mathcal D^{\lambda\nu}_{L_o\alpha_o,L_i\alpha_i;\ell},
 \tag{11}
\]

其中 D 还含 `Sp(2N)↓U(N)` 的跨形 generator reduced amplitudes；单靠 U(N) CG 的形状选择规则不能给出这些物理振幅。式(5)(6)、最低粒子 seed、Hermitian conjugation 与数算符可作为递推约束。之后 Hv 可继续用 E/E 或 D/D† 分块乘法接原 ARPACK，无需装配 H；但式(11)是否稀疏、是否比当前 cluster 因子更小，尚无保证。

已有标准 U(N) GT generator 作用与范数可见 [Molev review §2，式(2.5)–(2.7)、Proposition 2.4](https://arxiv.org/pdf/math/0211289)。**不要把其正交性自动推广到 symplectic GT-Molev basis。** 同一 review 引言明确说后者 weight basis 缺乏标准内积下的正交性；1998 原文 Remark 6.3 仍把正交构造归结为额外的 Yangian multiplicity-space 问题。[Molev 原文](https://arxiv.org/pdf/math/9804127) 这否定的是“读到 GT 就已得到正交坐标”的推断，不是宣称直到今天不存在任何其他正交构造。

一般 R 的式(8)还需把 `S_(λᵀ)(C⁴)` 限制到 Sp(4) 并保留分支 multiplicity κ。不能把 singlet 的式(9)直接推广为所有 R 都无重数；本轮未建立一般 R 的完整 branching oracle。Sp(4) 对偶式(7)消除的是整个 Fock 表示的 dual-pair 重数，随后固定 n、L 的重复态仍然存在。

## 5. 其他路线的实质比较

### 5.1 按 orbital 分段：确实可以得到天然 Spin(5) 正交树

每个 orbital 的 16 维 Fock 空间在内部群下分解为

\[
 \wedge^0 4=1,\quad\wedge^1 4=4,\quad
 \wedge^2 4=1\oplus5,\quad\wedge^3 4=4,\quad\wedge^4 4=1.
\]

这里 n=0,2,4 的三个 singlet 是带不同局部 charge 的不同态。先将这 16 维空间用一次局部 unitary 分解，随后按 Spin(5) CG 加 orbital，完整路径含局部 n、R、中间 R 及 outer index ρ；这确实给 exact R 的正交独立坐标。局部 CAR 由 Fock 表示处理，跨 orbital 用 parity string。例如

\[
 c_{i\alpha}=\left(\prod_{k<i}(-1)^{\hat n_k}\right)\otimes c^{\mathrm{loc}}_{i\alpha}.
\]

问题是 orbital 不构成物理 SU(2) 子模块；L± 包含 orbital 间 hopping，partial orbital blocks 没有可直接 CG 的 J。该方案可 exact R＋固定 M，进一步 exact L 仍需要分支/投影。它是不同的代价交换，而不是兼得旧 Exact-L 与新 exact R 的免费方案。

非阿贝尔 MPO/QSpace 可把局部算符写为 reduced tensors × CG tensors，并递推 block operator：

\[
 B^{(p)}_{a,b}=\sum_{a',b',\eta}
 U_p^\dagger\,[B^{(p-1)}_{a',b'}\widehat\otimes o^{(p)}_\eta],U_p\;
 W^{(p)}_{(a',b'),(a,b);\eta}.
 \tag{12}
\]

U_p 是 charge/irrep/outer-path 的局部 CG intertwiner，W 为 MPO bond coefficients。式(12)有可执行的张量递推意义；但不截断时 bond multiplicities 可指数增长，fuzzy-sphere 的两体 orbital interaction 也不是天然短程。截断 MPS/DMRG 另需误差收敛，不能与完整 ED 判据混同。

### 5.2 逐粒子联合 SO(3)×Spin(5) 耦合：Pauli 是不能跳过的步骤

可先在可区分粒子张量空间中用直积 CG：

\[
 [(L_{n-1},R_{n-1})\otimes(j,4)]_{L,R;\rho}.
\]

这些路径在未反对称化的张量空间中是正交的，但多数不属于 `∧^n(V_j⊗4)`。如果前 n−1 粒子已经反对称，则完整 antisymmetrizer 在该 parent space 上的压缩为

\[
 A_n=A_{n-1}\frac{1-\sum_{i=1}^{n-1}(i\;n)}nA_{n-1},
 \quad A_n^2=A_n.
 \tag{13}
\]

在固定 `(n,L,R)` 的 parent-product 坐标计算式(13)，取 eigenvalue 1 的正交列，就是真正的 orthogonal one-particle CFP；exchange matrix 可用轨道 Racah × Spin(5) Racah（含 ρ）递推。它明确告诉我们需要哪些数据，不能用 CG 本身替代 CFP。递推 parent 至少允许由 `R_parent⊗4→R` 连接的其他 R 和 n−1 层。

也可走 symmetric-group Young-Yamanouchi 的无冗余路径：相邻交换只混合同一 tableau 与交换后 tableau，其标准 orthogonal 2×2 块由 axial distance 的 `1/d`、`√(1−1/d²)` 决定；结合式(8)把轨道 λ 与内部 λᵀ 配对。它把 Pauli 从数值选秩改为组合规则，但仍需 orbital/internal subgroup-reduction intertwiners。若实际实现还是储存整个式(13)候选矩阵并对角化，成本可能重新回到原来的大正交化；“orthogonal CFP”名称本身不证明避开了这一点。

seniority 可为配对问题补充 parent 标签，但一般 SO(3)×Sp(4) invariant Hamiltonian 只要求是 scalar，不要求额外 seniority 守恒。即使不变 pair 保持某个内部对偶标签，orbital SU(2) multiplicity 通常仍不为 1。核壳层 j^n CFP 表/单一 J=0 pairing 模型不能直接提供本模型任意 orbital pair rank 的全部矩阵元。

若已有真正正交的 two-particle CFP，另有一个明确的 direct-scalar 算符方案。令 F 是归一化展开

\[
 |n,\alpha;LR\rangle=\sum_{\gamma,L_p,R_p,\ell,r,\rho}
 F^{\alpha LR}_{\gamma L_pR_p;\ell r;\rho}
 |[(n-2,\gamma L_pR_p)\otimes(j^2,\ell r)]_{LR;\rho}\rangle.
\]

右侧前 n−2 与最后两粒子已分别反对称，F 再选择全 n 粒子反对称子空间，故其列正交。对 `H=Σ_(i<j)v_ij`，若两粒子 scalar 的本征值为 `v_(ell,r)`，则

\[
 (H_{nLR})_{\alpha\beta}={n\choose2}
 \sum_{\gamma,L_p,R_p,\ell,r,\rho}
 F^{\alpha LR*}_{\gamma L_pR_p;\ell r;\rho}
 v_{\ell r}
 F^{\beta LR}_{\gamma L_pR_p;\ell r;\rho}.
 \tag{13a}
\]

这是可以写成 `F† diag(v) F x` 的真实 Hv 公式，能绕开式(15)的同 n、其他 J，但会引入 n−2 的 pair-CFP channels；一般需 `R_p⊗r→R` 的其他 R_p。`4⊗4=1_A⊕5_A⊕10_S`，前两者配 orbital 对称 pair、后者配 orbital 反对称 pair，给出两粒子初始化的 Pauli 选择规则。式(13a)并不证明 F 很小：总 channel 数和 parent multiplicity 仍须计入。它与只用内部 singlet pair 的式(14)是不同的精确分解，不能混淆各自的中间表示需求。

### 5.3 gamma 原型的独立评价

gamma 当前的独立坐标确实只在一个 R 内：S 从真空、V/A 从完整两粒子 primitive module 出发，接内部不变 pair。源码只开放 N2/N4 与 S/V/A；T 未实现。`C†C=F F†`、`Q=C F^(−†)` 的 packed Cholesky 不存完整 candidate Gram、不存 Q/W，却仍按 candidate 做 overlap 与 Schur residual 选秩，独立秩 r 的 F 需 `r(r+1)/2` 实数。

这是一种确定完整 relations 的数值算法，而不是从 CG 路径直接得到独立标签。D/E 可吸收大量 `rank×candidate` 数据；数值条件性、跨层 peak、RME 量和并行效率未因避免 H/W 而消失。本报告不把 gamma 小 N correctness 当大 N 方案证明，也不将其作为必须沿用的设计前提。

## 6. 单 R 的 Hv 究竟需要哪些中间空间

由 Schur 引理，任何对易于两群的 H 都有

\[
 H=\bigoplus_{n,L,R}H_{nLR}\otimes I_{V_L}\otimes I_{V_R}.
\]

因此**数学上完全不必求其他 R 的谱，也不必把 Krylov 向量放回其他 R 或固定权大空间**。是否用其他中间态取决于 H 的因式分解。

本模型在 gamma 所用的 Fierz/Pandya 形式中，building blocks 是内部 scalar：

\[
 H=\sum_{k=0}^{N-1}w_k\sum_q(-1)^q\rho(t_{kq})\rho(t_{k,-q})
 -\frac{(2N-1)n}{N}I
 +2g\sum_\mu p^\dagger_{\ell\mu}p_{\ell\mu},\quad\ell=N-1.
 \tag{14}
\]

`t` 是 gamma 的 Frobenius-normalized orbital tensor。w_k 由 maximal-pair CG 的 orbital recoupling 决定，见 [angular_coefficients.jl](../../../../18-ed-exact-l/20260922-1414-gamma_v0.0.1/src/angular_coefficients.jl)。式(14)是对当前实现的归一化说明，不表示所有 SO(5) invariant interaction 都采用相同 w/g。

记 CG-only E/D 如式(11)，则固定 L 的实现是

\[
 H_Lx=\sum_{k,J}w_k A_{LJk}E_{LJ}^{(k)}E_{JL}^{(k)}x
 -\frac{(2N-1)n}{N}x+2g\sum_JD_{LJ}^{(\ell)}D_{LJ}^{(\ell)\dagger}x,
\]
\[
 A_{LJk}=\sum_{q=-k}^k(-1)^q
 C^{LL}_{J,L-q;kq}\,C^{J,L-q}_{LL;k,-q}.
 \tag{15}
\]

| 中间量 | 对当前因子化是否必要 | 能否避免／何时是冗余 |
|---|---|---|
| 其他内部 R | 否，ρ 与 invariant p 均保持 R | 用非 scalar 内部张量拆 H 时会出现允许的 R′，但可由式(14)避免；不能把它说成单 R H 的必然成本 |
| 同 n、其他 orbital J | E×E 实现需要 `|L−k|≤J≤L+k` 的非零块 | 可直接算 scalar 两体 RME、解析消去或重新因子化；不能未经等价推导简单删除 |
| n−2、相同 R | p†p 实现需要被 pair-annihilation 实际连到的 parents | 不必解 parent 谱；可压缩到 D† 的像或换直接 scalar action，但压缩本身有代价 |
| n−1、其他 R | 使用单粒子 CFP/c†c 分解时通常需要 | 这是所选递推的依赖，非 invariant-pair 路线的必需 |
| 全部低粒子层、全部 J、全部 ell | 可能用于通用 basis/RME 预构造 | 不是最终一个 H_L 的必要常驻集；应区别 build frontier 与 solve frontier |
| 当前 q1/q2 的邻权 sectors | 旧 flavour Casimir/raising 表示会使用 | 已在单 R irreducible coordinates 内算 H 时不需要这些全局 sectors |

**pair 项最终只用 ell=N−1**，而建基使用所有允许 ell；649 MiB 的 target-L 全 pair-RME 估算不能当作最终 Hv 的必然存储下界。即使所有 symmetry-allowed RME 键存在，也可能为零；“三角条件允许”不是物理非零的证明。

## 7. 工具／论文究竟解决到哪里

| 原始来源／工具 | 已核查能力 | 对本任务尚缺什么 |
|---|---|---|
| [FuzzifiED SO(3)lver formalism](https://docs.fuzzified.world/so3lver/formalism/) 与 [interface](https://docs.fuzzified.world/so3lver/interface/) | segment/composite space、RME、9j factor action；`full_mat=false` 默认；求解用 KrylovKit | 官方 tutorial 的 SO5 example 说明是两 flavour-pair 分段后测 flavour Casimir。不是 exact-R 构造，也不是旧 Fortran ARPACK 接口 |
| [Caprio et al., JMP 51,093518 (2010)](https://doi.org/10.1063/1.3445529) | 已知 irrep 的 SO(5) CG/isofactor，含 outer multiplicity | 未提供本模型 Pauli quotient、`M_(n,L,R)` basis、orbital SU2 branching 或 Hamiltonian RME |
| [Neergård, JMP 61,081702 (2020)](https://doi.org/10.1063/5.0015578) | Fock duality 的精确结构、双群对应 | 不直接提供本模型正交 Exact-L 坐标与压缩因子后端 |
| [Molev (1999)](https://arxiv.org/pdf/math/9804127)、[GT review](https://arxiv.org/pdf/math/0211289) | C_n weight basis、generator formulas；A_n 有标准正交 GT | C_n 不能默认物理内积正交；标准链不等于本模型物理 SU2 链 |
| [LieGT 官方文档](https://tyotakuki.github.io/LieGT/overview.html)、[C_n pattern](https://tyotakuki.github.io/LieGT/Cn/gtbasis.html)、[源码仓库](https://github.com/tyotakuki/LieGT) | 声明提供 classical Lie-algebra GT patterns／矩阵元；C_n 明示采用 Molev convention | 未运行验证；没有已核查的 orthonormal fermionic joint-basis/Hv 接口。不能由 README 推出 N8 可用 |
| [QSpace 2024 全文](https://arxiv.org/html/2405.06632v1)、[官方仓库](https://bitbucket.org/qspace4u/) | Sp(2N) 等非阿贝尔对称、outer multiplicity、CG/reduced tensor 分离、局部 Fock symmetry decomposition、收缩与SVD | 可承载 orbital-chain exact R，但不自动解决该链上的 exact orbital L。没有核查到本模型不截断 joint solver；自带物理模型的 `SpNchannel` 也不能未经映射直接套用 |
| [GroupMath 全文](https://arxiv.org/html/2011.01764v1) | RepMatrices、Invariants、IrrepInProduct，另有 PermutationSymmetry 与正交化 invariant tensors | 比“仅 CG”功能多，但未给出本模型多费米子 joint-basis/Hv 后端；全文也说明 invariant tensor 的时间/内存随表示数和维数迅速增加 |
| [Dobrautz–Smart–Alavi, GUGA-FCIQMC (2019)](https://arxiv.org/pdf/1905.01346) | spin-adapted configuration-state graph 与无显式 determinant 展开的 generator/matrix-element 技术先例 | 所示 SU(2) spin 并非任意 Spin(5)＋fuzzy orbital SU2 联合问题；不是可直接复用的 single-R exact-L 后端 |

官方 tutorial 把 subgroup 关系写成 `SU(2)×SU(2)⊃SO(5)` 的方向不可照抄：正确 Lie algebra 包含关系是 `so(5)⊃so(4)=su(2)⊕su(2)`。本轮已读取文档关于“测 Casimir”的明确说明，但官方最新 `examples/so3lver/so5_dqcp_spectrum.jl` 的 GitHub/raw 页面读取失败，故没有把其具体变量 `totalC2` 或逐行实现当成本轮已核验源码。工作区已安装包的同名旧 example 仍是 `OpMat→GetEigensystem→L2/C2`，不能冒充最新版 SO(3)lver example。

文献检索采用 nature-academic-search 的 multi-source-search 核查框架；当前 academic-search MCP 不在可用工具中，使用浏览工具直接查 arXiv 全文、作者/官方页面。部分 GitHub/raw 和 LieGT matrix-element 文档返回 cache miss，PowerShell 直接 HTTP 的一次尝试也 TLS authentication failed。没有因此推断这些工具无对应功能；工具可用性结论限定为已读材料。

## 8. 最低成本、可否定的下一轮判别实验（本轮不实施）

**优先实验：式(9)的 Young-adapted single-R、exact-L 原型，先 N4，不先重构大 N。** 目的不是再证明 singlet 能造出来，而是判断其 independent-label/RME 结构是否比无标签 pair candidates 更经济。

1. **只做整数计数和图结构。** 对 N4/6/8、S、目标 L=0/2，列 `d_λL`、Pieri 邻接、operator-reachable J/ν 与每种因子存储总量。把“build 全 ell”和“solve ell=N−1”分开。若最大块和预估总因子量已无优势，停止此分支，不启动大基构造。
2. **N4 最小端到端。** 使用严格正交 U(N) GT/Young 叶坐标，构造式(10)并在各 λ 中建立 L 分支；只存必要局部 branching data。先得到 density generator 和 ell=N−1 pair 的一个非平凡矩阵元，再形成 factor-Hv。记录是否仍需大 dense branching W；若是，必须如实计入成本，而不能用“未存 H”掩盖。
3. **独立物理门。** 全部维数与独立 Weyl character 一致；单向量 CAR/Fock oracle 检查 Pauli、L²、内部 C2、n；完整 N4 target block 的随机向量 Hv 对照；选数个 normalized generator/pair 的 adjoint 与式(6)检查；谱重数匹配。不能仅用同源RME互相闭合或少数能量吻合验收。
4. **对照三种基，而非只对照矩阵阶数。** 保留现有 flavour Exact-L、小 N gamma，以及 Young-adapted 原型；固定相同 n,L,R,C 范围、相同 Hamiltonian、求解容差与 eigenpairs。若 C 尚未实现，所有对照都在 C 未分解空间比较。
5. **只有 N4 通过才考虑 N6。** 分别量基构造、operator build、单次 Hv、完整 Krylov 求谱、peak RSS、常驻 unique-factor payload、temporary/workspace 与维数/选择误差。并行效率只由同物理规模匹配测量说明；路径数量、线程数或理论 flop 不构成“不下降”的证据。

可同时保留一个更便宜的“工具否定实验”：用 QSpace 或 SO5 CG 代码只耦合两个局部 16 维 Fock spaces，检查 CG/outer gauges、CAR parity 和 exact R。随后明确计算 L+ 的跨块作用。如果 exact L 仍需要全局投影，就已定位该工具不能自动复制旧 Exact-L shortcut，无须先做 N8。

### N8 存储数字的来源与可审核性

以 audit_channel_sizes.py（原路径 `audit_channel_sizes.py`） 的 character 定义为准，`current` 已计入 Pauli，`candidates` 才是 `orthogonal parent × allowed pair rank` 尚未 quotient 的数量。JSON 的 scope 文本 “before C and Pauli reduction” 不能套在其中每个字段上。

| 数量 | 公式 | N8、S、L=2、C 前 |
|---|---|---:|
| 独立 rank | `r` | 1937 |
| pair candidates | `c=Σ_(J,ell→L)d_(n−2,J)` | 43941 |
| full candidate Gram | `8c²` | 14.3857 GiB |
| packed selected factor | `8r(r+1)/2` | 14.3200 MiB |
| target-L 全 pair-D 密集块 | `8rc` | 649.3661 MiB |
| dense target H | `8r²` | 28.6253 MiB |
| Young/Pieri 结构剪枝后的同类全 pair-D 上界 | `8Σ_(λ,ν allowed,J,ell)d_λL d_νJ` | 524.8233 MiB |

最后一行并非实际代码内存，仍假设允许块全稠密，也未对只进入最终 H 的 ell 做剪枝。四个非空 λ 块的 `(rank,allowed parent columns)` 分别是 `(9,1106)`、`(271,17510)`、`(1234,42835)`、`(423,26421)`，总计 68,789,637 实数。它说明 Young 标签有严格选择定则，但单靠该定则不会神奇地把全部 D 变小。

## 9. 与旧生产流程、证据边界的最后区分

2026-09-04/05 的 jobs94/96/68/120 不能作为本文 Exact-L 构造的实现例证。已读 dqcp_zero_state_cache_20260905.jl:171（原路径 `dqcp_zero_state_cache_20260905.jl:171`）：先在固定权/离散 Basis 上 `OpMat` 与 `GetEigensystem`，随后第194/203行再构造 L2/C2 测量。这里的“projected”其他语境也不能自动解读为求谱前 exact-L 基。本文只把后来 beta four-tower 实现作为 Exact-L 主分析对象。

本轮已证明／核查：旧 Exact-L 的正交性来源与实际因子作用；旧分段不兼容完整内部群；模式分段的不可约性限制；单 R 内部 invariant operator 的选择规则；对偶/Young singlet 的具体标签和轻量维数；文献工具的真实适用范围。

本轮没有证明：一种现成 joint orthogonal CFP 能在大 N 线性或低阶内存生成；式(11)稀疏；N8/N10加速；大 N 数值稳定性；并行效率不下降。最有价值的下一步应当先攻克**对偶 multiplicity space 中的物理 SU(2) branching 与其 operator RME**，而不是再以 SO(5) CG、Pauli character 或低阶生成成功代替这个缺口。

### 源码版本记录

工作区根 HEAD 为 `86a32c10a0784e4ce682e0afb40fc2f6e41ba00a`；beta/gamma 目录是未跟踪目录，故根 HEAD 不能单独标识其内容。核查时 SHA256：

| 文件（相对工作区） | SHA256 |
|---|---|
| beta_v0.3.3/models/SO5DQCP/src/tower.jl | 1E19801C06D64F1FD14388D63DF7E95C40A4299F92E9B5892B55DF05BCA53A8A |
| beta_v0.3.3/models/SO5DQCP/src/channels.jl | FE76FF4308C0FF4BA9923FD0286E0FF5D8050BDBB014EDA5CC5339ABF419F919 |
| beta_v0.3.3/models/SO5DQCP/src/blocks.jl | C6FA213284F4E28CCE3453DB531A81BA1D41311F8442368918574FC940031602 |
| beta_v0.3.3/models/SO5DQCP/src/action.jl | 9A1182F64636980370915D550EF1EC0CFACFFA1DC3ED43F86AEEAD4CF8C537B7 |
| gamma_v0.0.1/src/singlet_coordinates.jl | 6DF3CED21039AD4D735DF87E40E21EE75FE2413E807A37B1B9C429A6BC84F63F |
| gamma_v0.0.1/src/reduced_action.jl | 8F96F6323CBC7E20C9DDB2375DEFC5AD4A5C4353E31E303D48D7F91095762E10 |

记忆只用于定位旧 CFP 议题与防止把原型当完成方案；本报告的源码判断均已在本轮重读，旧运行状态与计时未作为当前证据。


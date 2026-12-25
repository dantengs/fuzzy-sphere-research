# DQCP 模糊球计算：从物理模型到可复核数值

这份说明把项目的《从模糊球到 exact-L：DQCP 原理与代码学习手册》、SO(5) 约化后的 OPE 审查报告、分支物理与函数调用说明，以及当前 `models/SO5DQCP` 和 `FuzzySphereCore` 源码放在同一条计算链上。重点是说明每一步对应什么数学对象、代码实际做了什么、结果能说明什么。

## 0. 先分清三层内容

| 层次 | 本说明中的内容 | 读法 |
|---|---|---|
| 物理模型 | LLL 模糊球、四味费米子、相互作用 Hamiltonian、旋转与内部对称 | 说明数值问题从哪里来 |
| 当前代码 | exact-L 的 `L=0` sector、SO(5) 离散对称投影、matrix-free Hamiltonian、低能迭代求解 | 说明本项目目前能实际执行什么 |
| 后续物理分析 | CFT 能标、SO(5) Casimir 标记、KK 和 OPE | 说明已有文档讨论了什么，以及哪些跨扇区接口仍需实际接入 |

尤其要注意：学习手册解释了 exact-L 的一般数学；当前 block-lazy 后端在 `build_block_lazy_sector` 中明确限制 `two_L == 0`。因此当前核心算例是**精确 `L=0` 求谱**，不能将其描述为任意 `L` 已可直接运行。旧版 OPE PDF 是物理口径和实现条件的审查报告，也不等于当前 `experiments/dqcp_n9.jl` 已计算 OPE。

## 1. 一句话概览

```text
球面最低朗道能级 LLL
  → 四味费米 Fock 空间（固定总粒子数）
  → 固定内部荷 q1,q2 和精确空间角动量 L
  → 单味最高权多重态与四塔耦合基
  → 按 C、X1、X2、X 离散对称性进一步约化
  → matrix-free 计算 Hx
  → 迭代求低能本征态并检查残差
  → 需要时识别 SO(5) 表示、归一化能谱、计算跨扇区矩阵元
```

每个箭头都是一次有定义的映射或限制。若中间基底、相位、粒子数或对称扇区弄错，最后的能级即使看起来平滑，也可能不是目标物理问题的答案。

## 2. 物理模型：球面、LLL 与有限轨道

研究对象是二维球面上的量子多体系统，时空几何为 `S² × R`。球心放置磁单极，总磁通由整数 `2s` 标记。最低朗道能级有

\[
N=2s+1,\qquad m=-s,-s+1,\ldots,s,
\]

个单粒子轨道。`m` 是轨道的磁量子数，不是球面网格点。程序的 `N` 指**每个味的轨道数**。

LLL 投影只保留最低朗道能级的轨道自由度，并未只保留多体基态。每个轨道仍可被不同味占据，所有允许的 Fock 占据及其量子叠加都会参与后续相互作用计算。

投影后的坐标是有限维矩阵。用单粒子角动量矩阵 `Lμ` 表示时，直接投影坐标满足

\[
X_\mu=\frac{L_\mu}{s+1},\qquad
[X_\mu,X_\nu]=\frac{i}{s+1}\epsilon_{\mu\nu\rho}X_\rho,\qquad
\sum_\mu X_\mu^2=\frac{s}{s+1}I.
\]

有限 `N` 下坐标不对易，这就是“模糊球”的代数含义。另一方面，旋转对称性在有限 `N` 仍精确成立。因此对旋转不变的 Hamiltonian，可以按总角动量 `L` 分块；这里的 exact-L 是有限模型内部的精确对称约化，并不表示连续空间或无限尺寸极限已经达到。

## 3. 多体空间：四味、费米符号与量子数

DQCP 模型有四个味，每味有 `N` 个轨道，总粒子数固定为半填充

\[
N_f=4,\qquad N_e=2N.
\]

若不施加其他限制，多体 Hilbert 空间维数为

\[
D_{\rm full}=\binom{4N}{2N}.
\]

费米态可用整数位串编码。位 `i` 为 1 表示相应模式被占据。产生/湮灭算符交换过已占据模式时产生符号 `(-1)^p`。`models/SO5DQCP/src/tower.jl` 的 `apply_ops` 用 `count_ones(state & (bit-1))` 计算这个奇偶数。符号是 Hamiltonian 的一部分，不能当作数组排序细节忽略。

程序用两个内部 Cartan 荷选 sector：

\[
q_1=n_1-n_3,\qquad q_2=n_2-n_4,
\]

其中 `n_a` 是第 `a` 味的粒子数。常见中性计算取 `q1=q2=0`。这不代表各味粒子数分别守恒；配对项会在保持总粒子数和指定荷的同时改变各味占据。

三个容易混淆的标签要分开：

| 标签 | 对称性/含义 | 代码或计算中的角色 |
|---|---|---|
| `L` | 空间旋转 SO(3) 的总角动量 | exact-L sector；当前 block-lazy 后端只支持 `L=0` |
| `(q1,q2)` | 内部 SO(5) 的 Cartan 权 | 先把 Hilbert 空间切成固定荷空间 |
| `C2` | SO(5) 二次 Casimir 本征值 | 求谱后进一步识别 singlet/vector 等表示 |

零荷 `(0,0)` 不等于 SO(5) singlet。不同内部表示可以含有相同的零权态。项目使用的归一化下，singlet、vector、adjoint 和对称无迹二阶张量的 `C2` 分别为 `0,2,3,5`。

## 4. Hamiltonian：两体相互作用如何进入程序

当前模型写成

\[
H(V_0)=H_{\rm den}+V_0H_{\rm pair},\qquad U_0=1.
\]

`Hden` 是密度相互作用项；`Hpair` 是通过辛结构联系味 `1↔3`、`2↔4` 的配对项。配对产生与湮灭成对出现，所以它仍保持总粒子数。`V0` 是程序使用的约定；项目手册说明，论文中正的配对强度对应程序内负的 `V0`。不能仅凭连续理论里的符号，把 `V0` 的正负直接照搬到代码。

微观上，旋转不变两体势可按相对角动量分解为 Haldane 赝势。单粒子自旋为 `s` 的两个粒子，其成对角动量为 `Jpair=2s-ell_rel`。代码将两体矩阵元重写为适合角动量耦合和密度通道收缩的形式。当前实现的关键是 `models/SO5DQCP/src/tower.jl`、`channels.jl`、`transitions.jl`、`blocks.jl`：先计算单味约化矩阵元和两簇跃迁，再将跃迁组合为 Hamiltonian action。

`pandya_coefficients` 是两体张量的代数重排，把相互作用变换到密度通道收缩形式；它不是对新参数的拟合。代码检查重构残差，以确认重排保留了原两体张量。

## 5. 从固定 `M` 到 exact-L：旋转对称性怎样被利用

固定磁量子数 `M=Lz` 并不等于固定总角动量 `L`。以两个自旋 `1/2` 为例，`M=0` 子空间同时包含 `L=0` 与 `L=1` 态。旧式 `M`-scheme 先求这个混合空间的谱，再计算 `L²` 给态贴标签。

exact-L 从最高权构造出固定总角动量的基底。单味 `n` 粒子的空间为反对称外积 `∧ⁿV_s`。在每个磁量子数 `M=J` 的子空间里，最高权态满足

\[
L_+|J,J,\alpha\rangle=0.
\]

所以 `L_+` 的核给出角动量 `J` 的所有独立副本，`α` 计数这些副本。源码中的 `blocks` 按二倍磁量子数分组，`highest_weights` 构造升算符并通过 SVD 求核，`multiplets` 记录每个 `J` 的副本数。源码变量 `two_L` 存的是二倍角动量整数，例如 `two_L=2` 才代表物理 `L=1`。

独立计数关系是

\[
d(L)=d(M=L)-d(M=L+1),
\]

其中 `d(M)` 是磁量子数 `M` 子空间维数。这条关系可在构造 Hamiltonian 前检查基底维数，发现通道遗漏或重复。

随后把四个单味多重态按两簇耦合：

\[
(1,3)\to J_{13},\qquad (2,4)\to J_{24},\qquad
(J_{13},J_{24})\to L.
\]

三角条件 `|J13-J24|≤L≤J13+J24` 决定哪些通道存在。对 `L=0`，必有 `J13=J24`。`four_channels` 正是用粒子数、`q1/q2`、多重度和三角条件枚举这些允许通道。

Wigner–Eckart 定理把磁量子数依赖放入 Clebsch–Gordan 系数，动力学信息放入约化矩阵元：

\[
\langle J'M'|T^{(k)}_q|JM\rangle
=\frac{C_{JM,kq}^{J'M'}}{\sqrt{2J'+1}}
\langle J'\Vert T^{(k)}\Vert J\rangle.
\]

`stretched`、`rme_t`、`rme_create1` 计算或缓存单味约化矩阵元；`channels.jl` 和 `transitions.jl` 用 6j/9j 重耦合成簇跃迁。这里压缩掉了冗余磁分量，但保留所有独立的 `α` 副本，因此没有丢掉物理简并自由度。

**当前限制：** 数学上可定义任意 `L` 的 exact-L；然而 `build_block_lazy_sector` 当前执行 `two_L==0 || error(...)`。当前可运行主链是 `L=0`。`docs/dqcp-migration.md` 记录了这一后端边界。

## 6. 离散对称约化：从 full exact-L 到 compact sector

在中性 `q1=q2=0` 空间里，当前代码还可选取 `C=+`、`X1=X2=X=+` 的共同不变子空间。`symmetry.jl` 构造这些变换在四塔通道基底上的作用；费米重排、粒子-空穴变换以及相应相位都进入变换矩阵。项目把这组目标 character 称作 `C+ W+++`。

若 `U` 的列是目标对称子空间的一组正交基，满足 `U†U=I`，则约化 Hamiltonian 为

\[
H_c=U^\dagger H_LU.
\]

当前实现不建立巨大的全局 `U` 矩阵，而是按离散对称操作连接通道轨道，在每个小轨道上计算等距映射 `Q`。`compact_isometry` 返回这些局部映射；`CompactAction` 在每次矩阵作用时先 lift 到完整 exact-L 坐标，做 `Hx`，再 restrict 回 compact 坐标。

手册记录的历史维数例子：N=9 的中性 `L=0` exact-L 空间为 `213944`，投影到 `C+W+++` 后为 `14238`。这是项目脚本 `experiments/dqcp_n9.jl` 所用基底的维数，说明对称约化可减少求解变量；它不是 N=9 全 Hilbert 空间维数，也不是时间加速倍数。

## 7. Matrix-free：不存 Hamiltonian，怎样做 `y=Hx`

一个稀疏或稠密矩阵可以直接存所有矩阵元；但在高维空间，存储量可能太大。当前代码采用 matrix-free 思路：给定向量 `x`，直接算 `y=Hx`，而不组装完整 `H`。

若将每个通道分组后的系数重排成矩阵 `X`，一个簇跃迁任务可写为

\[
Y\mathrel{+}=c\,R_{24}XR_{13}^{\mathsf T},
\]

这与相应 Kronecker 乘积的作用相同，但不需要存储大型 Kronecker 块。`BlockAction.mul!` 的执行顺序是：

1. `gather!`：从总向量抽取各通道分量，重排成簇矩阵。
2. `contract_owner!`：用预先准备的左右因子做矩阵乘法并累加输出。
3. `scatter` 部分：将各输出块放回总向量。

`Hden` 与 `Hpair` 的块任务按系数融合；配对转移同时加上正向和伴随，保证 Hermitian 结构。按输出 group 分线程，使每个并行任务有唯一输出所有者。

Matrix-free 不等于零内存：簇因子、通道表、输入/输出块、工作区和 Ritz 向量仍占内存。`CompactAction` 也需要完整 exact-L 长度的 lift/output buffer。因此估算资源时不能只看 compact 维数。

## 8. 迭代求低能谱与数值验收

`packages/FuzzySphereCore/src/solvers.jl` 的 `lowest_states` 对 Hermitian action 求最低 `nev` 个本征对。小矩阵可走 dense；大矩阵使用 block Rayleigh–Ritz：

1. 取若干正交起始向量组成试探子空间 `Q`。
2. 只调用 Hamiltonian action 计算 `AQ=HQ`。
3. 对小矩阵 `Q†AQ` 对角化，得到低端 Ritz 值和 Ritz 向量。
4. 计算残差向量 `r_i=Hv_i-E_iv_i`，用残差扩充或重启子空间。
5. 达到残差阈值后返回能量、本征向量及求解信息。

主要验收量是

\[
r_H=Hv-Ev,\qquad \epsilon_{\rm abs}=\|r_H\|,
\]

以及求解器记录的归一化残差。残差小说明返回向量近似满足本征方程；**它本身不证明低能窗内不存在未找到的方向或漏态**。项目求解器也把 `complete`、`multiplicity_evidence` 和残差分开记录。要声称某个能量 cutoff 下的态已完整，还需能窗边界 guard 态或完整空间证据。

对近简并态，单次对角化返回的向量可在简并子空间内任意正交旋转。比较不同程序或不同基底时，应比较能级、量子数、简并子空间和物理矩阵元；不要要求简并态向量逐列相等。

## 9. 从本征能量到临界物理：归一化不是自动发现

对理想三维 CFT，球面径向量子化给出

\[
E_n-E_0=\frac{v}{R}\Delta_n.
\]

有限 `N` 的模糊球只近似连续临界理论。若以应力张量候选态 `T` 定标，常用

\[
\alpha=\frac{3}{E_T-E_0},\qquad
\Delta_n=\alpha(E_n-E_0).
\]

这里令 `ΔT=3` 是能标约定，不是程序对这个态身份的独立证明，也不是对严格 CFT 的证明。需先用空间角动量、SO(5) 表示和其他物理性质识别候选态；再讨论有限尺寸漂移、近共形或伪临界解释。

当前 `experiments/dqcp_n9.jl` 示例只求 `N=9, V0=-0.915, L=0, q1=q2=0, C+W+++` 最低三个 Ritz 态，并与冻结参考能量比较。代码注释及输出明确限定：该算例没有声称完整 sector 谱，也没有声称已完成 SO(5) Casimir 标记。它是求谱及后端交叉验证示例，不是完整 CFT 光谱分析。

## 10. SO(5) 表示识别：Casimir 是额外观测量

若一个 sector 含有多个 SO(5) 表示，需要计算 Casimir 作用。对已归一化态 `v`，先测

\[
c=\langle v|C_2|v\rangle,
\qquad r_C=C_2v-cv.
\]

目标表示不仅要求 `r_C` 小，还要求 `c` 接近该表示的目标 Casimir 本征值。若能量简并，求解器输出的本征向量可能混合不同 `C2`；应在简并能量子空间内对角化 `C2`，而不是把 `⟨C2⟩` 四舍五入。学习手册和旧版 FuzzifiED 流程都有这项区分。

空间角动量 `L` 与内部表示 `C2` 独立。`L=0` 可以是 SO(5) vector；内部 singlet 也可以有 `L>0`。

## 11. KK 与 OPE：物理链条、公式与当前边界

### KK / primary 诊断

在共形场论里，primary 被特殊共形生成元 `K_a` 湮灭。有限尺寸计算构造近似 `K_a` 后，可在低能态空间研究

\[
K^2=\sum_aK_a^\dagger K_a.
\]

小 `K²` 本征值提示态（或态的线性组合）更接近 primary。这里的 `K²` 既不是空间 `L²`，也不是内部 SO(5) `C2`。KK 需要 source/target 不同 sector 之间的生成元矩阵元；它是求谱之后的态分析，不会替代第一次 Hamiltonian 对角化。

### SO(5) 约化和有限 N OPE 比值

项目 beta 版 PDF 审查的有限 N 比值为

\[
R=\left|\frac{\langle\phi|O_+|S\rangle}
{\langle\phi|O_+|\mathrm{vac}\rangle}\right|.
\]

其中 `vac` 与 `S` 是 `L=0` 内部 singlet sector 中选出的两个态，`φ` 是 `L=0` SO(5) vector 候选态；`O+` 是指定 SO(5) vector 分量。两个矩阵元必须使用同一个算符规范和匹配的态规范。这个量是**有限 N 微观归一化矩阵元比值**，不是已经外推到连续极限、带标准 CFT 归一化的 OPE 系数。

若某个 sector 用等距映射 `B` 约化，且跨 sector 算符也按 `O_red=B_out† O B_in` 变换，则矩阵元不变。但只保存各块能量和 Hamiltonian 本征矢，通常不足以恢复不同 sector 之间的相对基底规范；还需保存相容的映射或跨扇区算符矩阵元。beta 版报告将这一点列为需要实现/验收的条件。

旧版 OPE 流程涉及多个 sector：中性 scalar、用于生成元分析的 descendant、stress 标定 sector，以及非零内部荷的 vector sector。当前 `experiments/dqcp_n9.jl` 没有构造这套跨 sector OPE 流程；`experiments/spectrum.jl` 中 DQCP 部分也只保存最低谱和微观 `Hpair` 矩阵元。因此要复现历史 OPE 结果，还必须逐项接入并验证算符、量子数、相位/基底规范、能窗和投影，而不能把“完成 Hamiltonian 求谱”当作完成 OPE。

## 12. N=9 代码算例：从调用参数读出实际物理任务

当前脚本 `experiments/dqcp_n9.jl` 的核心顺序如下：

```julia
N = 9
V0 = -0.915
sector = build_sector(N)                         # two_L=0, q1=q2=0
U = compact_isometry(sector)                     # C+ W+++
H = hamiltonian(sector, V0; compact=true,
                isometry=U, parallel=true)
states = lowest_states(H; nev=3, tol=1e-8,
                       atol=1e-7, method=:iterative,
                       maxspace=96, maxiter=500)
```

逐行解释：

1. `N=9` 代表每味 9 个轨道，四味总共 `Ne=18` 个费米子。
2. `build_sector` 枚举中性 `L=0` exact-L 通道并准备簇跃迁；sector 全维数是 `213944`。
3. `compact_isometry` 选 `C+W+++` 不变子空间，维数为 `14238`。
4. `hamiltonian` 以 `Hden+V0*Hpair` 准备 matrix-free action；并行的是输出块 contraction。
5. `lowest_states` 求最低三个能态，只要求 action，不显式形成 14238×14238 的稠密 Hamiltonian。
6. 脚本检查归一化/绝对残差，并与冻结 donor 的三条能量比较。脚本注释将结论限于最低三个块 Ritz 态；它不声称完整谱或 Casimir 标签。

脚本中的 3 个参考能量是 `12.48294773182338`、`14.903393854580436`、`17.220290692214462`。这些是特定 `N,V0,sector` 和 Hamiltonian 约定下的**原始能量单位**；未先识别表示和标定前，不应直接称为 CFT 尺度维数。

## 13. 建议的初学者实操顺序

1. 先读本文第 2–4 节，确认 `N`、`Ne`、味、`q1/q2` 和 `V0` 的定义。
2. 阅读 `tower.jl` 的 `apply_ops`、`highest_weights`，理解费米符号和最高权核。
3. 阅读 `channels.jl` 的 `four_channels`，手动核对 `L=0` 三角条件与荷筛选。
4. 阅读 `blocks.jl` 的 `build_block_lazy_sector`，看跃迁块如何聚成 action。
5. 阅读 `symmetry.jl` 的 `compact_isometry` 和 `action.jl` 的 `CompactAction.mul!`，追踪 full→compact→full→compact 映射。
6. 阅读 `solvers.jl` 的 `lowest_states`，区分 Ritz 收敛、残差和谱完备性。
7. 跑小尺寸 `experiments/spectrum.jl` 或阅读 N=9 脚本，再尝试改变一个参数并记录 sector、维数、求解器和残差。
8. 最后才进入 `C2` 表示识别、能标归一化和 KK/OPE。先确认算符连接了哪些初末 sector，以及矩阵元的相位和归一化约定。

## 14. 参考资料及各自作用

- `output/pdf/fuzzy_sphere_learning.pdf`：物理背景、LLL、Fock 空间、exact-L、四塔、matrix-free 和内存语义，是入门主线。
- `beta_v0.3.3/output/pdf/SO5约化后OPE计算与旧版等价性.pdf`：旧版有限 N OPE 的定义、SO(5) 选择定则、基底规范条件；作为历史流程与等价性审查阅读。
- `docs/Kimi前DQCP分支_物理与函数调用详解_20260920.md`：不同历史分支和旧版 DQCP/KK/OPE 函数流程，帮助区分来源和当前实现。
- `docs/dqcp-migration.md`：当前 SO5DQCP 代码来源、重写边界和实现说明。
- `models/SO5DQCP/src/`、`packages/FuzzySphereCore/src/`、`experiments/dqcp_n9.jl`：当前计算的真实实现入口。
- FuzzifiED 软件包文档及 `examples/so5_dqcp_spectrum.jl`：通用库接口与早期 `M`-scheme 计算背景；它提供数值软件能力和参考流程，不是本项目 exact-L 新后端的代码说明。


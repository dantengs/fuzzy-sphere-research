# Zhou 冻结版迁移至 O(5) vector model：源码、物理与群分解调研

日期：2026-09-27。默认研究普通 O(5) Wilson–Fisher vector model；自由五分量标量理论另需相应 Hamiltonian 与调参。本文是调研与表示计数，不是已完成的数值迁移或能谱结果。

## 判断

**可以迁移数值基础设施，不能直接照搬 DQCP 的模型和分块。** 当前上游已有通用 O(N) 模型构造、O(2/3/4) 示例和通用 SO3lver 分段框架，但没有发现六味 O(5) vector 的现成 SO3lver runner，也没有发现直接构造联合 `(L, O(5) irrep)` 重数空间的现成接口。后者应作为本项目的主要研究工作。

普通 O(5) vector 的连续场是五分量实标量；**它在这里的微观数值正则化仍是费米体系**。因此“DQCP 用费米算法、O(5) 必须改成玻色占据算法”不成立。

## 1. 查证范围与版本

已读取指定对话 `archive-thread/archived-session` 中关于两个 SU(2) segment、全局 Casimir、直接目标空间建基和冻结版本的讨论。旧对话关于完整固定 M 空间和大型 QR 的失败经验，应继续约束新的设计。

| 来源 | 本次核实结果 |
|---|---|
| 官方 `FuzzifiED/FuzzifiED.jl` 的 `main` | `877d1403f97a7044645af48df5caa8cd0e211a8a`，提交时间 2026-09-14 23:47:47 UTC，版本 2.0.1 |
| 本项目 `Zhou_v0.0.3-freeze` | 实际是 Git tag，指向 `541543104f00677adcaebbd1adfd61806df92130`；不是一个新增上游版本 |
| 冻结 release 范围 | 四味、半填充 SO5 DQCP，两个 SU(2) segment，指定的段自旋与 L 块；不含后来独立开发的 KK/OPE 后端 |
| 上游 O(N) 示例 | `examples/o2_wf_spectrum.jl`、`o3_wf_spectrum.jl`、`o4_wf_spectrum.jl`；另有 `o2_free_spectrum.jl` |
| 上游 SO3lver 示例 | Ising、SO5 DQCP、Sp(3)、Majorana、U(1) Higgs；没有 O5 vector 示例 |

官方 API 返回的完整 tree 标记 `truncated=false`。本目录保存 `upstream_head.json`、`upstream_tree.json` 和按提交 SHA 下载的 O3/O4 示例；保存的 `freeze_RELEASE.toml`、`freeze_run_so5_resume.jl`、`freeze_so5_g_scan.jl` 是从冻结 Git 对象只读导出的证据。结论限于此次核查的公开 main，不代表作者私人或未发布代码。

[官方提交](https://github.com/FuzzifiED/FuzzifiED.jl/commit/877d1403f97a7044645af48df5caa8cd0e211a8a) · [官方示例目录](https://github.com/FuzzifiED/FuzzifiED.jl/tree/877d1403f97a7044645af48df5caa8cd0e211a8a/examples) · [SO3lver 文档](https://docs.fuzzified.world/so3lver/)

文献检索采用 nature-academic-search 的多来源流程。专用 academic-search MCP 在本会话未挂载，改用官方 arXiv、出版社、软件作者文档与 GitHub 原始源码；没有把第三方自动生成的论文评论作为依据。

## 2. 六味费米正则化与五分量标量理论

为避免符号混淆，以下固定内部群为 O(5)，用 `n=Norb` 表示系统大小，轨道角动量 `s=(n-1)/2`。

| 结构 | 当前 SO5 DQCP | 普通 O(5) vector |
|---|---|---|
| 单粒子内部表示 | Spin(5) 的 4 维 spinor | O(5) 的 `1 ⊕ 5`，共六味 |
| 粒子数 | `Ne=2n` | `Ne=n` |
| 底层态 | 费米 Fock 占据态 | 同样是费米 Fock 占据态 |
| 序参量的微观形式 | `ψ† Γ_a ψ` | `ψ†_a ψ_0 + ψ†_0 ψ_a` |
| 低能问题 | DQCP，不能凭相同群名视为 WF | 五分量实标量的 O(5) WF 临界点 |
| 两段 SU(2) 的来源 | `4 → (2,1) ⊕ (1,2)` | `5 → (2,2) ⊕ (1,1)`，加额外 singlet 后为 `(2,2) ⊕ 2(1,1)` |

连续语言下，普通 vector model 可以写为五个实场 `φ_a` 的 O(5) 不变 φ⁴ 理论。这里的“标量”指它的时空自旋为零；它在内部 O(5) 下是 vector。内部 singlet S、内部 14 维张量与时空应力张量又是不同概念。

Guo–Zhou–Wei–He 的模型以 `(N+1)` 味 LLL 费米子实现 O(N) vector，固定总粒子数 `Ne=Norb`。文中给出一般 N 构造，但展示的数值结果是 N=2,3,4，不能把它说成已发表的 O(5) 数值验收。[论文 v2，Sec. II–III](https://arxiv.org/html/2512.02234v2)

本地 `models/O5Vector/src/O5Vector.jl` 已写有六味模型：

\[
H=H_{\rho\rho}-U_1 H_{V\nabla^2V}+h_1 H_{n_0},\qquad
V_a=\psi_a^\dagger\psi_0+\psi_0^\dagger\psi_a.
\]

它使用 `R²=n`，内部 Cartan 荷、五个 vector 味占据数的奇偶性，以及 `Lz=0` 时的 `Ry(π)`。它仍是通用 Fock/稀疏矩阵路线，未直接生成完整 O(5) 不可约基底；不能因为目录名是 O5Vector 就把它视为已完成迁移。

**总粒子数为 n 不等于每个轨道严格恰有一个费米子。** 实际空间允许轨道上 0、1、2… 个不同味的费米子；密度作用惩罚涨落而非施加逐轨道硬约束。擅自用每轨道六态自旋空间替代，会改变模型。

## 3. 冻结版哪些可以复用

| 部分 | 迁移判断 |
|---|---|
| Terms/CAR、LLL 密度与梯度、轨道 CG/重耦合 | 可复用；新 Hamiltonian 必须按六味重新组装 |
| `BuildCompSpace`、`CoupleDecomps`、`InsertSegment` | 支持多段；不是只能处理两段 |
| 冻结版通道归属 matvec、装配控制、缓存和断点思路 | 可作为基础；多段情况及新接口仍需验证 |
| 两个双味 SU(2) segment、`sA/sB` 的列表 | DQCP 特有结构，不可机械复制 |
| DQCP 配对作用、全局 C2 公式及偶数 n 的相位修正 | 不可拿来当六味 O(5) 的模型公式；重新由六维生成元导出 |
| DQCP 的调耦合 g、已算能谱和 OPE | 不可移植为 O5 WF 的物理输入 |
| 本地 O5Vector 与历史 O5 Exact-L 路线 | 可作为 Hamiltonian、约定和小尺寸结果的对照来源，需按提交/源码核对 |

特别是上游 `so3lver/sp3_spectrum.jl` 虽然也是六味并使用三段，但它算的是 Sp(3) 模型，`Ne=2n`，不是本问题的 O(5)。`GetC2Terms(n,6,:Sp)` 会选择六维辛群基本表示，也不是 O(5) 的 `1⊕5`。这里应输入嵌入六维空间的十个 O(5) 生成元矩阵。

上游 O4 示例的通用 Hamiltonian 部分能推广到六味，但后半段的 sector 枚举和离散字符是 O4 专用。只改 `nf=5→6` 会增加一个奇偶量子数，而示例后半段仍使用旧的 sector 向量；不能视为可运行的正确迁移。

## 4. 真正需要分解的是联合重数空间

完整有限尺寸空间是

\[
\mathcal H_n=\Lambda^n\!\left[V_s\otimes(\mathbf1\oplus\mathbf5)\right],
\qquad \dim\mathcal H_n=\binom{6n}{n}.
\]

O(5) 是奇数维正交群，有 `O(5) ≅ SO(5) × Z₂`。完整内部标签可取

\[
(\lambda_1,\lambda_2;p),\quad
\lambda_1\ge\lambda_2\ge0,\quad p=\pm1,
\]

其中 λ 是正交坐标最高权，不是 Dynkin 标签；B₂ Dynkin 标签为 `(λ1−λ2, 2λ2)`。本模型只有整数 λ 的张量表示，不包含单粒子四维 spinor。内部中心反演为

\[
P:c_{ma}^\dagger\mapsto-c_{ma}^\dagger\ (a=1,\dots,5),
\quad c_{m0}^\dagger\mapsto c_{m0}^\dagger,
\quad P=(-1)^{N_v}.
\]

这是内部反演，不是球面的空间反演，也不是固定 `Ne` 的总费米奇偶性。`Ry(π)` 同样不能替代它。

在本地 `C₂(vector)=2` 约定下：

\[
d_\lambda=\frac{(\lambda_1-\lambda_2+1)(\lambda_1+\lambda_2+2)
(2\lambda_1+3)(2\lambda_2+1)}6,
\qquad
C_2=\frac{\lambda_1(\lambda_1+3)+\lambda_2(\lambda_2+1)}2.
\]

上式维数表达中的各括号相乘。标签对照为：

| 内部通道 | λ | 维数 | C₂ | 常用 polar-tensor 奇偶性 |
|---|---|---:|---:|---:|
| singlet | (0,0) | 1 | 0 | + |
| vector | (1,0) | 5 | 2 | − |
| antisymmetric tensor / current | (1,1) | 10 | 3 | + |
| symmetric traceless tensor | (2,0) | 14 | 5 | + |

每个 SO(5) 表示还有 determinant-twisted 的相反奇偶性版本。特别是五个 vector 用 ε 收缩成的是 O(5) pseudoscalar `1⁻`，不能与真空 `1⁺` 混为一类。

两个指标的分解为

\[
\mathbf5\otimes\mathbf5=\mathbf1\oplus\mathbf{10}\oplus\mathbf{14},
\]

\[
T_{ab}=\frac{\delta_{ab}}5T_{cc}
+\frac{T_{ab}-T_{ba}}2
+\left(\frac{T_{ab}+T_{ba}}2-\frac{\delta_{ab}}5T_{cc}\right).
\]

高阶可用 Young 对称化、去迹和 ε 的 determinant 标签整理，但**不能把整个多体空间替换为五维 vector 的完全对称幂**。轨道与味的交换必须共同满足 Pauli 原理；current 等带导数态也需要反对称内部通道。

最终希望得到

\[
\mathcal H_n=\bigoplus_{L,\lambda,p}
V_L\otimes V_{\lambda,p}\otimes\mathcal M_{L,\lambda,p},
\qquad
H=\bigoplus I_{V_L}\otimes I_{V_{\lambda,p}}\otimes h_{L,\lambda,p}.
\]

只在重数空间 M 求谱。一块中仍有很多不同能量态；群论本身不能区分 primary/descendant 或径向激发。

Casimir 测量只能验标签，不能代替这个分解。一般不同 λ 也可能同 C₂，例如 `(3,3)` 与 `(4,1)` 均有 C₂=15。固定 Cartan 权或只做 SO(5) C₂ 分块，也不等于完整 O(5) 不可约分块。[B₂ 根与权的官方说明](https://doc.sagemath.org/html/en/thematic_tutorials/lie/weyl_character_ring.html)

## 5. 本次新做的整数计数

用每个单粒子模式“空/占据”二项式生成函数计数：

\[
Z(t,z,x,y,u)=\prod_{m=-s}^{s}\left[(1+tz^{2m})
\prod_{w\in\{0,\pm e_1,\pm e_2\}}(1+tu z^{2m}x^{w_1}y^{w_2})\right],\quad u^2=1.
\]

无 u 的因子对应 singlet 味，有 u 的五个因子对应 vector 味。取 tⁿ，得到整数权重计数 `w(M2,q1,q2,p)`。用 SO(3) 的 `w(2L)−w(2L+2)` 和 B₂ 的 Weyl 分母

\[
\prod_{\alpha\in\{e_1-e_2,e_2,e_1,e_1+e_2\}}(1-e^{-\alpha})
\]

提取最高权重数。这只操作小型整数计数表，不构造 Fock 基矢、Casimir 矩阵或 Hamiltonian。

| Norb | L=0、q1=q2=0、P=+ 的空间 | (L=0,1⁺) 重数 | (L=0,5⁻) 重数 | (L=0,14⁺) 重数 | (L=1,10⁺) 重数 | (L=2,1⁺) 重数 |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 284 | 22 | 21 | 29 | 67 | 45 |
| 8 | 10,442 | 209 | 371 | 478 | 1,441 | 724 |
| 10 | 619,436 | 4,582 | 11,951 | 15,668 | 51,494 | 20,398 |
| 11 | 5,252,949 | 26,421 | 78,734 | 105,215 | 349,083 | 126,618 |
| 12 | 47,376,304 | 179,187 | 550,438 | 778,284 | 2,541,297 | 863,772 |

第一列只可直接同第二列比较，两者都是 L=0、偶内部反演；不要拿它给奇反演 vector 或 L=1/2 通道计算降维比。其余各列是一份 irrep 的重数空间维数，不乘表示维数或 `2L+1`。这些也是全部允许态数，不是低能 primary 的个数。

校验已完成：

- Norb=2,3：另用逐占据组合枚举，全部 `(M2,q1,q2,p)` 计数一致。
- Norb=2…6：另用 Kostant 权重重数公式重建每个 irrep 的完整 character，再组合轨道 multiplet；所有权重逐项回到原始计数。
- Norb=2…12：全部重数非负，且 `Σ(2L+1) dim(λ) mult = binomial(6n,n)` 精确成立。

脚本 `count_o5_irreps.py`、全表 `irrep_multiplicities.csv` 与收据 `dimension_checks.json` 已保存在本目录。未调用第三方群论程序做独立交叉验证，也未构造这些目标基矢。

这给出值得继续研究的强烈维数信号。但以 n=11 为例，如果先构造 5,252,949 维空间，再存 26,421 个稠密 singlet 坐标，实数变换矩阵本身约 1.11 TB；n=10 相应约 22.7 GB。**不能把“目标块很小”误当作“大矩阵后投影很便宜”。**

## 6. 如何直接建目标空间

以下是本次提出的架构判断，尚非已验证的实现。

自然的分段为 **五个 vector 味 + 一个 singlet 味**：

\[
\mathcal H_n=\bigoplus_{k+n_0=n}
\Lambda^k(V_s\otimes\mathbf5)\ \widehat\otimes\ \Lambda^{n_0}V_s.
\]

SO(5) 全部作用在第一段，第二段内部是 singlet。因此若先直接得到第一段指定 R、指定轨道角动量的重数基底，组合两段时只需轨道 SO(3) CG；不需要重新从两个 SU(2) 标签猜全局 R。Hamiltonian 的 vector 指标收缩后，可组织为第一段的内部 singlet 算符与第二段算符的耦合。OPE 的 vector 插入则仍需 R→R′ 的约化矩阵元。

但第一段有 5n 个模式，**不能直接把 `BuildSegSpaces` 的全 Fock/稠密对角化方法放大到这个五味段**。应研究以下两种等价视角的直接构造：

1. **联合 SO(3)×O(5) 的 CFP/反对称递推。** 每次添加 `(s,5)` 或 `(s,1)` 费米子，递推约化矩阵元与交换关系；按剩余粒子数和目标 `(L,R,p)` 做可达性剪枝，保留外重数。费米规范排序用于小尺寸对照及必要的系数核验。
2. **Schur–Weyl 的外幂分解组织。** 对 vector 段使用
   \[
   \Lambda^k(U\otimes V)=\bigoplus_{\mu\vdash k}
   S_\mu U\otimes S_{\mu^t}V,
   \quad U=V_s,\ V=\mathbf5,
   \]
   分别限制到 SO(3)、O(5)，再与 `Λ^{n0}V_s` 耦合。转置 Young 图使轨道和内部交换对称性正确配对；去迹、有限五维的图关系、determinant 奇偶性和所有重数必须一起处理。

上式提供正确的态空间组织，不自动给出廉价的数值基底和 Hamiltonian 约化矩阵元。实现难点是 CFP、重数分辨、正交规范和重耦合数据的大小。候选按位串展开后若很稠密，仍会失去优势。

另一个阶段性方案是六个单味段或 `2+2+2` 分段，先移植 exact-L Hamiltonian，内部只保留 Cartan/奇偶性作小尺寸对照。该方案可以检验迁移，却不应被宣传为完成核心 O(5) 分解。六味也不拥有 DQCP 那种三组独立 doublet SU(2)；组大小相同不代表对称性相同。

Sage 可做 B₂ 字符、外幂和分支计数；GroupMath 提供小表示矩阵及 CG/不变量工具，适合作为离线系数来源。它们不是本模型大 Fock 空间的自动高效建基器。本轮未安装外部包。[Sage 文档](https://doc.sagemath.org/html/en/thematic_tutorials/lie/weyl_character_ring.html) · [GroupMath 作者主页](https://renatofonseca.net/groupmath/) · [GroupMath 原论文](https://arxiv.org/abs/2011.01764)

## 7. 下一步应交付什么

| 顺序 | 具体产物 | 判断成功的标准 |
|---|---|---|
| 已完成 | 六味空间的联合表示整数计数 | 小尺寸 character 重建、所有维数总和一致 |
| 第一项实现 | n=3/4/6 的 `(L=0,1⁺)` 直接基底及约化 H | 不先求完整固定 M/L 空间；基底数等于计数；两种 Hamiltonian 作用一致 |
| 第二项实现 | `5⁻,14⁺,10⁺` 与 L=1/2 通道 | 完整标签与相位、内部生成元关系、跨块算符选择规则一致 |
| 第三项实现 | 与旧 O5 Fock/Exact-L 的小尺寸对照 | 对同一耦合核全谱/简并、残差、两点矩阵元；不是仅比最低能量 |
| 第四项实现 | n=8 的端到端资源测试 | 包括建基、约化表、matvec、求解、正交化与峰值内存；不只报维数比 |
| 后续物理 | 扫 `(U1,h1)`、检验 WF 的谱塔与有限尺寸趋势 | 不沿用 DQCP 的 g 或把 O4 论文最优参数当作 O5 答案 |

数值约定需集中记录：B₂/C₂ 标签映射，C₂ 归一化（1/5/10/14 为 0/2/3/5），`L` 与接口 `2L`，单粒子球谐相位、费米排序、半径、场密度的因子 2，以及所有离散奇偶性。冻结版已有的偶数 n 相位问题说明这些核验必要，但它的修正式不能当成新模型的现成公式。

应以冻结 tag 为来源，在后续迁移的独立开发路径开展工作。本轮没有修改冻结分支、生产物理代码或提交集群任务。

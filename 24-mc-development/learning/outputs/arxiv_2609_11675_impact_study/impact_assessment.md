# arXiv:2609.11675 对本项目的物理与代码影响评估

## 0. 结论先行

论文提出的两项技术需要分开评价：

1. **经认证约化基仿真（RBM / eigenvector continuation）对本项目有直接、近期且可验证的重大价值。** 本项目的 DQCP 与普通 O(5) 哈密顿量本来就是耦合常数的精确仿射组合；论文的方法可以在不更换 FuzzifiED 基底与求解器的前提下，把“每个网格点重新做完整 ED”改成“少量精确快照 + 大量微秒级小矩阵求解”，并给出解析耦合导数、Ritz 变分上界和可计算残差。
2. **精确总角动量 $L$ 的 $J$-scheme 后端具有很高的长期上限，但不是可直接接入的近期优化。** 论文只实现了双味 Ising 与三味 O(2)；本项目的四味、半填充 Sp(2)/SO(5) DQCP 以及六味普通 O(5) 都需要新的多塔耦合、pair-transfer 重耦合和内部表示处理。论文的块维数与速度倍数不能直接外推。

因此，本项目的正确技术路线是：

> **先在现有 FuzzifiED $m$-scheme 上做一个隔离的、可回滚的 RBM 原型；只有在端到端速度、内存、简并子空间与导数门槛均通过后，才扩展到多态/OPE。精确 $L$ 另立后端研发线，不放在近期关键路径上。**

对主线 SO(5) DQCP 还必须加一句限定：论文**没有**证明其“约两个数量级”收益能迁移到当前最昂贵的深谱、$K^\dagger K$ 与 projected-OPE 单点生产任务。现阶段它对 DQCP 最直接的价值是共同耦合网格上的基态扫描、独立临界性诊断和未来调参，而非已经完成的单点谱缓存。

## 1. 阅读与证据范围

- 论文：Virgil V. Baran, *Certified reduced-basis emulation of conformal field theories on the fuzzy sphere*, [arXiv:2609.11675v1](https://arxiv.org/abs/2609.11675v1)，v1 提交于 2026-09-10；全文 12 页。
- 正文来源：arXiv HTML、完整 TeX 源码与 PDF；公式、图注和附录均已交叉核对。
- 论文代码：[FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl)，本次审计固定主分支提交 [`b40b0a8491f1a19e6ded91039a8630893356727b`](https://github.com/virgilb91/FuzzySphereLDiag.jl/commit/b40b0a8491f1a19e6ded91039a8630893356727b)，提交时间 2026-09-10；包版本 `0.1.0`，MIT。
- 本地重点：四味 SO(5) DQCP 谱、$K^\dagger K$/OPE/有限尺寸流水线，以及独立的六味普通 O(5) Wilson–Fisher 双参数扫描。
- 本次只做源码、论文、结果合同和数值架构审计；**未运行新的 Julia ED、性能基准或物理拟合**，因此所有本地速度收益都是待验证假设。

## 2. 论文真正做了什么

### 2.1 精确 $(L,Q)$ 对角化

通常的 FuzzifiED $m$-scheme 固定 $L_z$，对角化后再由 $\langle L^2\rangle$ 指派总角动量。论文改用角动量耦合基，使 $L$ 从构造开始就是好量子数（论文 §II.2，p.3–5；reader `S029–S045`）。

- Ising：两个同为 $s=(N-1)/2$、宇称相反的轨道塔，基底为

  \[
  |B,L\rangle=|[(n_+J_+\alpha_+)\otimes(n_-J_-\alpha_-)]L\rangle .
  \]

- O(2)：增加第三个味塔，并固定 $Q=n_+-n_-$；不同味相互作用通过 Pandya 重耦合写成每味约化密度矩阵与 $6j/9j$ 系数的乘积，Lanczos matvec 时即时生成矩阵元。
- O(2) 的 $Q=0$ 荷共轭通过对 Lanczos 初始向量和每次 matvec 投影实现，而不是直接构造 $C$-适配基。

论文验证包括：

- 与直接 $m$-scheme 在 $N=4,6,8$ 的每个扇区逐能级一致到 $10^{-13}$；
- 在可运行处与 FuzzifiED 交叉比较；
- 随机向量的稀疏 matvec 参考实现比较；
- $6j$ 先用精确有理数求值，避免高角动量 Racah 交错和的灾难性相消。

论文报告的性能证据是模型特定的：O(2) 的 $(L,Q)=(0,0)$ 块相对于已用离散对称性约化的 $m$-scheme 块，从 $N=8$ 的 15× 缩小到 $N=16$ 的 124×；Ising 在 $N=16$ 的块缩小 74–180×，但实测时间只快 7–20×。论文同时明确指出 $N\lesssim13$ 时轨道表构造占主导，FuzzifiED 反而更快（p.3，`S030–S033`）。

### 2.2 经认证贪心约化基

核心条件是哈密顿量对耦合精确仿射（论文 §II.3，p.5–6；Eq. 13）：

\[
H(\boldsymbol\theta)=\mathcal H_0+\sum_{i=1}^{p}\theta_i\mathcal H_i .
\]

离线阶段在少量参数点求精确本征态快照，正交化为 $\Psi$，并构造

\[
h_q=\Psi^\dagger\mathcal H_q\Psi,\qquad
B^{qq'}=(\mathcal H_q\Psi)^\dagger(\mathcal H_{q'}\Psi).
\]

在线阶段只解 $r\times r$ Hermitian 问题：

\[
\left[h_0+\sum_i\theta_i h_i\right]y=Ey,
\qquad |\Psi(\theta)\rangle=\Psi y .
\]

最低 Ritz 值是相应完整扇区基态能量的变分上界。残差可在 $O(r^2)$ 代价下算出：

\[
\rho^2=\|(H-E)|\Psi(\theta)\rangle\|^2
=y^\dagger B(\theta)y-E^2.
\]

贪心算法在**有限候选点集**上选择残差最大的点作为下一个快照。论文采用中心能量平移降低 $E^2$ 相消，用两次正交化和 $\|\Psi^\dagger\Psi-I\|$ 硬门防止变分下穿，并用约化态热启动下一次完整 Lanczos，报告 1.6–1.7× 的完整求解加速（`S050–S054`）。

仿射结构还给出约化 Ritz 曲面的解析导数：

\[
\partial_iE=y^\dagger h_i y,
\qquad
\partial_i\partial_jE=
2\operatorname{Re}\sum_{n\ne0}
\frac{(y^\dagger h_i y_n)(y_n^\dagger h_jy)}{E-E_n}.
\]

在基态非简并的前提下，这使能量、有限尺寸拟合系数、$\chi=E_{3/2}/E_0$、梯度和 Hessian 都可连续计算，不再依赖网格插值或数值差分（`S055–S058`）。

### 2.3 物理验证的强弱边界

强证据：

- Ising 二维参数面在 $N=16$ 只用 28 个快照覆盖 $25\times27$ 候选网格；
- O(2) 局部二维面在 $N=13$ 用 14 个精确解生成整张能量面；较大盒子的 $N=13$ 仿真器用 54 个快照；
- O(2) 基态能量判据在不输入 CFT 数据时给出 $D_c=2.7549$，与 $N=32$ DMRG 的 2.7677 相差 0.46%；
- 附录在六个 $(L,Q)$ 扇区、$N=8$–$12$ 使用共 395 个快照，复现既有 ED 的对角 OPE 系数到 $1$–$4\times10^{-4}$。

论文自己给出的重要警告：

- 临界线/横向脊线稳健，但沿临界线选出的 $\chi$ 驻点很软；改变有限尺寸拟合阶数可使 $\chi$ 改变超过 100%，让驻点移动数个十分之一或消失（p.8–10，`S067–S076`）。
- “无 CFT 输入”只适用于基态 $\chi$ 和有效指数等特定判据；标度序参量图与附录 OPE 明确使用 bootstrap 输入。
- 论文只证明残差到谱的距离；$\rho^2/\delta$ 对**目标态**的误差界需要可靠的完整谱隙 $\delta$ 与态识别。
- 可观测量、态保真度、OPE 误差与连续参数盒的全局一致误差并未得到通用严格证书。

## 3. 与本项目的逐项对应

### 3.1 现有代码已经满足 RBM 的关键结构

普通 O(5) 路线最直接。当前代码已经保留三个参数无关项，并在每个点重组：

\[
H(U_1,h_1)=H_{\rm density}-U_1H_{\rm gradient}+h_1H_{\rm field}.
\]

证据：`dqcp_reproduction/o5_run/o5_vector_scan.jl:102–146,336–347,412–456`。这与论文的 `AffineOperator` 抽象几乎一一对应，所以不需要先实现精确 $L$。

DQCP 也精确仿射：

\[
H(U_0,V_0)=U_0H_{\rm density}+V_0H_{\rm pair},
\]

但当前 `build_workspace` 在组合后只返回 `h_terms`，没有把两个分量作为一等公民保留。证据：`dqcp_reproduction/dqcp_k_projection/dqcp_k_projection.jl:164–210`。第一步只是无物理改动地拆出、哈希并保存两个分量。

### 3.2 本项目的真正工作负载与论文不同

主线 DQCP 不是“对同一基态扇区做上千个耦合点”，而是：

- $N=6$–$10$ 的 20 个离散扇区；
- 每扇区深求 50/72 态并处理发布边界；
- 在严格简并块内 Löwdin 正交化，再投影 $L^2,C_2$；
- 构造跨扇区 $K^\dagger K$、保存复投影系数、做 projected OPE、有限尺寸轨迹与验证。

已验证 atlas 有 4284 个 level，其中 1061 个位于 $\Delta\le5.5$；这些步骤的合同见 `docs/SO5_DQCP_COMPUTATION_AND_CODE_DEVELOPMENT_NOTES_20260906.md` 与 `dqcp_full_spectrum_kk_shard_20260905_v1.jl:192–331`。

这意味着：

- 对“每个 $N$ 只有一个已调谐生产点”的深谱任务，RBM 没有足够在线查询次数来摊销离线成本；最多只剩热启动收益。
- 对未来共同耦合网格、敏感性面、独立调参、普通 O(5) 多参数扫描，RBM 才进入论文的甜区。
- 多态 Ritz 能量的变分性质不等于 SO(5) copy identity、简并子空间、$K^\dagger K$ primary 或 projected OPE 已被认证。

当前普通 O(5) 脚本的默认网格仅为 $3\times3$（`dqcp_reproduction/o5_run/o5_vector_scan.jl:38–71`），因此现有小任务也未必立刻加速；它首先是对未来稠密扫描的高价值能力，是否值得生产化必须由 Pilot A 的冷启动端到端计时决定。

### 3.3 本地块维数说明了机会，也说明了内存风险

当前 DQCP atlas 中各 $N$ 的最大 FuzzifiED 块维数为：

| $N$ | 最大块维数 |
|---:|---:|
| 6 | 1,523 |
| 7 | 15,040 |
| 8 | 163,220 |
| 9 | 1,849,466 |
| 10 | 21,794,580 |

若一参数 DQCP 仿真器保留正交基 $Q$ 及两个仿射像 $H_0Q,H_1Q$，仅这些数组在秩 $r=10$ 时约占

\[
8\,d\,r\,(p+2)\simeq4.87\ \mathrm{GiB}\quad(N=10,p=1),
\]

尚未计入 FuzzifiED 基底、算符、Lanczos 工作区、$L^2/C_2$ 或临时副本。论文代码默认预分配 `maxsnap=60`，在同一 $N=10$ 块上一开始就需要约 29.2 GiB 的 $Q+W_q$ 数组；双参数时约 39.0 GiB。因此必须按秩渐进分配/分块存储，并顺序处理扇区，不能直接照搬默认内存策略。

到 $N=11$，本项目文档估计代表性/重 sector pair 已达 $2.66\times10^8/5.31\times10^8$。即使 RBM 减少精确求解次数，它仍要存完整快照，不能单独解决当前全物化架构的 $N=11$ 内存墙。精确 $L$、矩阵自由、压缩快照或 DMRG 才可能改变这一上限。

## 4. 对物理计算的重大帮助

### 4.1 最高价值：把耦合扫描变成连续、可微的物理曲面

对普通 O(5) 的 $(U_1,h_1)$ 扫描，RBM 可以一次生成：

- 基态与若干低态的连续能量面；
- $\partial_{U_1}E=-\langle H_{\rm gradient}\rangle$、$\partial_{h_1}E=\langle H_{\rm field}\rangle$；
- Hessian、曲率主方向、软/硬方向；
- 由预投影 $G=(O\Psi)^\dagger(O\Psi)$ 得到的序参量二阶矩；
- 不依赖插值的最小值、脊线与 Newton 精修。

这对寻找 O(5) 临界线、研究 $T_4$ 各向异性附近的多临界流形，以及区分“真正的软方向”和网格插值伪影，有直接价值。

### 4.2 给 DQCP 一个独立于 current/stress 校准的诊断

现有 DQCP 的逐尺寸耦合用 $\Delta_J=2$ 定标，并以 $\Delta_{\rm stress}=3$ 调参；这是合理的 CFT 保护量校准，但不是独立预测。

论文的基态能量展开

\[
\frac{E_{\rm GS}}{N}=E_0+E_1N^{-1}+E_{3/2}N^{-3/2}+E_2N^{-2}+E_{5/2}N^{-5/2},
\qquad \chi=E_{3/2}/E_0
\]

提供一个只用基态能量的独立检查。对 DQCP 最有意义的不是把它直接升级为“新调参真理”，而是问：

- 在**同一个固定 $V/U$** 的跨 $N$ 数据上，$\chi$ 是否出现稳定驻值/脊线？
- 该位置是否随窗口单调漂移，并与 singlet 漂移、current/stress 失配或 walking 尺度相关？
- 若没有真 CFT，$\chi$ 特征是否逐尺寸变钝或移动？

这会把论文方法转化为对 pseudo-critical / walking 解释的独立有限尺寸诊断。不过当前 $N=5$–$10$ 只能组成很少的五点窗口；论文自己已经证明五项拟合的沿线驻点高度敏感。因此该结果最多标为 `finite_size_walking_candidate`，不能证明真实 DQCP 临界点。

特别禁止：把现有每个 $N$ 使用不同 tuned $V/U$ 的序列直接塞入上述固定耦合展开。那会把不同 Hamiltonian 混在同一个有限尺寸拟合中。

### 4.3 精确 $L$ 可能改变可达尺寸与态识别，但不自动解决 SO(5)

如果四味 DQCP 的 exact-$L$ 后端最终成功，它可能同时带来：

- 低 $L$ 块维数大幅下降，降低完整向量与每线程 scratch；
- 不再构造/保存大 $L^2$ 算符来事后指派角动量；
- 彻底消除不同 $L$ 近简并导致的数值混合；
- 在 $N=10$–$11$ 为深谱与多扇区任务打开新资源窗口。

但 exact $L$ 只解决空间旋转标签。它并不会自动给出 SO(5) 非阿贝尔 irrep、重数/copy 或 $K^\dagger K$ primary。初版仍需在 exact-$L$ 块中用 $C_2$、最高权、离散量子数和子空间不变量处理内部表示。

### 4.4 导数可帮助 OPE，但范围比表面看起来窄

附录展示的是由参数变形能级斜率得到的**对角 deformation OPE**。迁移到本项目时：

- $\partial_{V/U}H$、$\partial_{U_1}H$、$\partial_{h_1}H$ 对应的是具体微观变形；它们可能混合多个同量子数 CFT 标量。
- 任意 $\lambda_{\phi\phi S}$、$\lambda_{\phi\phi T}$ 或 $K$-投影 OPE 仍是跨扇区矩阵元问题，需要源/目标基、CG/相位、二点归一化、复投影系数与 cutoff closure。
- 简并态导数必须计算 $P(\partial H)P$ 的本征值/不变量，不能对任意求解器列做 Hellmann–Feynman。

所以，导数 OPE 是一个有价值的新观测通道，但不能替代现有 projected-OPE 合同。

## 5. 对代码技术的重大帮助

### 5.1 值得直接借鉴的设计

论文仓库的 `src/rbm.jl` 把约化基层抽象成：

- `AffineOperator`：一组 `H_j(x) -> H_j*x` callable 与完整维数；
- `solve(theta,k,guess)`：返回若干最低精确本征对；
- `greedy`：候选点、快照、双重正交化、残差最大化与热启动；
- `emulate` / `emulate_state`：在线小矩阵本征求解；
- 观测量 Gram 矩阵：一次完整空间算符作用，之后低维评估。

这个接口与 FuzzifiED 的 `Terms -> Operator -> OpMat -> GetEigensystem` 很容易适配，而且把“物理模型”“完整求解器”“仿真器”分离，是本项目可以直接采用的架构思想。

### 5.2 不能原样进入生产的地方

当前固定提交仍是研究代码，需要在本项目的生产合同中补齐：

1. `Emulator` 只保存投影矩阵 `A`、最终 `res` 与快照基，不保存 $B^{qq'}$。因此构建完成后不能对任意新点重新查询残差；`res` 只是最后一次有限候选网格最大值。生产版必须持久化 $B$ 并提供 `residual(em,theta)`。
2. `greedy` 本身不强制独立 held-out 精确验证；论文中的 off-snapshot gate 需要本项目显式实现为不可跳过的 validator。
3. 候选集是每维 `ncand` 的张量积，成本为 `ncand^p`。论文只实测 $p=2$；展望中的五维耦合若继续用默认 `21^5=4,084,101` 点并逐点小矩阵对角化，仍会很重。需要 sparse grid、Sobol/Latin hypercube、分层局部优化或直接最大化残差。
4. 快照和投影矩阵写死为 `Float64`，并对本征矢取 `real`。本项目 Hamiltonian ED 当前也设为 `Float64`，所以能量原型可用；但复杂相位的跨扇区 OPE 与投影层不能沿用这一假设。
5. 默认一次性预分配 `maxsnap*k` 个完整列，对 $N=10$ 不合适。应使用块增量、内存映射/分布式存储，或明确的小 `maxsnap` 与 rank gate。
6. 包要求 Julia 1.12，而本项目生产环境明确使用 Julia 1.10.12/FuzzifiED 1.3.0。直接加依赖会改变已冻结环境；更安全的是先把小型、MIT 许可的通用 RB 思想移植到独立 pilot module，或在隔离的 Julia 1.12 环境做交叉原型。
7. 当前仓库没有本项目所需的 immutable artifact identity：模型/耦合符号、仿射分量哈希、basis fingerprint、shift、候选集、snapshot solve 元数据、rank/condition、heldout、cutoff 与状态必须接入本项目现有 manifest/SHA-256 体系。

### 5.3 推荐的本地数据结构

```julia
AffineSectorModel(
    model_id, sector_labels, basis_fingerprint,
    theta_names, component_term_hashes,
    apply_components, exact_solve,
)

SnapshotSet(
    theta, state_columns, energies, exact_residuals,
    solver_metadata, identity_digest,
)

ReducedBasisArtifact(
    Q, S, A, B, spectral_shift, retained_rank,
    condition_metrics, candidate_set_hash,
    heldout_results, identity_digest,
)
```

即使实际采用正交 $Q$ 并解普通 Hermitian 问题，也建议保留原始快照重叠矩阵 $S=\Phi^\dagger\Phi$ 及其谱/条件数，便于审计近线性相关与 rank 截断。

线上输出至少区分：

- `emulated`：只有约化结果；
- `certificate_only`：残差通过，但物理态/观测量未独立验证；
- `heldout_exact`：有完整空间对照；
- `physics_accepted`：模型、态、cutoff、有限尺寸和观测量合同全部通过。

## 6. 优先级与决策

| 优先级 | 候选收益 | 论文证据 | 本地适用性 | 工程成本 | 决策 |
|---:|---|---|---|---|---|
| 1 | 现有 FuzzifiED 基底上的普通 O(5) 双参数 GS-RBM | 强 | 高 | 中低 | **立即做隔离原型** |
| 2 | 贪心残差采样、解析梯度/Hessian、连续脊线 | 强 | 高 | 中 | **与原型同时做** |
| 3 | DQCP 固定共同 $V/U$ 的基态能量/序参量面 | 中强 | 中 | 中 | **研究性试验** |
| 4 | 用约化预测热启动仍需执行的 ED | 中 | 中 | 低 | **作为附带优化** |
| 5 | 变形能级斜率与对角 response/OPE | 中 | 中 | 中高 | **通过简并/混合门后做** |
| 6 | DQCP 多态谱、$K^\dagger K$、projected-OPE RBM | 只验证较简单 O(2) | 低至中 | 高 | **暂缓** |
| 7 | 四味/六味 exact-$L$ 后端 | 对 Ising/O(2) 强 | 尚未知 | 很高 | **独立研发线，先 census/oracle** |
| 8 | 用 $\chi$ 驻点替代 DQCP 生产调参 | 论文自己指出不稳 | 低 | 中 | **不采用，只作诊断** |

## 7. 最小可证伪实施顺序

### Pilot A：普通 O(5) 现有基底的 GS-RBM（GO）

对象：`N=4` 先做 API oracle，`N=6` 做代表性双参数盒；不触碰现有生产缓存。

必须通过：

1. 随机向量上，完整 $H(U_1,h_1)$ 与仿射分量组合的相对误差 $\le10^{-12}$。
2. 至少 10 个不属于快照的精确点，验证 Ritz 变分上界、直接残差与 $B$ 公式一致。
3. 能量、保护维数与现有 tuning cost 的差不超过 $5\times10^{-4}$。
4. 解析斜率同时与 $\langle\partial_iH\rangle$ 和稳定有限差分平台一致：相对 $10^{-7}$ 或绝对 $10^{-9}$。
5. 贪心秩小于请求网格点数的一半，并在加入 crossing/边界 holdout 后仍饱和。
6. 冷启动端到端时间（含基底、投影、holdout、验证）至少快 2×，峰值内存不高于基线 1.25×。

若不满足第 5 或 6 条，就说明当前小网格没有足够摊销，停止生产化，但保留代码作为未来稠密扫描工具。

### Pilot B：简并/多态子空间（A 通过后）

先在低 $N$ 选择一个严格 SO(5) 多重态和一个已知混合的 $S'$–$\partial^2S$ 子空间。用不同随机初态和子空间内随机酉旋转，要求：

- 无序 Ritz 能量集和 $L^2/C_2$ 谱不变；
- 与精确子空间最大 principal angle $<10^{-6}$；
- OPE 子空间范数变化 $<10^{-8}$；
- cutoff 不切断简并多重态；
- 简并导数等于 $P(\partial H)P$ 的本征值。

任何列身份、OPE 或阈值在酉旋转下变化，都意味着只能把 RBM 用于基态/能量，不能接入 projected-OPE。

### Pilot C：普通 O(5) 的基态 Casimir 临界线

在共同固定的 $(U_1,h_1)$ 网格上使用 $N=4$–$9$，比较 $N=4$–$8$ 与 $N=5$–$9$ 五点窗口、四项/五项拟合和 leave-one-out。

目标是稳定的**横向脊线**，不是沿线驻点。若脊线越界、随拟合阶数消失或移动超过一个网格步，则不将其用于调参。

### Pilot D：DQCP 的 $\chi$ / walking 诊断

仅在共同固定 $V/U$ 网格上做 $N=5$–$10$，与 current/stress 失配、singlet drift、序参量和谱 walking 交叉比较。通过后仍只能标为有限尺寸候选，不得写成真实临界点。

### Pilot E：exact-$L$ 可行性（独立研发线）

1. 先做不物化基底的四味 exact-$L$ dimension census。
2. 在 $N=4,6$ 建立与现有 FuzzifiED 的完整低谱、随机 matvec、简并 projector、SO(5)/particle-hole 标签和跨扇区算符 oracle。
3. $N=8$ 做一个代表性重块的冷启动端到端 benchmark。
4. 只有时间至少快 3×、峰值内存至少降 4×，且没有丢 SO(5) copy/离散扇区，才继续扩展。

## 8. 不可跨越的物理与数值边界

- **模型隔离：** 双味 Ising、三味 O(2)、四味 DQCP、六味普通 O(5) 的 flavour、filling、符号、CG、调参与缓存都不可互换。
- **认证范围：** 小残差不是 irrep 标签、primary 判定、OPE 误差界或 CFT 证明。
- **简并：** 必须认证子空间/projector；不能认证任意求解器列。
- **有限尺寸：** 数值 RB 误差与有限尺寸/拟合模型误差必须分账。
- **固定耦合：** Casimir 有限尺寸拟合要求跨 $N$ 使用同一个微观耦合和一致的加性能量约定。
- **端到端性能：** 必须计入基底/算符构造、完整快照、投影、后处理、验证、I/O 与峰值内存；不能把小矩阵在线速度称为总体速度。
- **GPU：** 在线 $r\times r$ 稠密问题太小，不值得 GPU；真正成本仍在完整空间快照与 $H_q\Psi$。RBM 是算法压缩，可与未来 GPU/matrix-free matvec 互补，但自身不是 GPU 方案。

## 9. 最终判断

这篇论文对本项目的“重大帮助”不是一个可复制的 100× 数字，而是三层更重要的改变：

1. **计算范式改变：** 从盲目的规则网格 ED 改为残差驱动的自适应精确采样和可微代理面。
2. **物理诊断改变：** 为 O(5) 和 DQCP 提供不依赖目标 CFT 谱的基态能量/序参量临界性检查，可用来审计现有 target-assisted tuning，并研究 walking 的尺寸漂移。
3. **长期后端方向：** 证明保持 exact $L$ 的角动量耦合基可显著减小低自旋块，为突破大 $N$ 提供一条真正改变复杂度的路线；但四味/六味推广必须按新后端项目管理。

最稳妥的项目决策是：**批准 Pilot A；把 Pilot B–D 设为条件后继；exact-$L$ 只批准 dimension census 与低 $N$ oracle，不批准生产重写。**

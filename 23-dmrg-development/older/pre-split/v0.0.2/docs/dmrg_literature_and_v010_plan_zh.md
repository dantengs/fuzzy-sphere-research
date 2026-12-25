# 公开代码与论文中的大 N fuzzy-sphere DMRG 做法，及 dqcp_dmrg v0.1.0 方案

2026-10-16。只做了文献和代码调研，没有运行计算。

## 1 调研结果

| 来源 | 模型 / 填充 | 最大 N | 工具与对称性 | 站点布局 | 关键参数 |
| --- | --- | --- | --- | --- | --- |
| FuzzifiED（周正），docs 2.0.1 与两个 DMRG 教程 | Ising，2 味，每轨道 1 个费米子 | 教程 nm=12；文献中 Ising DMRG 到 N=48（Hu 等，朱伟讲义） | ITensor；QN 为 Ne、2Lz、Z2 共 3 个 | 每个费米子模一个站点，m 为外层、味为内层 | 推荐用 ITensorMPOConstruction 的 `MPO_new`；EasySweep：预热 χ 10→500，之后每轮 χ 1000→6000、每轮 10 次扫描，noise [1e-6,1e-7,0]，**cutoff 1e-9**，**单轮 ΔE<1e-6 即进入下一轮**，两轮之间 ΔE<1e-7 或实际 χ<0.9χmax 即停止，激发态投影权重 100 |
| FuzzifiED 的 SO(5)/Sp(N) 示例 | 4 味或 6 味 | — | **只有 ED，没有 DMRG 示例** | — | — |
| Dey、Herviou、Mudry、Rychkov、Läuchli，arXiv:2604.18705v4（O(2)） | 3 味，ν=1/3（每轨道 1 个费米子） | ED 到 13；DMRG 到 28（D_c 到 32） | ITensor，Abelian 量子数（附录 C；v0.0.1 报告引用：3N 个费米子站点，χ 最高 3072，加权投影选激发态，宇称事后测量） | 3N 个站点 | 本次 arXiv 页面都抓不到附录正文；没有找到公开代码，补充材料只有数据表 |
| Läuchli、Herviou、Wilhelm、Rychkov，arXiv:2504.00842（Ising） | 2 味，每轨道 1 个费米子 | ED 到 18；MPS 到 32 | 自写代码加 ITensor MPS（附录 E.2，正文没抓到） | — | 论文明确说没有用 FuzzifiED |
| **Chen、Zhang、Wang、Sun、Meng，PRL 132, 246503（arXiv:2307.05307）** | **与本项目同一类：4 味 SO(5) fuzzy sphere，半填充** | **16** | **QSpace，SU(2)_spin × U(1)_charge × U(1)_Lz（非 Abelian）** | **每个轨道拆成两个 4 维站点**（每个 valley 一个站点，站点内是自旋双重态），链长 2N，两站点更新 | 最多保留 **4096 个 SU(2) 多重态（约 12000 个 U(1) 态）**，截断误差 ≤5e-5；没有找到公开代码 |
| He & Zhu 综述，arXiv:2607.01310 | — | — | 展望中明确建议 ED/DMRG 引入非 Abelian 量子数 | — | — |

## 2 对 v0.0.1 雏形的结论

1. 用 ITensor 加纯 U(1) 量子数做到大 N 的公开工作，都是**每轨道 1 个费米子的 2–3 味模型**（Ising、O(2)）。本项目是 4 味半填充，每个轨道的局域 Fock 空间和纠缠都大得多。
2. 唯一做过同类 4 味 SO(5) 大 N DMRG 的 Chen 等，用的是 **QSpace 加 SU(2) 非 Abelian 对称性**，并把每个轨道拆成两个 d=4 站点。即便如此，N=16 也需要约 12000 个 U(1) 等效态，而且他们的精度（截断误差 5e-5）远低于本项目要求的 Δ 误差 1e-4。v0.0.1 在 N=8、χ=3072 时真空能量仍差 1.6e-3，和这个量级是一致的：**U(1)-only ITensor 路线在 4 味模型上原则上走不远，不只是调参问题。**
3. v0.0.1 本身也偏离了 FuzzifiED 的做法，可以直接修正，但修正后仍改变不了第 1、2 点：
   - cutoff 1e-12（FuzzifiED 用 1e-9），χ 总是被顶满；
   - 平台阈值 1e-10（FuzzifiED 每轮 1e-6、两轮之间 1e-7），每阶段都跑满 20 轮；
   - 没有用 `MPO_new`；
   - 每个费米子模一个站点（4N 个站点），不是 Chen 等的拆分轨道（2N 个站点）。
4. 锁定的 ITensors 0.9.30 已经没有 `combine_contract`，v0.0.2 文档中的那一项作废。

## 3 v0.1.0 方案：block2 自旋适配 DMRG（SU(2) × U(1)_N × U(1)_Lz）

### 3.1 为什么选 block2

- block2（Zhai、Chan 等）是成熟的开源 C++/Python DMRG，`pip install block2` 即可安装，支持 OpenMP 与 MPI（block2-mpi）。
- `SymmetryTypes.SAnySU2LZ` 的文档原文是 "U(1) x SU(2) x U(1)[Lz]"。也就是说，Chen 等用的同一组对称性（SU(2) 非 Abelian、粒子数、Lz）**不需要自己写张量代码**。
- 哈密顿量以自旋无关积分 h1e、g2e 输入（`get_qc_mpo`），MPO 用 FastBipartite 算法构造；激发态用 `proj_weights` 能量平移投影；内存不够时可以把环境写到磁盘。

### 3.2 映射关系（已对照本地 FuzzifiED 源码核对）

- **空间轨道**取 p=(m, 段)，段 A=(1,3)、B=(2,4)，与 Tcc 的 2+2 分段一致，共 2N 个，顺序为 m 外层、段内层。这正好对应 Chen 等"每轨道拆两站点"的布局。
- **自旋**取 ↑={1,2}、↓={3,4}，块对称性就是 SU(2)_A×SU(2)_B 的对角子群。
- **H 在对角 SU(2) 下不变。**
  - 密度项具有 SU(4) 不变性。
  - 配对项：`GetPairIntTerms` 中 mat_a[1,3]=mat_a[2,4]=1，mat_b=mat_aᵀ，对应 c†_{A↑}c†_{A↓} 与 c†_{B↑}c†_{B↓}。V0 接触项的轨道系数对 (m1,m2) 对称，所以两者都是自旋单态。
  - 由 Schur–Weyl 对偶，任何 SU(2) 不变的二体算符都能写成 E_pq E_rs 的组合，因此 H、L²、C2 都能写成自旋无关的 g2e。
- **orb_sym** 取每个空间轨道的 2m−(N−1)（整数），目标 pg_irrep=2Lz。
- **目标态**：

  | 目标 | 2S（对角 SU(2) 自旋） | 2Lz | 是否需要惩罚 |
  | --- | --- | --- | --- |
  | vacuum | 0 | 0 | 不需要 |
  | V | 2 | 0 | 不需要，V 在 (½,½) 中，是最低的 S=1 态 |
  | T14 | 4 | 0 | 不需要，T14 含 (1,1)，是最低的 S=2 态 |
  | S | 0 | 0 | 需要 C2 惩罚（V、T14 都有 S=0 分量），再加真空投影 |
  | current | 由伴随表示决定 | 2 | 需逐一核对 |
  | stress | 0 | 4 | 需逐一核对 |

  V、T14 不用惩罚就能选出来，比 v0.0.1 简单。

### 3.3 实施步骤

1. **积分导出与门槛（Julia，现有环境）**
   - 从 FuzzifiED Terms（H、L²、C2）按上面的映射抽取 h1e、g2e。
   - 再展开回自旋轨道 Terms，与原 Terms 逐项比较，系数差 ≤1e-12 才算通过（做法同 tcc_bridge_gate）。
   - 输出 npz/FCIDUMP 和 orb_sym。
2. **block2 驱动（Python，Linux 集群或 WSL；block2 没有 Windows 原生 wheel）**
   - SAnySU2LZ、FastBipartite；
   - χ 按 SU(2) 多重态分阶段增大，每轮 ΔE<1e-6 即进入下一轮；
   - 记录截断误差，对能量做截断误差外推；
   - 测量 L²、C2，S 态用 proj_weights。
3. **正确性验证**：N=4–6 对比 oracle 和 Tcc；N=8 对比 Tcc ED（g=0.9 时 E0=11.196436352935）。
4. **标度测试，用来做决策**：在 Tcc 的 g*(N) 下算 N=8、10、12 的真空，对比 Tcc 的 N10–N12 能量，记录所需 χ_SU2 和耗时，外推 N=14–16 的代价。只有在 N≥13 可行时才继续。
5. **再进一步**：用 block2 的 SAny 自定义群同时做 SU(2)_A×SU(2)_B（文档说对非 Abelian 的支持"有限"，需要试），或转 QSpace。

### 3.4 风险

- block2 的 LZ 模式原本面向双原子分子，fuzzy sphere 中 |Lz| 的取值范围更大，需要实测。
- 自旋无关映射对 C2 中混合 A、B 的生成元是否完全成立，要靠第 1 步的门槛验证。
- block2 要在 Linux 上跑，本地需要 WSL；正式计算建议上集群（需要用户另行授权）。

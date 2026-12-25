# Fuzzy Sphere 计算优化：开发状态全记录（2026-09-16 晚）

本文档汇总当前开发进度、全部测试细节、开发历史与待完成事项。
权威仓库：`X:\research\fuzzy-sphere-physics-core-kimi`，分支
`codex/fuzzy-sphere-physics-core-kimi`。集群：`cluster-example`
（`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914`）。

---

## 1. 当前状态一句话

根治层内存治理（arena）与 SO(5) 味道压缩（Phase 1a/1b）已完成代码与本地验证，
N=10 集群验收作业运行中（内存判据已实质通过）；下一合并批次
（B1 lazy 内核 + A1 核心包上提 + A2 任务数上限 + A3 批量 apply!）
**已写未测未提交**，B1 尚未开工。

## 2. 开发历史（按轮次）

### 2.1 第一轮：双模型重构与共享内存并行（2026-09-14/15，报告已归档）
- 以数学函数为单元迁移 O5/DQCP 到公共物理核心包，独立 Fock 构造做正确性对照。
- O5 装配并行、DQCP 作用并行、块矩阵作用、求解器工作区复用、可选块正交化。
- 23 配置 69 次求解全部一致；O5 N8 装配 32 核新旧比 4.273×；DQCP N9 三态 32 核 3.742×。
- 发现 128/256 核明显回退；NUMA/GC8 对照无效。用户要求暂停，结果归档。

### 2.2 回退根因分析（2026-09-15，`analysis_128_256_regression_20260915.md`）
- 证据定量吻合双机制：**O5 装配 = 270 GB 分配 churn 下的 STW GC 自旋放大**
  （`cpu ≈ 有用功 + T × gc_seconds`，高核段系数 0.74–0.95）；
  **DQCP/O5 ED = 每 matvec 5 个 fork-join 屏障 + 任务数随核数无界增长**
  （wall ∝ T^2.8）。128 核（单 socket）即退化 ⇒ 与 NUMA 无关。

### 2.3 Round-2：运维层 + 结构层（2026-09-15/16，提交 4b56670/8eec39d 等）
- B1 阶段边界 GC.gc(true)、B2 共享预填（64 锁分片、并发上限 8）、
  B3 流式 CSC 输出；MALLOC_CONF/heap-hint/gcthreads 运维层。
- N=8 四扇区完整流程 17.3×（作业 2400，779 s/32 核）；
  O5 装配分配 250→9.1 GiB（Dewey 路线）；DQCP prepare 208→56 s。
- **N=10 冒烟（作业 2407）：装配 churn 1.35 TB、峰值 RSS 497 GiB，超 epyc
  （376 GiB）——运维/结构层只能缓解，催生根治层。**

### 2.4 N=10 round-2 四扇区编排（2026-09-16 凌晨，提交 9db82b4）
- `experiments/n10_stages.jl`：4 扇区并行 + 锚点依赖 + 分析重放；
  N=4 分阶段与单进程对照一致到 ~1e-15（作业 2410/2411）。
- 实测改写提交方案：scalar 497 GiB 为结构性活跃数据，中性三扇区改排
  1.5 TB 节点串行（作业 2413–2419），vector 2414 实测 498.5 GiB OOM。

### 2.5 根治层：装配 arena 化（2026-09-16，提交 a2f739b）
- Pauli 子智能体落盘（round3_dev/patch1+patch2），本线程完成验证与提交。
- `models/O5Vector/src/arena.jl`：每 worker ColumnArena，`fill_columns!`
  内核直接产出规范 CSC（k-way merge 求和重复项、|v|>1e-13），
  消除三元组向量 + per-block sparse()/droptol!；node_factor/索引表去闭包。

### 2.6 SO(5) 味道压缩（2026-09-16，Phase 1a/1b）
- 物理：model_terms 三项均为 SO(5) 味道单态 ⇒ 任意耦合下对称性精确。
  (q1,q2)=(0,0) 零权空间混有所有含零权表示的零权态，对标量谱是纯冗余。
- **实测压缩因子（C2 零空间计数，b6ddd71）**：

  | N | 中性 L=0 | 单态 | 因子 | 带电 L=0 | vector | 因子 |
  |---|---|---|---|---|---|---|
  | 6 | 284 | 22 | 12.9× | 189 | 21 | 9.0× |
  | 7 | 1,456 | 45 | 32.4× | 1,251 | 89 | 14.1× |
  | 8 | 10,442 | 209 | **50.0×** | 8,285 | 371 | 22.3× |

  因子随 N 增长；N=10 中性 619,436 → 预计单态 3,000–6,000。
- Phase 1a（bf86cde）：根算符数值推导（ad_Q 联合对角化，免符号约定）+
  C2 Casimir 本征子空间 + 升算符零空间交叉验证 + `prepare_flavour_hw`。
- Phase 1b（81ac71b）：Chebyshev 滤波迭代提取（探针估计 + Gram 谱截断 +
  Ritz 纯化）+ SubspaceAction（ED 不形成 W†HW）。W 实测稠密（43–69% nnz）。
- 合并设计（62f8b28）：Phase 1c（KK/OPE 压缩管线）× Phase 3（lazy action）
  × fork-join 治理，共享同一 matvec 内核。

## 3. 测试细节（全部验证记录）

### 3.1 arena 验收（本地，Julia 1.11.7，提交 a2f739b 前）
- 完整回归 **470/470**（含独立 Fock oracle 33 项）；串并行装配 **87/87**。
- 对 HEAD 基线（B3）逐位对照：N=4/5 × 5 扇区 × 串/并行 80 个矩阵，
  **结构（colptr/rowval）100% 一致；43/80 值逐位相同，其余最大相对差
  6.8e-16**（重复项求和顺序差异，与基线串/并行间原存在差异同类）。
- 分配量（N=7 L=1 装配）：串行 1625→1037 MB（-36%），并行 2177→1601 MB（-26%）。
- 方法学注意：基线串行 vs 并行原本就不是逐位一致（per-block sparse 求和序），
  故验收标准为结构一致 + 值 ≤1 ulp + 物理测试通过。

### 3.2 味道 HW 验证（Phase 1a，bf86cde 前，N=4–8 中性+带电全 PASS）
- 两种独立构造（C2 本征子空间 vs 升算符零空间）维数处处一致
  （N=8：209 单态 / 371 vector）；
- ||E·W|| ≤ 1.4e-14；W†W=I 到 7e-14；
- 压缩 H(θ) 谱逐本征值包含于全扇区谱，最大偏差 8e-14；
- 根矩阵 [Qi,R]=αiR 到 1e-12；回归 **544/544**（470+74 新增）。
- 教训：首版用 naive `matrix_unit(dst,src)` 当升算符失败（||EW||~0.2，
  E 零空间偏大）——so(5) 的复化代数元素是反对称组合，根向量必须在
  等向基下对 ad_Q 对角化数值推导。

### 3.3 迭代 W 验证（Phase 1b，81ac71b 前，N=6/7/8 全 PASS）
- 迭代 vs 稠密：维数完全一致；子空间误差 ≤ 2e-14；||EW|| ≤ 7e-13；
- 子空间 ED（SubspaceAction）vs 稠密压缩 ED：≤ 2.6e-15；
- 探针估计准确度：21/48/86/211 vs 真值 22/45/89/209；
- 滤波器开发中修复的三个 bug：缺 T_d(xc) 归一化、探针量纲
  （高斯列未归一，E||Px||²=r 而非 r/n）、div 非中缀。
- 本地 N=6 冒烟（驱动 compressed_sector.jl）：E0=0.2441643761187264，
  C2 期望偏差 4.3e-14，subspace_err 6.2e-14。

### 3.4 集群战役（compressed_20260916 部署，8aa5766）
- 集群 N=6 冒烟：能量与本地一致到 1e-15，子空间误差 2.2e-16。
- **甜区重测（2441，已完成，O5 N8 三态 ED 中位数，对照旧 v1）**：

  | 核数 | 旧 v1/s | arena/s | 判读 |
  |---|---|---|---|
  | 1 | 0.460 | 0.466 | 不变 |
  | 8 | 0.206 | 0.187 | 略好 |
  | 16 | 0.166 | 0.162 | 甜区 |
  | 32 | 0.155 | 0.172 | 持平 |
  | 64 | 0.147 | 0.148 | ED 最快 |
  | 128 | 1.193 | 1.194 | 回退依旧 |
  | 256 | 6.607 | 6.245 | 回退依旧 |

  结论：GC 自旋放大（装配侧）已被 arena 根治；ED 高核回退主因是
  fork-join 屏障（未动），原样保留——双机制模型被干净分离。
  注意：baseline 行失败一次（旧代码读不了含 arenas 字段的新 dataset
  JLS）——checkpoint 格式需要版本化（列入待办 A7）。
- **N=9 对照（2438 首次，死于运维 OOM）**：脚本漏 `--mem=0`，cgroup
  默认限额在 46 GiB 处 OOM-kill（1.5 TB 节点上）。死前已完成核心内容：
  扇区 75,622 维、装配 265.8 s（GC 15.6 s）、压缩空间 12 单态本征值、
  C2 期望偏差 9.3e-14。已补 `--mem=0` 重提（2442，运行中）。
- **N=10 验收（2439，运行中，已 3h13m）**：装配 1183.9 s（旧 1361 s，-13%）、
  GC 50.2 s、滤波阶段峰值 RSS 265 GiB（**< 376 GiB 预算，主判据已实质通过**）。
  滤波耗时超出 30–60 min 预估（C2 更密/块更大所致），仍正常推进。

## 4. 在跑集群作业（2026-09-16 晚）

| 作业 | ID | 节点 | 内容 | 状态 |
|---|---|---|---|---|
| n10_scalar | 2439 | example-node-384-3 | N=10 中性 L=0 压缩流程验收 | 滤波/ED 阶段 |
| n9_check | 2442 | example-node-1536-0 | N=9 中性+带电 迭代 vs 稠密对照 | 中性稠密段/带电 |

另有 SimBootJob ×3（1837/1306/2435，他项目，占 epyc9755-[0-2]）。

## 5. 待完成事项（按优先级）

### 5.1 进行中：B1+A1+A2+A3 合并批次（**已写未测未提交**）
工作树现状（未提交）：
- `packages/FuzzySphereCore/src/filter.jl`（新，A1）：模型无关
  `chebyshev_subspace`（自 O5Vector 上提+泛化）；
- `operators.jl`（A2）：RowSparseAction 默认 `workers=min(nthreads,64)`；
- `projection.jl`（A3）：IsometryAction 批量 apply!（每侧一次 GEMM，
  块 Krylov 下省 ~width× 的 W 读取）；
- `FuzzySphereCore.jl`：注册 filter.jl 与导出。
**待做**：
1. O5Vector `flavor_hw_iter.jl` 瘦身：删除本地 SubspaceAction 与滤波器副本，
   SubspaceAction(parent,W) → IsometryAction(parent,W)（核心包已有同构体），
   flavour_hw_isometry_iter 改为 chebyshev_subspace 的薄包装；
2. 全回归 + 迭代对照重跑（验证上提无回归）后提交 A1–A3；
3. B1 `models/O5Vector/src/lazy_action.jl`（未开工）：LazyO5Action 共享
   fill_columns! 内核（物化=CSC 写出，lazy=axpy 进 y）、单并行区域、
   worker≤64、每 worker y 工作区 + 归约；N=4/5/6 全扇区逐位/容差校验
   + N=8/9/10 matvec 计时；决策点：lazy 比物化慢 >5× 则 N=10 保留物化。
4. `results/o5_conformal.toml` 工作树改动是测试副产物（1e-15 量级差异），
   提交前恢复。

### 5.2 Phase 1c：KK/OPE 管线接入压缩基底（设计 62f8b28 §5）
- 1c-a：compressed_sector.jl 输出改 schema（basis="flavour_hw"、W checkpoint、
  filter 元数据）；1c-b：N=4 四扇区 KK/OPE 端到端对照（阈值 1e-15）；
  1c-c：N=10 四扇区完整重跑（依赖 B1 的 lazy 矩阵元）。

### 5.3 Phase 3 收尾：lazy 甜区复测
- B1 落地后重测 1–256 核 ED scaling；验收：128 核 ≤ 2× 64 核、
  256 核 ≤ 4×（当前 8×/42×）。DQCP 侧 5 区域合并（C1）沿用同一
  单区域模式，另行排期。

### 5.4 增强与远期
- A4 块正交化 `:auto` 边界用压缩基底数据重评；A5 Jacobi 预条件（收益待测）；
- A6 自动核数选择落地（设计已有，甜区两轮数据支撑）；
- A7 checkpoint 格式版本化（本次 baseline JLS 破坏的教训）；
- B3 中性扇区实数化（ComplexF64→Float64，存储减半）；
- B4 任意不可约表示 HW（Casimir 简并用升算符零空间消歧，机制已有）；
- B5 N=11+ 的 W 问题：稠密 W ~700 GB 不可行 ⇒ 无 W 多项式投影 ED 或
  味道适配基底（深重构）；等 N=10 实测单态维数后评估；
- N=12 L=1+ 基底流式/分块生成（用压缩后实测维数重估必要性）。

## 6. 关键文件索引

| 路径 | 内容 |
|---|---|
| `models/O5Vector/src/arena.jl` | 装配 arena（a2f739b） |
| `models/O5Vector/src/flavor_hw.jl` | 根算符 + 稠密 HW + 压缩 prepare（bf86cde） |
| `models/O5Vector/src/flavor_hw_iter.jl` | 迭代 W + SubspaceAction（81ac71b，待瘦身） |
| `packages/FuzzySphereCore/src/filter.jl` | 通用 Chebyshev 子空间提取（未提交） |
| `experiments/compressed_sector.jl` | 压缩扇区生产驱动 run/check（b78f656） |
| `experiments/measure_so5_singlets.jl` | C2 零空间计数（b6ddd71） |
| `cluster/compressed_n10_scalar.sbatch` / `compressed_n9_check.sbatch` | 战役脚本（8aa5766+） |
| `docs/so5-flavor-compression-20260916.md` | 味道压缩测量与验证记录 |
| `docs/design-compressed-lazy-20260916.md` | Phase 1c+3 合并设计 |
| `docs/optimization-next.md` | 根治层路线（四条）原始定义 |
| 集群 `results/compressed_20260916/` | 甜区（已完成）、N=9、N=10 结果 |

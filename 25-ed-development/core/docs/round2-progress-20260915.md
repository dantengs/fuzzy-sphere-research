# Round-2 工作进展记录（2026-09-15）

## 1. 任务来源

用户指令（承接 round-1 收尾后的优化清单）：

- **实现**（两个子智能体）：① O5 装配 GC 治理（v1/v2 实测装配套计分配 ~250 GiB、GC 约占装配墙钟一半）；② DQCP 串行 prepare 并行化（N=9 prepare 8 核 230 s，未吃到 ED 的 15 倍加速）。
- **验证**：① 优化后代码重跑 O5 N8 四扇区完整流程（旧版 13978 s / 8 GiB）；② 更大 N 的内存外推评估。

## 2. 执行过程

- 按 kimi-project-orchestrator 路由两个实现工人（kimi-for-coding/high）：**Dewey**（O5，写入范围 `models/O5Vector/`）、**Meitner**（DQCP，写入范围 `models/SO5DQCP/`），写入域不相交。
- 两工人完成代码编辑后触发 Kimi 5 小时配额上限（403）中断；按 skill 降级条款由主对话接管验证与收尾，并如实记录此限制。
- 中间插曲：验证作业 2397 因辅助脚本放在登录节点 /tmp（计算节点不可见）失败；改放 NFS 部署目录后 2398 成功。**后续所有测试计算一律 sbatch 提交计算节点**（用户明确要求）。

## 3. 代码改动（未提交，工作区状态）

| 文件 | 改动要点 |
|---|---|
| `models/O5Vector/src/exact_l.jl` | 全类型化缓存/键（`_RMECache`、`_IndexTable`、`_ChannelWork` 定长填充元组消装箱）；JW 符号改位掩码；串行 `assemble` 与并行内核合一；块拼接 sizehint! + 原地列偏移 |
| `models/SO5DQCP/src/channels.jl` | `four_channels` 按 n1 分槽并行（末排序保证核数无关顺序）；`cluster_pair_create` 64 分片全局缓存 |
| `models/SO5DQCP/src/tower.jl` | `_cached_compute` 线程安全缓存原语（锁外计算、锁内插入，重复计算产出相同字节）；各塔缓存独立锁 |
| `models/SO5DQCP/src/symmetry.jl` | `orbit_isometry` 各轨道投影/本征分解并行，compact 偏移按原序后赋；`generator_action` 并行 + `angular_overlap` 缓存 |
| `models/SO5DQCP/src/transitions.jl` | `cluster_transition_tables` 按态并行、按原序合并（Dict 内容与插入序不变） |

## 4. 验证结果（作业 2398，example-node-384-4，results/round2_verification_20260915/）

### 4.1 测试套件（round2 部署全量，8 线程）

- runtests.jl 主套件 **155/155**；模块套件：o5_exact_l 95/95、dqcp_exact_l 55/55、small-N Fock 33/33、SO5 tensors 50/50、其余 6/6、7/7、32/32、28/28——全过。
- 独立套件：o5_parallel_assembly **87/87**、block_actions 20+24、block_orthogonalization 4+32+4、dqcp_parallel_action **27974/27974**、o5_operator_checkpoint 62/62——全过。

### 4.2 O5 N=8 L=0 装配 A/B（目标：GC 治理）✅ 显著达标

| 运行 | 墙钟 | GC 时间 | 累计分配 |
|---|---|---|---|
| 旧版（v2）16 核 | 61.6 s | 21.3 s | **250.3 GiB** |
| 新版 16 核 | **22.3 s（2.8×）** | **1.06 s（20×↓）** | **9.12 GiB（27×↓）** |
| 新版 1 核 | 21.0 s | 1.23 s | 5.97 GiB |

- 串行装配从旧版 ~240 s 降至 **21 s（约 11.5×）**；分配量目标 <25 GiB 达成（9.1 GiB）。
- 物理一致性：H₁/H₂/C² 结构（colptr/rowval）逐位相同，数值最大差 ≤ 8.9e-16（2–4 ulp，三元组求和顺序所致），C² 逐位相同。注：工人原验收口径「逐位不变」实际达到「ulp 级一致」，判定物理等价。

### 4.3 DQCP N=9 prepare A/B（目标：并行化）⚠️ 部分达标

| 运行 | sector 构建 | isometry | H | 累计分配 | 合计 |
|---|---|---|---|---|---|
| 旧版 8 核 | 113.7 s | 93.9 s | 0.66 s | 131.7 GiB | ~208 s |
| 新版 8 核 | **20.9 s（5.4×）** | **190.8 s（回退 2×）** | 0.61 s | **17.2 GiB（7.7×↓）** | ~212 s |
| 新版 1 核 | 26.9 s | **38.4 s** | 0.61 s | 17.5 GiB | ~66 s |

- 物理一致性：新旧 dataset 重建 H 的作用差 **maxdiff = 0.0**（逐位一致），维度相同；dataset 序列化字节有差异（内部缓存态顺序），物理无关。
- **遗留问题与最终处置（2026-09-16 已解决）**：`compact_isometry` 并行回退。剖析（作业 2405，1/2/4 线程扫描）显示 `generator_action` 墙钟随线程数**线性恶化**（10.5→21.1→39.8 s），单锁分片修复无效（173.8 s），判定该循环并行化本身有害；改为**串行 + 保留 angular_overlap 缓存**（`orbit_isometry` 维持并行，其本身随核数略降）。修复后 N=9 prepare @8 核（作业 2406）：sector 17.8 s + iso **37.3 s** + H 0.6 s ≈ **56 s**（旧版 208 s，3.7×），H 作用逐位一致，dqcp 测试 27974/27974。代码已提交 `4a17961`。

## 5. 大 N 内存外推（已完成初版）

`docs/memory-extrapolation-20260915.md`：维数实测 N=8→9→10 约 ×7.2–8.3；O5 worker 私有缓存随核数亚线性（N=8 下 256 核仅 +3.6 GiB）；N=9 预测 13–20 GiB、N=10 预测 95–150 GiB（<376 GiB 上限，可行但缓存项是主要不确定来源）。建议 N=9 实测校准后再规划 N=10。

## 6. 部署与产物位置

- 集群部署：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915/`（depot 符号链接复用 v2）
- 验证结果：`results/round2_verification_20260915/`（含 COMPLETE）
- 相关文档：`docs/v2-cluster-comparison-20260915.md`、`docs/analysis_128_256_regression_20260915.md`、`docs/design_auto_core_selection_20260915.md`

## 7. 验证完成情况（2026-09-16 更新）

1. ✅ DQCP prepare 修复复测：8 核 56 s（作业 2406）；
2. ✅ 代码提交：`4a17961`；
3. ✅ **O5 N8 四扇区完整流程重跑**（作业 2400，32 核，example-node-384-3）：**807 s / 峰值 11.27 GiB**（旧版 13927 s / 8.08 GiB / 8 核，**17.3× 加速**）。物理量全部复现：α=20.991368877406718（旧 ...06668，Δ~5e-14）、ΔS=1.597656488745361（Δ~2e-14）、OPE 0.2947338263930554（Δ~1.4e-15）、投影 gap/fidelity 一致；
4. ✅ **N=9 内存实测**（作业 2402）：prepare 27.3 s/0.66 GiB；16 核 125.6 s/**28.8 GiB**；64 核 213.0 s/**30.7 GiB**。实测高于外推（13–20 GiB）约 1.5×——基座数据比估计大，worker 缓存非主因（16→64 核 RSS 仅 +1.9 GiB）；N=10 预计 ~150–250 GiB，仍在 376 GiB 内。64 核比 16 核慢（213 vs 126 s），N=9 甜区 ≤16 核；
5. 🔄 N=10 全流程：子智能体设计提交中（作业 2407 冒烟已在跑）。

## 8. 追加：B2/B3 结构层内存治理（2026-09-16，Lagrange，commit 8eec39d）

- **B2 共享预填**：worker 私有 Dict + 合并 → 64 分片加锁共享缓存（并发封顶 8），预填活跃内存不再随 worker 数增长。
- **B3 流式装配**：列块算完立即压成 CSC 并释放三元组，最后拼接 colptr/rowval/nzval——装配峰值从「全量三元组」（N=10 估 50–100 GiB）降到接近 H 本体。
- 验收：测试 95/87/33/62 全过；N=6/N=8 与改前一致（struct 相同、nzval ≤6.7e-16）；N=8 装配分配 9.12→8.87 GiB、RSS 1.84→1.53 GiB、墙钟持平。证据在集群 results/b2b3_round3_20260916/。
- 作业链 2424–2427（stress/descendant/vector/analysis）启动时将自动加载此代码；另已加 MALLOC_CONF 页归还调优（jemalloc 5 秒归还闲置页）。
- scalar（2413）运行时满 10.4h/12h 时限，存在超时风险；若被杀需重交并顺延全链。

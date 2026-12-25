# 共用算法 · GPU · 多节点 · 学习 · AI 详尽交接

资料基线：2026-10-23；整理完成：2026-10-24（Asia/Shanghai）。文档版本：research-register/1.0。
本文件由主代理综合本地原始报告与 Astra 6 high 证据审计形成；只整理既有研究，不代表新执行物理计算或实时集群查询。

本分支人类报告（历史目录） · AI 总交接（历史目录） · 证据哈希清单（历史目录）

## 接手目标与结论边界

本章的研究对象是计算方法和复现基础设施。每个性能数字必须保留模型、N/块、维数、硬件/runtime、线程、精度和计时范围；不能与不同工作负载拼成统一加速倍数。xnode本地通过不是MPI/IB生产验收；RBM保护量收益不等于完整本征基通过。

证据等级以各审计开头的定义为准：直接读到结果/源码与重跑数值计算是两件事；有保存态、solver 完成、有限窗完整、物理身份与连续极限分别报告。后续任务的实际执行范围由用户授权确定，本报告中的建议不会自行触发新作业。

下文嵌入可独立阅读的详细审计，保留公式、来源、模型/扫描方案、版本、失败、复跑入口与待办。原始绝对路径优先；若复制到别的设备，请先映射项目根目录。

# 工程、GPU 与技术学习证据审计

审计日期：2026-10-23（Asia/Shanghai）。范围：fuzzy sphere × GPU（历史目录）、fuzzy sphere技术学习（历史目录），以及 fuzzy sphere计算优化（历史目录） 的 README、docs、benchmarks、bench_so5_n10_256、xnode 与相关交付/复审证据。此次只读取本地文件；没有联网、连接集群、提交作业、重跑物理计算或改动源代码。唯一执行的验证为只读 Python 回执检查：`verify_n10_matvec.py receipt-2855.toml`，退出码 0。未发现所读目标路径适用的 AGENTS.md；依赖、运行时、Git 内部及临时目录未作为研究成果审计。未完整扫描/重新验算每个历史分支，所有“已完成”均限定到明确版本、运行和覆盖范围。

## 1. 给人的结论

工程成果可以分成四组：已有可复用的单机 CPU 核心与精确角动量压缩；有明确收益及反例的多核优化；已在本地 RTX 4070 实现的普通六味 O(5) 原生 exact-L full-H CUDA 路线；以及尚待真实 MPI/IB 生产验收的跨节点原型。技术学习目录不仅有文献整理，还保留 RBM、warm-start、双语论文阅读器和可复核运行结果。

最值得保留的定量结果是：N9 compact action 从 547.34 ms 降到 134.17 ms（4 线程）；N10 最大块 matvec 的 64-worker 中位数为 183.45 ms，相对 1 worker 为 23.45 倍；GPU 原生 exact-L 在 N8 的自身新旧算法对比中总 compute 从 96.95 s 降为 20.75 s、进程 CUDA pool 从 5,621.83 MiB 降为 89.99 MiB。它们是三种不同任务和口径，不能合并成一个“项目总加速倍数”。[S01–S05]

GPU 已完成 N9 `00p,L=0` full-H 本地求解，但这不是 N9 全扇区生产谱，也没有证明 GPU 后端普遍优于 CPU。xnode 已通过本地双 OS 进程求解，但没有实际 MPI、IB、N11/N12 求解验收。旧 v0.7.0 的“生产就绪”声明被独立复审否定；这项结论只约束当时源码，不能直接套在后来 Zhou/Tcc 上。[S06–S10]

## 2. 证据分级

| 等级 | 本审计含义 | 可支持的强度 |
|---|---|---|
| A | 已读取结构化回执/原始日志/数表；个别还执行只读一致性检查 | 证明文件确有相应运行数据与状态；不等于本次重新独立计算 |
| B | 已读取有日期的实施报告、独立复审或人工验证汇总，尚未逐条重放其原始数据 | 可作为历史已验证记录，必须带原范围/日期；不提升为当前版本认证 |
| C | 实现说明、研究计划、准备脚本或推算 | 只能证明设计/准备存在，不能证明已运行、成功或性能达标 |

有冲突时优先具体运行 payload 与回执，再看对应独立验收，最后才看 README/状态文字；数值成功、完整谱窗、态身份、CFT 解释与性能胜出分别判断。

## 3. CPU 工程成果与性能边界

### 3.1 2026-09-14 公共核心重构：有实测的可复用资产

`FuzzySphereCore` 统一 action、谱求解、缓存、RBM、矩阵元和简并子空间对齐；四味 SO5DQCP 与六味 O5Vector 独立定义 Hamiltonian。直接读取的 `validation.log` 为 **153/153**，45.8 s，不含 Julia/包加载。N9 完整计算另有 TOML，未被小测试计数覆盖。[A；S01–S03]

| 任务与条件 | 历史实测 | 允许结论 |
|---|---|---|
| DQCP N9、L=0、C+W+++，213,944→14,238 维；Julia 1.11.7，4 Julia 线程、BLAS=1；7 次热 action 中位数 | donor 547.3378 ms；新串行 253.1559 ms；新 4 线程 134.1686 ms；donor→新 4 线程约 4.08 倍；作用误差 2.7466e-15 | action 优化有效；不是全 ED 的 4.08 倍 |
| 同一 action | 旧每次分配 1,020,478,360 B；新串行 0 B；新并行 3,424 B | 消除热路径分配；不是进程 RSS 降为零 |
| N9 build→compact→solve，前三态 | 130.659+54.557+32.655 s，总计 218.445 s；248 action、55 iteration；最大能量差 6.75e-14 | 真实完整入口跑通前三态；回执明确 `complete_spectrum=false`、无完整 SO(5) 标签认证 |
| 12 个 N6/N8 独立任务、4 worker、BLAS=1，三批，基底预构造同等排除 | 固定波次 10.6534 s，动态队列 4.0146 s（中位数），2.6537 倍；能量相等 | 批次调度收益；不是单块线程扩展 |

这批 TOML 没有完整 CPU 型号字段，不能仅因是本地目录就把后续 Ryzen/集群硬件条件补写到该批。源代码/历史 donor 的身份与运行输出应一起复用。早期公共核心 README 当前仍叙述这条 9/14 支线，不能作为整个 10 月工程的全局状态页。[S01–S03]

### 3.2 N10 256 核实验确实完成：64 worker 最佳

虽然 `bench_so5_n10_256/README.md` 首句写“prepared experiment, not submitted”，同目录有 Job **2855** 完整回执和日志。2026-09-23 14:40:42–14:44:01 UTC，在 `example-node-384-4.cluster.home.arpa` 执行，256 个物理核（双路各 128；从 512 逻辑 CPU 筛选）、Julia 1.11.7、BLAS=1、build_workers=16。模型 N10、Ne20、U1、g0.9437、`H=H_nn-g*H_pair`，块 `(sA,sB,L)=(1,1,2)`，D=1,934,848，692 channels、21 sectors；无 C 字符投影。[A；S04]

| worker | 两个顺/逆序批次中位数 ms/action | 对 1 worker 加速 | 累计分配 MiB/action | 平均忙核（进程 CPU/wall） |
|---:|---:|---:|---:|---:|
| 1 | 4301.03 | 1.00 | 106.70 | 1.10 |
| 8 | 616.83 | 6.97 | 111.01 | 9.40 |
| 16 | 338.01 | 12.72 | 116.26 | 17.70 |
| 32 | 197.27 | 21.80 | 125.22 | 32.88 |
| 64 | 183.45 | 23.45 | 141.90 | 57.94 |
| 128 | 195.20 | 22.03 | 167.06 | 71.91 |
| 256 | 201.05 | 21.39 | 196.09 | 76.24 |

本次重读回执并执行其只读 verifier：14 个批次齐全，全部 relative/maxabs 输出检查满足 1e-10，日志相对误差均 0。该回执每批 3 action、前后双序；不含 eigensolve。实际源 `comp_operator.jl` SHA256 为 `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`，不是 README 中示例的早期源哈希。`time-2855.txt` 显示总 wall 198.26 s，MaxRSS 4,721,456 KiB（约 4.50 GiB），退出 0。[A；S04]

一条 Float64 输出 15,478,784 B；旧 256-worker 完整 partial 输出的 **3.690 GiB 是结构性预算**，候选主 scratch 46,080,000 B（43.95 MiB）也是回执中的预算，不是二者同口径 RSS A/B。平均忙核包含 GC/runtime，不等于认证的有用算术核数。该实验支持此块选择约 64 worker，不支持一律用满 256，也不支持所有 N 的统一最优线程数。

### 3.3 多核反例、内存回退与部分成功

* 9/15 双路 EPYC9755、物理绑定、SMT 关的历史回归中，DQCP N9 三态 solve 在 64/128/256 线程分别为 **3.25/23.50/161.88 s**；O5 N8 装配在 16/256 线程约 **55.3/195.9 s**。报告将主要问题归因于细粒度 fork-join 调度和分配/GC 放大，NUMA 交错未显示普遍改善。日志行为支持这一诊断，但“自旋/内存停顿”的精确比例不是硬件 profiler 结论。[B；S11]
* alpha_0.2.0 的保存窗口保持物理对照，但 N9/64 核从 baseline **2377.376 s、20.777 GB** 变成 **917.165 s、22.459 GB**；相对010的12.392 GB显著回退。N8/16 核 baseline **2319.122 s、4.191 GB**，020 **2255.115 s、4.349 GB**。因此速度优化不等于内存优化全部完成。这里是十进制 GB、一秒采样存活进程 RSS 之和，可能漏瞬时峰/重复计共享页。[B；S12]
* 9/22 N10阶段报告显示新版成功批次最大单进程 RSS **65.613 GB**；旧提取集合最大 **288.211 GB**，但工作量/分析覆盖不同，不能声称严格同工况 77.2% 降幅。15阶段总 19.481 节点小时、2751.76 core-hours；descendant predicted 单独 **547.55 min**。高利用率不自动转化为低墙钟。[B；S13]
* Tcc 历史独立复审的结构化 verdict：N10 六组合 H+C2 构建 **75.7–76.0→8.4–8.9 s**（8.79 倍），N11 `(1,2)` **168.8055→17.2371 s**（9.79 倍），作用差 4.06e-16。但分列 matvec N11/256 worker **2.3571→5.1687 s**，N12/128 worker **约39.95→31.04 s**（1.287 倍）。这是构建与特定 matvec 的证据，非严格全流程替代验收。[A；S14]
* ZhouSegMem 的 eigen! 单 sector 测量减少约一份 dense square 分配，但进程 HWM 仅少约 **7.7/13.3 MiB**（N10/N11）；不能写为已经解决 N12 容量墙。[B；S15]

## 4. GPU 实际完成、失败与适用范围

### 4.1 从验证到原生 exact-L：不能只读旧 README

9/13 的 field-only native exact-L 是早期阶段；9/14 full-H 报告与结构化结果已实现六味 balanced-tree/recursive-9j，实际 Hamiltonian `density−0.197 gradient−0.0985 field`。9/14 报告所列 Gate-B 184/184、recursive assembly 51/51、CUDA full-H 16/16 属 B 级历史验收；本次直接核对比较 CSV/JSON 和 N9 summary 属 A 级。生产组装无需 full M-scheme/L²。[S05–S07]

硬件：Windows、Ryzen 9 9950X（16核/32线程）、RTX4070（12,282 MiB）、物理 RAM 61.613 GiB。固定 `00p,L=0`、FP64、solve_states16、发布8态、ncv80、tol1e-8；GPU批次 Julia1.10.12，CUDA.jl5.11.3、KrylovKit0.10.4、FuzzifiED1.3.0、CUDA runtime12.9。不同日期 driver 发生变化，不能把 Phase0 的616.56与后续 runtime对照的616.92混成一份环境。[S05,S08]

| N | old M-scheme→native dim | 同 GPU 新旧 total compute s | 同 GPU 新旧 cold wall s | old→native CUDA pool used high MiB |
|---:|---:|---:|---:|---:|
| 6 | 4450→284 | 18.20→9.48（1.92x） | 31.60→23.84 | 37.79→0.819 |
| 7 | 39751→1456 | 28.83→10.56（2.73x） | 41.54→24.73 | 794.79→6.038 |
| 8 | 411905→10442 | 96.95→20.75（4.67x） | 109.61→35.14 | 5621.83→89.99 |

表为两个有效冷进程的中位数；只有一个有效运行时用单次。N6/7/8 最低八能量新旧差分别≤3.55e-15、4.16e-15、5.77e-15。pool used high 是进程 CUDA stream-ordered pool，不能与 WDDM 设备总占用、CPU RSS 或累计 allocated bytes 混用。八/九态边界和更高16态边界涉及简并，报告只支持有序能量与性能结果，未证明完整8/16维不变子空间等价。[A+B；S05]

N9 本地 full-H 运行：D=75,622，nnz=74,956,648；operator assembly **272.927 s**、GPU solve **8.165 s**、total compute **287.056 s**、cold wall 301.19 s；CPU peak working set约26.67 GiB，CUDA pool used/reserved约1.216/1.250 GiB；最大 residual **2.9167e-9**，GPU/CPU matvec差 **2.9511e-16**。原始 summary 的 `gpu_cpu_spectrum_max_error=null`，因此不能称 N9 已有独立 CPU 全谱对照。old N9 未运行，“5.27–5.64x”只是按 old nnz 外推的估计。[A+B；S06]

### 4.2 GPU 后端本身尚无普遍性能胜出

在 native exact-L N6–8，CPU eigensolve约 **2.487/2.507/2.763 s**，对应 CUDA旧批次 **6.060/6.370/7.416 s**。GPU整次运行表面较短来自 runtime/构建计时边界混杂，不能归功于 GPU solver。CPU/GPU分别用了 Julia1.11.7禁预编译和Julia1.10.12不同 harness；phase audit发现约8 s冷JIT落在不同计时边界。对齐后的派生CPU总时 **6.820/7.442/18.552 s** 不是新测量。[A+B；S05,S07]

同源双runtime的12次GPU运行均通过；1.11.7冷 compute 比1.10.12慢，但 N8 同进程第二轮 solve 2.288 s vs 2.670 s（1.167x），暖完整compute仅1.040x。仍需同样 warmed CPU 对照才能确认稳态GPU加速；不能把冷CPU与热GPU直接相除。[B；S08]

历史失败不可删去：未经修改的上游 scalar CUDA 在N6仅7/14 sector/mode通过；项目block-8 adapter修复后的全N6复测记录为42/42 children、7/7 sector、105/105 comparison通过。早期重复refinement validator导致聚合失败；修复是从保存raw前缀重建后比哈希。N7低solve-state/标量Lanczos试验曾遗漏简并成员；只靠单态残差不足。Phase2 half-CSC为有界正确性通过，未提供普遍性能/生产结论。没有多GPU、生产GPU eigencache、完整 streamed tiling 或通用大N证据。[B；S09]

## 5. 跨节点：原型完成，生产边界清楚

xnode_v0.0.1 是结构规划器：按目标tile/行区间估算算符复制、向量/通信/Krylov内存；`exchange=1` 包含对角块半空间假设。xnode_v0.0.2 基于 Tcc v0.2.7，已实现独立 rank shard、owner-computes、row1/row2收缩、DistVector 和每次 action 的 Allgatherv；准备仍需完整算符。[C（结构）+B（验证）；S10]

10/15 本地 Windows、Julia1.10.12 验证汇总明确是人工整理，不冒充原始日志：1677 kernel/partition、88 vector/solver、51双OS进程检查通过；row1/row2残差 **1.874e-14/1.646e-14**，正交误差<1e-14。真实Tcc N4/N5 action最坏误差约 **1.391e-16/2.409e-16**；N5 eigensolve残差6.801e-15；prepare D62、2rank各31元素成功。[B；S10]

这些双OS进程用 Julia Distributed/RemoteChannel，**不是 MPI/IB**；多rank Tcc action还包含单进程逐rank重组，不能把两组证据当成跨节点运行。未验收 MPI.jl runtime、Slurm launcher、UCX/IB、NUMA/RSS/带宽、N11/N12。`80%预算`及 `3*krylovdim+2*nev+8` 向量留量是预算模型，不是RSS硬上限。

v0.0.2 尚无exchange约化，不可套v0.0.1的“两个节点够N12”旧估计；每rank仍存两份完整输入缓冲，Krylov正交有随维数增长的集合归约；准备峰值没有被分布式solve自动解决。Windows1.10.12序列化示例分片不能直接给1.11.7集群runner。NFS/IB软件“已部署”说明也不是跨节点吞吐验收。

## 6. 技术学习目录已经沉淀的成果

| 资产 | 已有内容与实测 | 级别/边界 |
|---|---|---|
| FuzzifiED 使用指南与 quickstart | 8/17以Julia1.10.11、FuzzifiED1.3.0、jll1.2.4+0、4线程验证安装/官方教程/quickstart | B；指南明确DMRG未实跑；不能将当日软件信息当10/23最新事实 [S16] |
| SO(5) DQCP双语论文阅读器 | arXiv2306.16435v3，完整块级双语、9图6表、source_map/PDF页锚点、提取/构建脚本 | B；是可追溯学习资产，不是新增物理计算认证 [S17] |
| 三篇方法论文综合 | 2409.02998v2、2602.04958v1、2609.11675v1；分别整理generator tuning、K² primary投影与重对角化、exact-L/RBM | B；保留版本与公式锚点；论文作者性能不算本项目性能 [S18] |
| 2609.11675专题阅读器/impact assessment | 双语、source_map、7图；区分精确残差、目标态谱隙证书与CFT解释；提出仿射缓存/holdout/逐步rank等改进 | B/C；9/12 exact-L“只批准census”是当时计划，后续实作已推进，不能当当前能力上限 [S19] |
| O5 N4 affine RBM pilot | 441点、25 snapshots、rank5/78、12 holdout；能量误差3.33e-16，残差1.73e-16；cold 17.168→18.835 s（0.9115x），online6.2085x | A/B；结果明确 `conditional_ground_sector_validation_performance_fail`，单ground-sector，不支持完整端到端加速 [S20] |
| O5 N6多sector RBM Job1308 | 10最高权sector、5 snapshots、25 queries、12 holdout；Julia1.11.7，FuzzifiED1.3.0；1Julia线程、32FuzzifiED线程、BLAS1；节点epyc7j13-256-0 | A/B；实际已经运行，README“未提交”过期 [S21] |
| O5 warm-start | N6/7/8 solve speedup1.015/1.271/1.064，total0.998/1.153/1.004；16 native线程、同48/48/64源/目标/锚点配置 | B；单次对比，不是重复统计；固定装配成本使总收益有限；N8物理接受应使用anchor96修复，不能混用64诊断窗 [S22] |

Job1308 的可支持结论必须完整表述：matched direct/RB online **36.5978/1.5011 s**，offline9.0328 s、common setup5.2646 s，25点workflow **41.8623/15.7985 s**（2.6498x），break-even约6.43个额外query。这个workflow比较排除独立holdout验证；全部审计workflow为86.931 s。保护维数/调参cost误差约1e-10/1e-11，但机读结果总体为 **`cluster_multisector_validation_fail`**：state energy差0.02637、Ritz residual0.003294、principal angleπ/2、L²/C²标签门失败。部分来源是direct ARPACK漏简并重数，仍有48个RB态的真实full-H残差>1e-4。因此可作为特定保护量/调参加速研究，不能取代完整原始本征基。前置Job1305因缺 `/usr/bin/time` 在物理计算前失败，v3去掉这项非物理依赖。[A+B；S21]

技术学习中的可复用经验还包括：模型/基底/算符/solver/runtime哈希绑定；简并簇比较projector而非列；source/target/anchor/guard各自闭合；复投影系数和相位保留；compute/validate/publish分开。它们已整理成项目技能参考，但其检查点是9/6，不是当前生产状态。[B；S23]

## 7. 算法谱系与冻结复用入口

以下是并行研究线，不是“版本号越大就合并了所有能力”。

1. **FuzzifiED m-scheme/ARPACK基线**：技术学习复现、warm-start、早期K/OPE与GPU oracle；模型四味/六味不可交叉复用缓存。
2. **paper-native exact-L线**：上游方法源码身份 `b40b0a8491f1a19e6ded91039a8630893356727b`；本地 GPU full-H 入口为 run_o5_native_exact_l.jl（历史目录） 与同目录 `.ps1`，对应本报告明确 `00p,L0` 证据。不是旧penalty路径换名。[S05–S07]
3. **公共核心/alpha/beta线**：9/14核心有153测试与N9前三态；alpha020提升并行但有内存回退；beta030“直接联合量子数”文档是交割规范，保留Fock展开/共享仅到两pair等局限，不得概括成高N直接CFP建基全面完成。[S01,S12,S24]
4. **Zhou/SO3lver线**：v0.0.2改ownership/worker，v0.0.3修正Casimir并冻结，v0.0.4/5继续调优。历史严格源谱冻结身份 `Zhou_v0.0.3-freeze`，提交 `541543104f00677adcaebbd1adfd61806df92130`。复用必须带基底和实际producer，不能仅凭分支tip。[S25]
5. **Tcc统一段算符库线**：9/14核心不是其自动“上游替代关系”；Tcc依接受的Zhou核及N11调度发展。10/12版本指南整理至v0.1.15，提交 `6e2f75ef925f948d89c66496611316958bf7da47`；目录/分支名Tcc_v0.0.1并不代表实现停在初版。xnode10/15已依赖Tcc0.2.7，故10/12指南不能作为当前最新版本目录；后续版本最终验收应另查相应产物。[S10,S25]
6. **xnode线**：当前可复用入口 prepare.jl（历史目录）、README（历史目录） 与本地测试；MPI launcher仅已准备，运行前仍需实际环境验收。[S10]

严格有限窗的旧N11 CPUOpt报告记Job3269八case solver几何均值1.3528x、case整体1.1379x；Job3270有739源态、24目标块、42KK边的历史验收。此处仅定位工程复用入口，完整物理结论交给DQCP专项审计。后续Tcc扩窗/3376是否成功，不能由10/12“已启动”记录推断。[B；S26]

## 8. 不能作为交付结论的旧声明

| 文件/说法 | 冲突证据 | 交接处置 |
|---|---|---|
| GPU README“仅field，density/gradient未实现” | 9/14 full-H CSV/JSON、N9 summary | 保留早期阶段，当前能力写限定00p,L0的full-H完成 |
| N6 RBM README“未提交” | Job1308结果与机读总门失败 | 写已执行且部分输出有效，禁止写全面验证通过 |
| N10 matvec README“not submitted” | Job2855 complete回执、exit0、只读verifier通过 | 写真实单block性能与64-worker最优 |
| root README“153测试”/旧项目状态 | 只叙述9/14公共核心支线 | 不当成全部仓库当前验收或最新版本 |
| v0.7.0“READY FOR PRODUCTION/A+” | 9/19独立复审853断言通过仍有80维错表示假收敛、漏简并、runner假SUCCESS、TLS滞留 | 禁止采用旧自评；按复审源码SHA与负例限定；后续修复不能未经验证继承认证 |
| Master branch map“72×72 SVD数学上100%杜绝杂质”等强断言 | 同期复审展示压缩C残差遗漏正交补泄漏 | 当历史方案/错误假设，不能用作科学结论 |
| Tcc版本指南的“当前v0.1.15” | 日期10/12，xnode10/15已用0.2.7 | 写文档截至日期，当前release另核验 |

v0.7.0复审公开反例说明：`Q†CQ−cI`的小残差漏掉 `(I−QQ†)CQ`，不能认证完整Casimir；纯本征态seed的零残差也不证明它是最低能态。独立复审发现的五类伪checkpoint被runner接受，说明`SUCCESS`文件不是充分证据。这些是通用工程教训，而不是将旧缺陷无依据扩散到现在所有版本。[B；S27,S28]

## 9. 下一步与交给 AI 的最小协议

1. **先固定任务合同**：模型flavour/filling/符号，N/g，块/宇称，source-target-anchor-guard窗口，精度，实际基底及producer。确定本次使用的是哪条谱系。
2. **GPU优先事项**：同source、同timer、同warm/cold条件下CPU/GPU对照；记录assembly/eigensolve/validation分项。N9 CPU组装272.9 s远高于GPU solve8.16 s，先优化组装/驻留复用比盲目换GPU kernel更有证据依据。若扩展扇区，先完成相应简并/边界oracle。
3. **多核优先事项**：对真实目标块分别选build/action/BLAS/outer workers；N10默认候选64有证据，256无必然优势。报告单节点峰值、总核时与端到端wall，保留负收益配置。
4. **跨节点次序**：同节点MPI2rank→跨节点小N→Allgatherv/Hψ/HCA/RSS/NUMA实测→重算N12预算→目标规模求解。分布式准备、exchange、C2/简并与checkpoint接入仍是独立工作项，不能跳过。
5. **RBM次序**：保留保护量加速试验；优先解决exact reference的简并完备和RB高激发残差，再考虑替换全谱/KK/OPE。明确online、offline、holdout与cold全部成本。
6. **文档维护**：先更新三处被结果直接推翻的README状态；旧报告保留日期和作用域，不能覆盖成“当时已通过”。以运行身份而非目录名猜当前能力。
7. **复用时禁止**：把不同N/g/算符、不同规范的本征矢或旧标签源码相互替换；把零分配当零RSS；把核占用当并行效率；把计划、提交或语法通过当完成；把小残差当完整谱/CFT证明。

## 10. 绝对路径证据索引

每个ID指向本次已读取的本地证据；目录引用意味着仅读取文中点名文件，不宣称整目录审计完成。

| ID | 本地绝对路径 | 等级 |
|---|---|---|
| S01 | 核心实施报告（历史目录）；统一测试日志（历史目录） | B/A |
| S02 | action原始TOML（历史目录）；N9求解TOML（历史目录） | A |
| S03 | 队列TOML（历史目录）；两模型RBM（历史目录） | A/B |
| S04 | N10回执（历史目录）；stdout（历史目录）；资源统计（历史目录）；只读校验器（历史目录）；过期README（历史目录） | A/C |
| S05 | GPU全H最终报告（历史目录）；比较JSON（历史目录）；比较CSV（历史目录）；CPU对照CSV（历史目录） | B/A |
| S06 | N9原始summary（历史目录）；telemetry（历史目录） | A |
| S07 | 计时边界归因（历史目录）；9/13 component阶段（历史目录）；过期README（历史目录） | B/C |
| S08 | Julia runtime对照报告（历史目录） | B |
| S09 | GPU项目检查点（历史目录） | B |
| S10 | xnode001规划器（历史目录）；xnode002（历史目录）；本地验证汇总（历史目录） | C/B |
| S11 | 128/256核性能回退报告（历史目录） | B |
| S12 | alpha020达标评估（历史目录） | B |
| S13 | N10新旧资源对比（历史目录） | B |
| S14 | Tcc独立verdict（历史目录）；性能证据目录（历史目录） | A/B |
| S15 | ZhouSegMem记录（历史目录） | B |
| S16 | FuzzifiED指南（历史目录）；技术调研（历史目录） | B |
| S17 | DQCP阅读器说明（历史目录）；阅读器（历史目录） | B |
| S18 | 三篇论文技术总结（历史目录） | B |
| S19 | RBM/exact-L影响评估（历史目录）；翻译记录（历史目录） | B/C |
| S20 | N4 RBM结果（历史目录） | B |
| S21 | N6 Job1308结果（历史目录）；机读summary（历史目录）；过期README（历史目录） | B/A/C |
| S22 | warm-start结果（历史目录） | B |
| S23 | 学习技能证据约定（历史目录） | B |
| S24 | beta030交割（历史目录） | B/C |
| S25 | 10/12版本总索引（历史目录）；目录身份JSON（历史目录）；冻结复现入口（历史目录）；相关分支（历史目录） | B |
| S26 | N11 CPUOpt入口（历史目录） | B |
| S27 | v070独立复审（历史目录）；剩余任务交接（历史目录） | B |
| S28 | 历史全分支总图（历史目录）；历史v040审计（历史目录） | C；含已被反例限制的历史强断言 |



---

## 8. 资源估计与历史作业变化

N13/N14资源REPORT（历史目录）只估计，无新基底/作业。精确维数（N13/N14）：L0=95,850,400/885,906,283，J=512,217,028/4,890,818,213，stress=472,478,020/4,379,927,059。基底s0+s1=374.12/4169.33GiB；N14stress交换map Int32超限。N13能否1.5TiB完整运行未知。

历史 资源切换 STATUS（历史目录）记录用户要求停L5后取消4221_11、改4887用256物理核；N11半整数L0–4原始窗在、完整局域KK/OPE限L≤3。它是10/20快照，后续N11导出/冻结已前进，不要继续称4221_11仍运行或L5将自动完成。

根目录 旧总进度（历史目录）含多次追加历史状态，阅读时以条目时间为准，不能只用文件标题日期或将所有状态相加。
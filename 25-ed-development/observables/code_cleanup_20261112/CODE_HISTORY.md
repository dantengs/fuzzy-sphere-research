# SO(5) DQCP fuzzy sphere 代码：特性与更新历程（2026-11-12 整理）

本文说明集群 SSD（`/nfs/work/researcher`）上 DQCP 代码分支的现状：哪些保留、哪些已打包到 NAS，以及各条代码线的特性和演变。
数据的备份与清理不在本次范围内，由“DQCP 补算计划 5”负责。

## 1. 保留在 SSD 上的代码（最后使用或仍在使用）

| 代码 | 位置（`/nfs/work/researcher/` 下） | 版本 / 校验 | 用途 |
|---|---|---|---|
| Tcc 生产冻结版 v0.2.7 | `Tcc_v0.0.1_20261011/code_v027`、`env.sh` | commit 232da369 | N5–N12 主链、KK、OPE、ope3、parity 的全部生产运行；lean stageB 的 Tcc 依赖 |
| 生产环境（11-12 起） | `Tcc_env_20261112`：Julia 1.11.7、FuzzifiED 2.0.1（替换一个文件）、KrylovKit 0.10.4、全部注册依赖、numpy 2.2.6，独立 depot | 见该目录 `README.md`、`SHA256SUMS` | `Tcc_v0.0.1_20261011/env.sh` 现在只 source 它；旧链保存在 `env.sh.zhou_chain_20261112`，可回退 |
| Zhou_v005 的段基 | `Zhou_v005_ParallelTune_20261006/inputs/N10、N12/segment_spaces.ckpt` | — | N12 配置、blind_pd 导出、TccValidation 引用的段基（数据） |
| N11 段基所在目录 | `Zhou_v0.0.3_so5n11_epyc64_gstar_20260924` | — | 生产 plan 里 N11 段基的路径 |
| lean stageB v2.0.0 | `Tcc_XY_Lean_20261028/code` | `xy_half_lean.jl` e1ed38a0 | N12 半整数扇区窗口（5821、5824）与正式 KK/OPE（7219，11-12 通过） |
| lean stageB v2.2.1 | `Tcc_XY_Lean_v22_20261106/code` | `xy_half_lean.jl` 4ee53178 | 最快的 lean 版本（多求 4 态代替补空间检验）；之后 N12 续算用它 |
| 盲分析导出 | `blind_pd_20261021/code`（`export_stageB.jl` 724d78ec、`export_ope_edges.jl`）；`Tcc_XY_Missing_20261017/rawtarget_20261022/code`（`xy_half_rawtarget_v2.jl` 5b25091a） | — | blindpd 输入导出 |
| blind_v9 导出 | `Tcc_blindv9_N12half_20261112/code` | `export.sha256` | 7219 结果接入盲分析（11-12 起草） |
| 点分裂 O_T4/O_T2 | `Tcc_pointsplit_20261109/code` | — | T21 λ_T4T4T4（作业 7235、7236） |
| N12 半整数 KK/OPE 作业 | `Tcc_KKOPE_N12half_20261111/jobs` | `kkope.sha256` | 7219 的作业脚本 |

本机的冻结代码不在 SSD 上，照旧使用：blindpd v0.5.1（`X:\research\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.1_20261102`，冻结 venv
`N12_blind_dual_gate_20261025\.venv`）。

整理后的开源版本在 GitHub 上，尚未部署到集群：Tcc v0.3.1（私有库 `dantengs/fuzzysphere_DQCP`，c8ffe29），以及由它整理出的公开模板
`dantengs/fuzzysphere-dqcp`（MIT）。要在生产中使用，须先按 commit 与 tree hash 部署成 `code_v031`，再做回归。

### 1.1 生产环境收拢（11-12）

10 月初 Tcc 直接借用了 Zhou v0.0.5 已部署的环境：`env.sh` → `Zhou_v005_ParallelTune_20261006/deploy/environment.sh`，其
JULIA_DEPOT_PATH 串了 6 个旧目录。实际有用的只有三处：Zhou_v005 的 env 和两个包源码、`Zhou_v0.0.1/depot` 的注册包源码、
`ZhouN12KKOPE` 的 numpy。另外三个 depot 只有预编译缓存。

11-12 把这三处复制成独立目录 `Tcc_env_20261112`，逐文件核对一致：两个包 206 个文件、注册包 896 个文件，numpy 也一致。
Manifest 只改了两行 `path`。在 example-node-384-0 上做了以下验证：
- 只用新 depot 离线预编译并加载，`LOAD_ONLY_NEW_ENV_PASS`；
- code_v027 的 `regress.jl 5` 新旧环境对照，谱差 3.2e-14、C₂ 差 2.0e-14、边差 5.2e-14，两边都是 `REGRESS_PASS`；
- `t9_ope.jl` 结果 `OPE_REFERENCE_PASS`；
- 切换后用 `env.sh` 本身做冒烟测试，通过。

Xeon 节点上的编译缓存要在第一次使用时生成，大约多 1 分钟；当天 512-0 已下线，512-1 被占满，没能预先编译。

切换后，旧目录按其他项目的引用分别处理（11-12 下午完成）：
- `Zhou_v0.0.1`、`LockedSO5Test_20261002`、`ZhouN12KKOPE_20261002` 的 depot 仍被 O(5) vector 项目（`o5_vector_fuzzy_sphere`）
  和 `dqcp_dmrg` 使用。三个 depot 已移到 `o5_vector_fuzzy_sphere/shared/julia_depots/<原名>/depot`，原顶层名改为指向那里的
  兼容软链接，和 O(5) 项目 11-02 整理时的做法相同，历史脚本与哈希清单不用改。迁移前后，O(5)（O5cc_v0012 runtime，52 个包）
  与 dmrg（v0.0.1，119 个包）的包解析逐行相同，depot 内容逐文件相同。三个目录中 depot 以外的部分（DQCP 旧代码与结果）已归档，
  暂存在 `cleanup_code_20261112/pending_delete/`。
- `Zhou_v005` 的 `inputs`（N10/N12 段基与谱，58.9 GB）在 11-02 已归档到 NAS 并校验，11-12 复核归档 SHA 和文件清单仍一致；
  现在没有作业或分析脚本读取它们。其余部分已于 11-12 归档。用户说明后面不再计算，可以删除。
- `Zhou004_CPU_ALLOC_AB_20261005`、`Zhou_v0.0.4_N10LockedTune_20261003`、`Zhou_v0.0.3_so5n11_epyc64_gstar_20260924` 已归档校验。

另外发现：O(5) 项目的 `shared/fuzzy_sphere_cpu_refactor_20260914` 软链接指向的目录已在 11-02 归档删除，现在是断链（未改动）。

## 2. 已打包到 NAS 的代码

位置 `/archive/researcher/fuzzy_sphere/SO5DQCP/code_cleanup_20261112/`。每个单元有一个 `.tar.zst`，以及源清单 `.source.sha256`、
读回清单 `.readback.sha256` 和 `.VERIFIED`。读回用 python tarfile，从 NAS 解压后逐文件比对 SHA-256，四个单元全部一致。
脚本是 `backup_code_cleanup_20261112.sh`。

| 单元 | 内容 | 文件数 | 原始 / 压缩 | 打包后 SSD 上的处理 |
|---|---|---|---|---|
| `Tcc_old_code_branches` | `Tcc_v0.0.1_20261011` 下除 `code_v027` 外的全部代码目录：`code_v6`–`v14`、`code_ph1`、`code_v018`、`code_v0111`–`v0117e`、`code_ope3`、`code_v020`–`v026t`、`code_v020ope3`、`code_v027t`，原始 `Tcc_v0.0.1`，`incoming`、`scratch`、`superseded_submit`、`xfer`、`xnode`，以及顶层 20 个旧 sbatch | 3033 | 28 MB / 9.5 MB | **11-12 已删除**（用户确认；删除前复核归档 SHA、源文件未变、无作业引用） |
| `alpha_beta_so5_branches` | `alpha_0.1.0_memory` 下除 `arpack_solver_20260922` 外的 57 项（alpha 0.2.0 各批、beta 0.3.x、exactl_so5、so5_coupled N8 等 9 月下旬的 SO(5) 早期分支） | 19477 | 405 MB / 91 MB | **11-12 已删除**；`arpack_solver_20260922` 被 Ising 基准引用，保留 |
| `Zhou004_CPU_ALLOC_AB_20261005`、`Zhou_v0.0.4_N10LockedTune_20261003` | 两个只被旧 DQCP 环境链引用的目录（整目录） | 747 + 306 | 146 + 13 MB | **11-12 已删除** |
| `Zhou_v0.0.1_rest`、`LockedSO5Test_20261002_rest`、`ZhouN12KKOPE_20261002_rest` | 三个目录中 depot 以外的部分（depot 已迁到 O(5) 项目） | 113 + 106 + 1337 | 约 80 MB | **11-12 已删除** |
| `Zhou_v005_ParallelTune_20261006_rest` | `Zhou_v005` 除 `inputs` 外的部分（env、两个包副本、旧 deploy/code、depot 缓存、结果） | 1236 | 159 MB / 50 MB | **11-12 已删除**（连同 `inputs`，其 NAS 副本在 ssd_cleanup_20261102） |
| `Zhou_v0.0.3_so5n11_epyc64_gstar_20260924` | 旧 N11 段基位置（整目录） | 199 | 14 MB | **11-12 已删除** |
| `stageB_lean_v21_prelim81_code` | `Tcc_XY_Lean_v21_20261102` 与 `Tcc_XY_Prelim81_20261104` 的 code、jobs、docs、VERSION、清单 | 14 | 0.1 MB | 只备份。这两个目录里还有 stageB 数据（v2.1 的 96 GB 含 6194 的 `L2_k081.ckpt`），随数据清理一并处理 |
| `TccValidation_ce5dd4ec_code` | `TccValidation_20261106_ce5dd4ec` 的代码与作业部分（Tcc ce5dd4ec、deploy/production_code 包、jobs、receipts） | 276 | 1.8 MB | 只备份。目录里另有约 100 GB 恢复数据，随数据清理一并处理 |

恢复单个单元：`cd /nfs/work/researcher && zstd -dc <NAS>/<单元>.tar.zst | tar -xf -`

11-02 已归档并删除的 52 个旧目录（Zhou v0.0.1–v0.0.5 各次运行、Tcc_N6_wide、N9_L4、XY_Final、so5_dqcp_20260830 等）见同级目录
`code_cleanup_20261102/README.txt`。

## 3. 代码线与更新历程

### 3.1 Tcc 之前（9 月 – 10 月 10 日）

- **zw v0.0.1–v0.0.3**（09-04/05）：M-scheme 稀疏 OpMat 与缓存 KK/OPE。只作历史参照。
- **Zhou v0.0.1–v0.0.5**（09-23 – 10-10）：基于 FuzzifiED 2.0.1 的 2+2 分段 SO(5) DQCP 求谱，构造沿用 FuzzifiED 自带示例
  `so5_dqcp_spectrum.jl`。v0.0.3 修正了偶 N 跨段密度项的 C₂ 相位，N10 610 态成为谱基线；v0.0.4 引入 LockedLanczos 与 CPU 分配
  优化；v0.0.5 做了按扇区并行和 N12 耦合调优（g*），产出 N11 冻结谱（2946）与 N12 早期 KK/OPE（3101/3243/3244、3285）。
- **alpha 0.2.0 / beta 0.3.x**（09-21 前后）：段装配、并行与内存方面的早期尝试，以及 exact-L、SO(5) 不可约表示检验。
  已被 Tcc 取代。

### 3.2 Tcc v0.0.1 → v0.2.7（10-11 – 10-13，生产冻结版）

以 Zhou v0.0.5 为基线，物理定义逐字不变：H = H_den − g·H_pair，全局 C₂ 带奇偶 N 相位，2+2 分段，(s_A, s_B, L) 块。

| 版本 | 要点 |
|---|---|
| v0.0.1 | 统一段算符库（H、C₂、各 (s_A,s_B) 共享），分块并行构建，对角块的段交换宇称，逐块原子检查点 |
| v0.1.0–v0.1.5 | 回归测试；Lanczos 期间 BLAS 多线程；按内容共享段算符、KK 项磁盘缓存；宇称选择；驻留模式 all / pair / minimal |
| v0.1.6–v0.1.9 | target 窗口迁入统一库；统一入口 `bin/tcc.jl run.toml`，manifest，可续跑；跨平台规范哈希；耦合调优 tune 阶段 |
| v0.1.10–v0.1.13 | OPE 阶段（Γ² 边，φφJ、φφT）；KK 共轭与 μ 诊断；高阶单态塔；每步检查点 |
| v0.1.14–v0.1.17 | 扩窗口只算新态（deflation）；C₂ 抛光；内建验收门槛（V15-1…9）；target 从头求解，作用方式按块维数选择；段内粒子–空穴半量构建（N11 构建 242 → 121 s） |
| **v0.2.0** | 生产冻结版：target 首次 k 按估计取（N9 求解次数 86 → 46），段空间构建用 BLAS 16 |
| v0.2.1–v0.2.6 | ope3 三点插入（O_S、Q_G）与扩展 φφ 通道；源 L 扩到 lmax+1；物理宇称 P（N10 复现 Table VI 129 行宇称）；KK 模式与 φφ 塔宇称；ope3 半整数扇区预计算 |
| **v0.2.7** | target 能量上限 `source_delta_max`、按 (sA,sB) 组合多节点并行。**生产运行的最终版本**（commit 232da369）；更早的生产运行用过 v0.2.6 等版本（如 N12 cross35p），其代码已在 NAS |

### 3.3 Stage B（(½,½) 与 (1,1) 扇区）与盲分析输入（10-17 – 11-12）

- **xy_half_extend.jl（53d551e2）/ xy_half_resume.jl（3729d7ad）**（`Tcc_XY_Missing_20261017`）：N5–N11 半整数扇区与
  N5–N7 (1,1) 扇区的生产 Stage B；`xy_full_sources.jl`、`…_sectors.jl` 计算 full-Q OPE。
- **xy_half_rawtarget_v2.jl（5b25091a）**：把 Stage B 边投到完整原始窗口，作为盲分析输入。
- **lean v2.0.0**（10-28）：N12 用的内存精简版，与 53d551 的 N8 回归对照通过（R1）。缺点是整个窗口只在内存里，验证通过后才写盘。
- **lean v2.1.0**（11-02）：加入扩窗中途检查点，求解器不变（R2 = 6193）。
- **prelim81 v0.1.0**（11-04）：用 v2.1 未完成的 L2 窗口（81 态）做初步 KK/OPE。已被 7219 的正式结果取代。
- **lean v2.2.1**（11-06）：每步多求 4 态，用相邻能隙代替昂贵的补空间检验（6436 对 81 态的补空间检验跑了 29.5 h 未完）；补空间
  收缩检验用 1e-6，存盘前 C₂ 再抛光一次（R3 = 6649 通过）。这是最快的 lean 版本。
- **正式 N12 半整数 KK/OPE**（11-12，7219）：用 v2.0.0 窗口（5821 的 L0、L1，5824 的 L2 183 态），共 666 行，与 6436 一致。
- **blind_v9 导出**（11-12）：把 7219 结果按 N5–N11 的同一方式转成盲分析输入。

### 3.4 盲 P/D 分析（本机，10-21 – 11-06）

- **blindpd v0.5.0 / v0.5.1**（规则 A，硬切）：所有 N 一起分析，κ 门槛取 log₁₀κ 直方图的谷，配合 descendant-span 与 harden
  检验。v0.5.1 是冻结版。
- **规则 B（线性能差加权）**（11-04/05）：用 arXiv:2611.03817 式 (4.2) 的 (1−ω)/2 权重。审查发现 primary 自身的 P 跃迁会漏进
  K†K，已被规则 C 取代。
- **规则 C（有界开关 switch_kk v3）**（11-05）：单个 N 分析，附家族检验；hard 与 switch 结果基本一致。

### 3.5 整理与开源（11-05 – 11-08）

- **Tcc v0.2.8**：修复 10-22 外部审计 A2–A4（阶段上游摘要、ope3 半整数边身份、Stage B 重启）。
- **Tcc v0.3.0**：一套代码覆盖所有 N；plan/step；Stage B、full-Q、coverage、parity 等补算并入 library；资源开关按问题规模而不是按
  N 选择。
- **Tcc v0.3.1**（c8ffe29）：lean v2.1/v2.2/prelim81 的选项并入 `src/stageb.jl`（新的 `[stageb]` 键）。这是目前最完整、最快的
  版本，但未部署到集群。
- **公开模板 fuzzysphere-dqcp-template**（11-07 公开，11-08 去掉旧代码命名）：v0.3.1 加规则 A、C，数据路径归用户自己，附小 N
  复现文档。

## 4. 删除记录与待确认清单

11-12 已删除（用户确认）：`Tcc_old_code_branches`、`alpha_beta_so5_branches`，记录见 NAS 上的 `DELETED.log`。

11-12 13:06 第二批也已删除（用户确认）：`Zhou_v005_ParallelTune_20261006`（59 GB，含 N10/N12 段基）、`Zhou004_CPU_ALLOC_AB_20261005`、
`Zhou_v0.0.4_N10LockedTune_20261003`、`Zhou_v0.0.3_so5n11_epyc64_gstar_20260924`、`pending_delete/`。删除前逐项复核：归档 SHA 与 VERIFIED、
当前文件与 NAS 清单逐文件一致（Zhou_v005 共 1335 个文件：99 个 inputs 在 ssd_cleanup_20261102，其余在 `_rest`）、没有作业引用。
删除后：`/nfs` 使用率 75% → 72%；`env.sh` 冒烟通过；O(5) 与 dmrg 包解析与迁移前逐行相同；顶层 `Zhou_v0.0.1`、`LockedSO5Test_20261002`、
`ZhouN12KKOPE_20261002` 是指向 O(5) 项目的兼容软链接。旧环境回退文件 `env.sh.zhou_chain_20261112` 需先从 NAS 恢复这些目录才能用。

恢复任一目录：`cd /nfs/work/researcher && zstd -dc <NAS>/<单元>.tar.zst | tar -xf -`（Zhou_v005 的 inputs 在 ssd_cleanup_20261102 的两个归档里）。

lean v2.1、prelim81 和 TccValidation 的代码与它们的数据在同一目录，等“补算计划 5”的数据清理时一起处理。

## 5. 公开仓库的更新（11-12）

`dantengs/fuzzysphere-dqcp` 推送了 9c2ce71、72c39b9 两个提交，把生产作业实际使用的脚本改写成通用模板：
- `cluster/environment.example.sh`：自包含安装，只用一个 depot、离线运行，也适用于不能联网的集群；
- `cluster/validate_env.sbatch.example`：每种节点做一次加载检查、回归和 OPE 测试；
- `bin/tcc.jl --set=table.key=value`：不改 plan 文件就把 N12 的 Stage B 窗口拆到几个作业里；
- `deps/setup_env.jl`：Manifest 改用相对路径，仓库连同 depot 可以整体拷走；
- DATA_LAYOUT §6（中英）：写明 N12 的作业顺序。

验证：
- 本机全新克隆：N5 快速上手 ALL PASS；N5 Stage B 拆成两个窗口作业再合并，与一次跑完的结果相差 ≤1.5e-14。
- 集群离线安装：`validate_env` 通过，回归结果与生产 v0.2.7 相差 ≤4.5e-14。

隐私扫描无命中。私有库 `dantengs/fuzzysphere_DQCP` 未改动。

- 11-12 下午：公开仓库改名为 `dantengs/fuzzysphere-dqcp`（旧地址自动跳转，main afd8620）；README 与 AUTHORS 声明全部代码由 ChatGPT（含 Codex）和 Claude Code 开发，并致谢我们学习过的周正与 FuzzifiED 贡献者的开源代码。

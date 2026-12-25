# Tcc_v0.0.1 — Zhou SO(5) DQCP 的统一段算符库与通用 N 求谱

**本文件是到 v0.3.0 的开发记录**（原仓库首页）。v0.3.0 起的文档：英文 README 在仓库根目录 `README.md`，其余英文文档在
`docs/en/`，中文在 `docs/zh/`，逐节对应：README（代码结构、plan 文件、测试、与生产代码的回归对照）、METHODS（方法与全部
参数）、DATA（coupling tuning 与各 N 已算数据），以及由运行记录生成的数据清单 `docs/data/DATA_INVENTORY.md`。
下文的相对路径（`src/…`、`RESULTS.md` 等）都相对于仓库根目录。

基线：`codex/zhou-v0.0.5`（645864c）合并 `codex/zhou-n11-cpu-opt`（3a66e5a）。
物理定义（H = H_den − g·H_pair、全局 C2 及奇偶 N 相位 −½(−1)^{N−1}、2+2 分段、(s_A,s_B,L) 块）
与 v0.0.5 冻结版逐字相同；FuzzifiED 包（673810c1）与 KrylovKit 文件未修改，新代码全部在 `src/`。

## 新增内容

| 文件 | 内容 |
|---|---|
| `src/model.jl` | 通用 N 的段空间参数、H/C2 项、g 无关模板与 `set_g!`；段基底单次读取校验（读入同时算 SHA，可选持久回执） |
| `src/seglib.jl` | **统一段算符库**：按（段空间、算符各 m 分量的精确内容、秩、sector 偏移）为键；H、C2、A/B 两段、各 (s_A,s_B) 组合共用；**分块并行构建器**：只算三角规则允许的角动量块、按列分块、Julia 任务并行（BLAS 单线程），不形成整块临时矩阵 |
| `src/exchange.jl` | 对角块 (s,s,L) 的段交换宇称：半长度约化空间、等距映射、约化作用 |
| `src/runner.jl` | 通用 N 求谱：段组合调度（末次使用后释放）、可选宇称分扇区、逐块原子检查点、H/C2 残差 |
| `src/matvec.jl` | 列分块负载均衡 matvec（实验：N11/N12 上未优于原内核，默认不用） |
| `src/fast_simplify.jl` | 可选：运行时启用分批 SimplifyTerms（默认关闭） |
| `test/t1..t4`, `bench/b1..b3` | 正确性与性能测试 |

## 验证（集群 AMD EPYC 9755 节点）

见 `RESULTS.md`。

## v0.1.x → v0.2.0（在 Tcc_v0.0.1 分支上逐项递增，tag `Tcc_v0.1.0` … `Tcc_v0.1.17`，生产冻结版 `Tcc_v0.2.0`，`Tcc_v0.2.1` = v0.2.0 + ope3，`Tcc_v0.2.2` = + 扩展到 L>lmax，`Tcc_v0.2.3` = + 物理宇称 P，`Tcc_v0.2.4` = + KK 模式与 φφ 塔宇称，`Tcc_v0.2.5` = + 扩窗口后的 KK 宇称映射，`Tcc_v0.2.6` = + ope3 半整数扇区预计算，`Tcc_v0.2.7` = + target 能量上限与按组合并行，`Tcc_v0.2.8` = 修复 10-22 外部审计 A2–A4）

| 版本 | 内容 |
|---|---|
| v0.1.0 | 冻结已验证状态；`TCC_VERSION`；本地回归 `test/regress.jl`（N=4,5,6） |
| v0.1.1 | Lanczos 期间 BLAS 多线程（`solver_blas`，默认 16；算符作用内部仍强制 BLAS=1） |
| v0.1.2 | H/C2 残差与 C2 标签用块作用（`post_h`/`post_c`，按 `post_bytes` 分列）；检查点后台写入 |
| v0.1.3 | 段算符库按归一化内容共享，比例因子吸收进 CompOperator 通道系数（`segops_shared!`/`absorb!`）；KK 生成元项磁盘缓存；规范化摘要 |
| v0.1.4 | 生产宇称选择：`parity`=both/plus/minus，`parity_nev`、`block_nev` |
| v0.1.5 | 驻留开关 `residency`=all（N≤11 默认，可 `concurrency`>1 多块并发）/ pair（N≥12 默认，段空间拆成 bases+每段文件，同时最多 2 段常驻）/ minimal（H 与 C2 不同时常驻）；eig.ckpt 可续算复用 |
| v0.1.6 | `extend_targets` 迁到统一库：frontier 判据、逐步扩 k、独立种子复核、简并簇内 C2 对角化 |
| v0.1.7 | **统一入口** `bin/tcc.jl run.toml`：basis → spectrum → targets → kk → ope → summary；manifest、可续跑、物理配置冻结 |
| v0.1.8 | 跨平台规范哈希：`file_digest`/`tree_digest`（CRLF→LF、POSIX 路径按字节排序）、Python 孪生 `tools/canonical_hash.py`、`.gitattributes`、`git_commit()` |
| v0.1.9 | 耦合调优 `tune` 阶段（冻结 v0.0.5 求根逻辑，点检查点，`run.g = "tuned"`） |
| v0.1.10 | OPE 阶段（Γ² 边、整数/半整数扇区 φφJ、φφT）；KK 共轭/μ 诊断、SO(5) 类型；residency minimal |
| v0.1.11 | minimal 驻留保留 H 段算符（C2 阶段不再重建，N=11 峰值内存下降） |
| v0.1.12 | 高阶单态塔 S、S′、S″…：`parity_nev`/`target_parity`、`kk.pairs`、φ×φ 单态塔 |
| v0.1.13 | 每一步检查点落盘、按阶段结果续跑（线程/驻留变化不重算）、`physics_report.toml` |
| v0.1.14 | **窗口扩展只算新态**：`spectrum.extend = true` 时增大 nev/parity_nev/block_nev/blocks，已存本征向量逐位保留，新态以 deflation 求出；target 窗口同样扩展；KK/OPE 边只算新增的源×靶块 |
| v0.1.15 | target 窗口 C2 抛光 `polish_c2!`：不同 SO(5) 表示的偶然近简并态（能隙 < 1e-3）在 C2、H 上联合对角化，消除 Lanczos 容差级的混合（N9 (0,0) L4：C2=5/14 相距 1.8e-5，C2 残差 1.3e-6 → 2.9e-7）；`bench/coverage_run.jl` 覆盖驱动 |
| v0.1.16 | **内建验收门槛**（2026-10-12 审查 V15-1…9 从外部脚本移入代码，见下节）：每个谱块、target 窗口在写入或复用时检查有限、升序、归一、完整正交（V†V）、H/C2 残差 ≤1e-6、C2 整数；列 SHA-256 作精确身份（取代两数指纹）；target/attempt/独立复核绑定算符身份；`polish_c2!` 不旋转冻结列，谱块也做 C2 抛光；检查点替换带提交标记可恢复；manifest 按阶段记录生产者代码与输出清单 |
| v0.1.17 | **target 扩窗口改为从头求解**（`targets.target_growth = "fresh"`，默认）：失败的 attempt 不再作为 deflation 先验，下一次 k 按失败窗口的谱外推到所需能量（至少 ×1.5）；deflation 只用于扩展已验收 target（冻结列须逐位不变）；旧行为 `target_growth = "deflate"`。`lowest_deflated` 每次作用只投影一次（数学等价，−24%）。依据：N9 (0,1) L4 从 405 扩到 608 态，deflation 285 s，从头求 608 态 296 s（先 405 再扩共 392–460 s）；**作用方式按块维数选择**：维数 ≤2×10⁷ 用 FuzzifiED 自带逐向量作用（N9 上比自写多向量作用快 4.5–8 倍），更大的块（N12）用自写列分块作用（快 1.3 倍），`threads.native_dim_max` 可改；**target 复核默认改为补空间检验**（窗口正交补里最低 2 个态须高于窗口顶 > guard，落在窗口内则 GATE_FAIL，切断顶部简并簇则扩窗口），`independent_check = "fresh"` 恢复整窗重求 ；**段内粒子–空穴半量构建**（`src/ph.jl`，`basis.ph_half = "auto"` 时 N ≥ 10 默认开启，`true`/`false` 强制）：只对角化 ne ≤ N 的段扇区，ne > N 由粒子–空穴映射生成，多重态子空间与直接构建相同（只差多重态规范，基底 SHA 不同，已有 `segment_spaces.ckpt` 不重建）；奇数 N 存储减半（N11 构建 242 → 121 s），偶数 N 省 27%；验证见 `test/t13_ph.jl` 与 RESULTS.md |
| **v0.2.0** | **生产冻结版**（2026-10-13）= v0.1.17 + v0.1.17b：target 首次 k 由本块谱窗口（或同组合上一层 L 的 target 按维数比）估计（`targets.first_k = "estimate"`，默认；N9 求解次数 86→46、targets 阶段 −20%）；basis 阶段段空间构建用 `build_blas`（默认 16；N11 PH 构建 128.8→52.8 s）。验证：本地 regress N4–N6 / t11 / t12 / t13；N9 A/B 与 v0.1.16 复算一致（KK 4105 行、ΔΔ ≤8.4e-11）；N10 生产对照（PH 基底）与 v0.1.16 一致（谱 2160 态 ≤1.6e-13、KK 1880 行 ≤2.6e-12、OPE ≤1e-14）；N11 J5 子集与 Job 3270 一致（KK ≤6.9e-10、OPE 锚点 ≤2.2e-14）；PH 半量构建 N4–N12。详见 RESULTS.md |
| v0.2.1 | **三点插入与扩展 OPE 通道**（`src/ope3.jl`、`bench/ope3_run.jl`；对已完成的 run 目录只读，结果写到单独目录）：从 N10/N11 已验路线逐字移植的单态插入 O_S（ρ†ρ、Δ†Δ，stress 零响应 + ⟨S\|O_S\|0⟩=±1 标定）与张量插入 Q_G（Fierz 形式，在 FuzzifiED 默认 `ObsNormRadSq = 1` 下构建）→ SSS、STT（两种插入）、TTT（trace / 等距 CG）；新通道 φSv′（Γ² 与 O_S 两条路线）、φTv′、v′v′S、t′t′S、TTt′、φφt′、stress–S–stress；整数扇区 φφ→自旋 1–4 塔与半整数 (½,½) 扇区 L0–3 窗口的 φφ→自旋 0–3 塔（约定 c_ℓ=√((2ℓ+1)!!/ℓ!)，c_1=√3、c_2=2×生产 stress 因子）；原始态与 KK 投影模式之间 Γ²/O_S/Q_G 全部矩阵元。门槛：Q_G 四味/两段 Terms、⟨0\|Q_G\|0⟩/⟨S\|Q_G\|S⟩ 禁戒、厄米性、半整数扇区选择定则、φ 两扇区能量一致。验证：N11 与旧路线（同基底同 g）≤1.6e-13；N10 SSS/STT/TTT 与旧路线一致；N5 与 v0.1.16 叠加版逐位相同，N10 三张表最大差 1.4e-13 |
| v0.2.2 | targets/KK 的源 L 范围取 `spectrum.lmax` 与显式块列表中最大 L 的较大者（`source_lmax`）：lmax 是冻结的物理键，用 `extend` 把窗口扩到 L = lmax+1 时直接列出块即可，其 targets（L+1）与 KK 随之补算；块为 "all" 的已有 run 行为不变。验证：N5 lmax 2 → 显式 L0–3 扩展，L4 targets 与 L3 KK 投影生成 |
| v0.2.3 | **物理宇称 P**（`src/parity.jl`、`bench/parity_run.jl`，对 run 目录只读）：2306.16435 的粒子–空穴 P（c→Jc†，i→−i）在 2+2 分段下是两段各自的段内粒子–空穴映射（`src/ph.jl` 的 P_seg）之积；P_seg 把段多重态 \|ne,l,α⟩ 映到 \|2N−ne,l,β⟩，正交矩阵 U^(l) 由存储的代表分量算出，复合通道系数块 X→U_B X U_Aᵀ。约定 **P = P_seg·P_seg(真空)·(−1)^L**（P_seg 含 m→−m，等于 P 与一个转动之积；真空符号随 N 变：N5 −1、N10 +1）。验证：N5 全部 24 块、N10 全部 72 块的每个本征态都是纯 P_seg 本征态（残差 ≤3.9e-10，其它扇区符号规则残差 ~1）；同一多重态在不同 (sA,sB) 块中宇称一致；N5 φ−、T14+、S+、S⁻−；**N10 复现 2306.16435 Table VI 全部 129 行的宇称** |
| v0.2.4 | **KK 模式宇称与 φφ 塔宇称**：`bench/parity_run.jl` 另输出 `parity_kk.csv`（KK 投影模式 ⟨P⟩=Σq_i²P_i 与纯度，混合宇称的模式标 mixed）；`tools/ope3_parity_join.py` 给 ope3 的 φφ 自旋塔加 P——整数扇区原始态按 (L,C2,E) 取同块宇称，KK 行取 parity_kk，半整数 (½,½) 扇区按同 (L,C2) 且 \|ΔE\|<1e-7 的整数块/target 态取宇称（同一多重态的另一分量），找不到的标 unmatched。验证：N5/N9 KK 模式 762/4105 个全部纯宇称；半整数行 96/96 匹配、无冲突；**所有 P=−1 的态 φφ 比值 ≤8e-14**（整数、KK、半整数三类都满足 φ×φ 只含 P+ 的选择定则） |
| v0.2.5 | `parity_run.jl`：窗口在 KK 之后被 `extend` 扩大时，按能量（\|ΔE\|≤1e-10，且 C2 一致）把 KK 投影的源态映射到扩大后的窗口（extend 逐位保留旧向量和能量），KK 模式宇称不再因窗口扩大而缺失 |
| v0.2.6 | `ope3_run.jl` 选项 `half_only = true`：只求解并缓存半整数 (½,½) 扇区窗口与边（不需要整数基底和 run 窗口），之后同一 OUT_DIR 的完整 ope3 直接复用；可在空闲节点上提前算。验证：N10 先 half_only 再完整运行，完整运行不再求解半整数块，96 行与原结果差 ≤2.6e-13 |
| v0.2.7 | `targets.source_delta_max`：target 窗口只需覆盖到 Δ 上限对应的能量（原来要追到相邻源窗口的最高能量，源窗口可远超覆盖上限；N11 的 (0,1) L1 target 曾被要求覆盖到 Δ≈8.0，201 个态）；高于上限的源态由 KK 记为 partial_source_coverage。`bench/targets_run.jl`：在 pipeline 之外按 (sA,sB) 组合计算 target 窗口，多节点并行填同一 run 的 targets/，pipeline 之后校验复用 |
| v0.2.8 | **修复 10-22 外部审计 A2–A4**（物理定义与数值路径不变）。**A4** 流水线：每个完成的阶段另记 `upstream_digest`（此前各阶段当前输出清单 + 外部段基 SHA；`run.g` 为数值时不含 tune），跳过要求它一致——上游重跑、扩窗口、手改或在 pipeline 外填写（`targets_run.jl`）后，下游阶段重跑（阶段函数按身份复用未变的检查点）；v0.2.8 以前的记录没有该字段，只有当上游阶段完成得不晚于它、且上游输出仍等于其记录的清单时才跳过，并补记 digest。**A3** ope3 半整数边：身份改为 eig 检查点载荷 SHA + g + 段 SHA（原来是“段 SHA\|L\|态数”，换 g 且态数不变时静默复用旧矩阵元）；v0.2.7 旧身份的边只在“该目录的窗口从未被替换（无 `eig.ckpt.stale.*`）且边写于窗口之后”时接受（打印 `OPE3_EDGE_LEGACY`），已有 half 缓存不必重算。**A2** Stage B：`bench/xy_half_extend.jl` 收进仓库（来自生产版 53d551e2，默认用本树 `src/Tcc.jl`），重跑时复用身份一致的 KK 边与投影（原来无条件写入，窗口复用后即“refusing to overwrite”）；读 ope3 旧 φ–J 边时若带 v0.2.8 身份则核对窗口 SHA 与 g。另：`git_commit()` 在 worktree 登记路径失效时按文档返回 ""。验证：`test/t14_v028.jl`（A3/A4，11 项）、`test/t15_stageb_restart.jl`（A2，含原版复现）N5 全过；同场景 v0.2.7：换 g 后半整数边与新算差 6.9e-4、targets 重跑后 kk/ope/summary 被跳过；t11/t12/regress（N5，对 v0.1.17e golden） |
| **v0.3.0** | **一套代码覆盖所有 N，补算并入 library**（物理定义与数值路径不变）。`src/plan.jl`：`[plan]`（sectors、lmax、delta_max、half、steps）展开为 pipeline 键，`bin/tcc.jl` 按 step 运行 basis…summary、coverage、targets_pairs、ope3、parity、parity_join、fullq、stageb、rawtarget，每个 step 的输出目录写 `plan.toml`。`src/stageb.jl`：合并 `xy_half_extend.jl`（53d551e2）、`xy_half_resume.jl`（3729d7ad）、`xy_half_lean.jl`（stageB-v2-lean）与 `xy_half_rawtarget.jl`，环境变量改为 `[stageb]` 键（sector、lmax、step、windows、raw_delta_max…），身份只绑定物理输入。`src/fullq.jl`：合并 `xy_full_sources.jl`（7d131f7d）与 `…_sectors.jl`（e561eb36），`[fullq] sectors`。`src/post.jl`：coverage、targets_run、ope3_run、parity_run 移入 library，`bench/` 下保留命令行包装。`src/resources.jl`：`ph_half` 按最大 segment sector 维数（≥ 2000，即 N ≥ 10）、`residency` 按 segment basis 字节数（> 16e9，即 N12）自动选择，不再按 N；Stage B 内存上限默认 Slurm 分配的 85 %。`tools/data_inventory.jl`：由运行记录生成数据清单。验证：N5、N6 整条链与生产代码（v0.2.7 + 原脚本）对照，差异与生产代码自身跨进程的差异同量级（根目录 `README.md` §6）；t13/t14/t15/regress N5 全过 |

### 统一入口

```
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml            # 全部阶段
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml kk ope     # 只跑指定阶段
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml --force=summary
julia --project=<env> --threads=64 Tcc_v0.0.1/bench/ope3_run.jl <run>/coverage_run.toml OUT_DIR [opts.toml]   # v0.2.1 三点/扩展 OPE
julia --project=<env> --threads=32 Tcc_v0.0.1/bench/parity_run.jl <run>/coverage_run.toml OUT_DIR [targets] [vacuum_raw=±1]   # v0.2.3 物理宇称（v0.2.4 另出 parity_kk.csv）
python3 Tcc_v0.0.1/tools/ope3_parity_join.py OPE3_DIR PARITY_DIR   # v0.2.4 φφ 塔加 P（含半整数扇区）
```

配置示例见 `configs/example_N6.toml`。输出目录内 `manifest.toml` 记录版本、代码树摘要、git commit、
配置摘要和每阶段状态/墙钟/峰值内存；已完成阶段自动跳过；同一输出目录换 N、g、块、nev、宇称等物理量会被拒绝。

### 窗口扩展（v0.1.14）

在已有输出目录上把 `nev`（或 `parity_nev`、`block_nev`、`blocks`）调大，并在 `[spectrum]` 中设
`extend = true`，再运行同一命令：

* 谱块：旧 `eig.ckpt` 的本征向量逐位保留，每个宇称扇区只求缺少的态
  （`lowest_deflated`：g = QHQ + σP，P 为旧窗口投影，σ 远高于窗口；新块 Rayleigh–Ritz 重新正交化，
  若新态低于旧窗口顶端即报错）。旧检查点改名为 `eig.k<n>.ckpt`、`result.k<n>.ckpt` 保留，不删除；
  H/C2 后处理只对新态做。
* target 窗口：前沿不足时以旧窗口为先验继续 deflation，旧 target 改名为 `targets/<key>.k<n>.ckpt`；
  每次尝试都从上一次尝试 deflation，独立复核按扇区比较。
* KK/OPE 边：按“能量完全相同且列指纹（`column_fingerprints`）相同”识别旧列；
  新源×全部靶、旧源×新靶计算，旧源×旧靶与旧像 Gram 直接复制（`edge_arrays_incremental`）。
  被替换的边改名为 `*.superseded.<n>`。KK 校准、投影在其输入边变化时自动重算。
* 交叉项：旧源×新靶仍需把算符作用在旧源向量上（只做矩阵-向量乘，不重新求本征），这是唯一需要“回头”
  的部分；旧源×旧靶不重算。
* 不设 `extend` 时改变窗口键仍被拒绝（错误信息提示设置 `extend`）；N、g、exchange、parity、lmax
  等物理键始终冻结。basis/tune 阶段不受窗口键影响。

### 内建验收门槛（v0.1.16）

门槛常数 `GATE`（`src/gates.jl`）：H 残差、C2 残差、列范数误差、‖V†V−1‖ 均 ≤1e-6，C2 离整数 ≤1e-5；独立复核
能量差 ≤1e-7、子空间最小奇异值 ≥1−1e-5。不通过即抛 `GateError`（日志 `GATE_FAIL …`），不放宽、不跳过。

| 位置 | 检查 | 审查编号 |
|---|---|---|
| 谱块（新算、扩展、中断后续算、minimal 驻留） | 整个窗口（含旧列）过门槛；旧列 SHA-256 前后一致；eig/result 能量一致；基底 SHA 一致；新列 C2 残差超门槛时做 `polish_c2!`（旧列冻结） | V15-1 |
| target 复用 | 身份（N、g、基底、块、维数、宇称限制）一致；保存的前沿可重算；窗口过门槛；列 SHA 与向量一致；guarded 窗口需独立复核回执。不通过的移到 `*.rejected.ckpt` 并从头重算 | V15-2、V15-4、V15-9 |
| run 窗口直接作 target | 先过门槛，否则改为新求 | V15-4 |
| attempt / 独立复核缓存 | 目录带 `identity.txt`（算符身份 + tol + guard），不符则整目录移到 `.stale`；缓存的 attempt 按**当前**需求重算前沿（忽略旧 `passed`）；复核只用于它检查过的那个 attempt（payload SHA） | V15-2、V15-3 |
| target 定稿 | 抛光后重新排序、重算前沿、冻结列 SHA 不变、全窗口过门槛；保存独立复核的能量差与奇异值 | V15-5、V15-9 |
| KK/OPE 增量边 | 旧列按“能量相同 + 列 SHA-256 相同”识别；没有 SHA 的旧边不增量复用 | V15-6 |
| manifest | 每阶段记录 `producer_version/tree/commit` 与输出清单摘要 `outputs_digest`；清单不符则该阶段重跑；`invocations` 保留每次调用 | V15-7 |
| 检查点替换 | 新文件先写 `.next`，写提交标记后再切换；下次运行时有标记则补完、无标记则回滚 | V15-8 |

开销：V†V 是一次 D×m GEMM，列 SHA 多线程一遍，残差本来就要算；N11 最大块（D≈1e7、m≈44）合计约数秒，
远小于一个 target 求解（10–30 分钟）。注意：v0.1.15 以前产生、旧行 C2 残差超门槛的结果（如 N9 覆盖复算
谱中 4 个态）不能再用 `extend` 扩展，需用 v0.1.16 重新计算。

### 重要约定：本征向量与段基底绑定

`BuildSegSpaces` 对简并多重态给出的基底取决于 `eigen()` 的任意选择，两次构建并不相同。
本征向量只在算出它的那份段基底里有意义：eig.ckpt 记录基底检查点的 SHA，targets/KK/OPE 使用前核对。
任何后处理都必须读取同一个 `segment_spaces.ckpt`（或其拆分存储），不能重新构建。

### 本地回归（每个版本）

```
julia --project=<env> --threads=10 Tcc_v0.0.1/test/regress.jl N out [golden_dir]     # N = 4,5,6
julia --project=<env> --threads=8  Tcc_v0.0.1/test/t11_extend.jl N out                   # N = 5,6
julia --project=<env> --threads=8  Tcc_v0.0.1/test/t12_gates.jl N out                    # N = 4,5 (v0.1.16)
julia --project=<env> --threads=4  Tcc_v0.0.1/test/t13_ph.jl N out [projectors|spectrum|all] [nev]   # N = 4..7 all/spectrum (v0.1.17)
```

依次检查：段算符逐元素、18 块谱（含交换宇称）、驻留模式与并发、宇称选择、KK/Γ² 边、
归一化共享、KK 项缓存、target 窗口完整性、统一入口，以及与 v0.1.0 golden 的谱/C2/边比较。

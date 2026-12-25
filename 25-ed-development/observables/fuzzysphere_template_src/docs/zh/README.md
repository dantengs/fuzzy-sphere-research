# Tcc v0.3.1 —— fuzzy sphere 上的 SO(5) DQCP：一套代码覆盖所有 N

English: README.md（原路径 `../../README.md`）（仓库首页） · 方法：[METHODS.md](METHODS.md) · coupling tuning 与已算数据：[DATA.md](DATA.md) · 到 v0.3.0 的开发记录：[DEVLOG_zh.md](../DEVLOG_zh.md)

本文与英文版逐节对应。学术名词保留英文原词。

Tcc 对任意 N（每个 flavour 的 orbital 数）计算 fuzzy sphere 上 SO(5) deconfined critical point 模型的 spectrum、
primary candidate（KK projection）、OPE coefficient 和 parity。**所有 N 走同一条代码路径。** 物理上唯一随 N 变化的分支，
是 C₂ cross-density 项在奇数、偶数 N 上的符号（`src/so5_c2_density_phase.jl`）。只影响速度和内存的选择，按问题规模决定
（`src/resources.jl`，METHODS §2.5），不按 N 决定。

v0.2.8 及以前，有几项计算是为个别 N 单独写的脚本（N11 的 half-integer sector 续算、N12 的省内存版、N12 按 sector 列表做的
full-Q 收缩……）。v0.3.0 把它们全部并入 library；它们之间的差别（算哪些 sector、哪些 L、Δ 截断到哪里、内存怎么管理）
现在都是同一个 TOML 文件里的键。v0.3.1（2026-11-06）又合并了 v0.3.0 之后为 N12 L2 写的 Stage B 脚本，包括：带续算的 partial
window checkpoint（stageB-v2.1-lean）、便宜的 window certificate（stageB-v2.2-lean），以及用 partial top window 做的
初步 KK/OPE（stageB-v2.1-prelim81）。三者现在都是 `[stageb]` 的键（§2，METHODS §11）。

**快速上手。** `julia deps/setup_env.jl` 一次建好环境（Julia 1.11；见 `deps/README.md`），然后
`julia --project=env --threads=8 bin/tcc.jl configs/quickstart_N5.toml` 几分钟内跑完 N = 5 的完整流程。想借助 AI coding
agent（Claude Code、Codex 等）学习、运行和检查这套代码，请看 [AI_GUIDE.md](AI_GUIDE.md)；agent 自己读的规则在仓库根目录的
`AGENTS.md`。

---

## 1. 代码结构

| 文件 | 内容 |
|---|---|
| `src/model.jl`、`ph.jl`、`seglib.jl`、`exchange.jl` | 模型；segment space（直接构建 / particle–hole 半量构建）；segment operator library；segment exchange X |
| `src/resources.jl` | v0.3.0：`ph_half` 与 `residency` 按规模自动选择 |
| `src/runner.jl`、`matvec.jl` | (s_A, s_B, L) block 的 spectrum、residency 模式、H 作用核 |
| `src/targets.jl`、`edges.jl`、`kkstage.jl`、`ZhouGenerator.jl`、`kk/KKProjection.jl` | KK target window、edge、vacuum fit、K² 分类 |
| `src/tuning.jl` | coupling tuning F(g) = 0 |
| `src/ope.jl`、`ope3.jl` | pipeline OPE；three-point insertion 与扩展 OPE |
| `src/parity.jl` | physical parity |
| `src/stageb.jl` | v0.3.0：Stage B —— (½,½) 与 (1,1) sector 算到 raw Δ 截断，KK、full-Q OPE、raw target；v0.3.1：extra-state window certificate、partial checkpoint、preliminary top window |
| `src/fullq.jl` | v0.3.0：integer sector 的 full-Q OPE |
| `src/post.jl` | v0.3.0：coverage、按 pair 的 target、ope3、parity 的驱动（原来是 `bench/` 下的脚本） |
| `src/plan.jl` | v0.3.0：计算说明（`[plan]`）与 step 调度 |
| `src/pipeline.jl` | pipeline stage、manifest、续算、出处记录 |
| `bin/tcc.jl` | 唯一入口 |
| `bench/*_run.jl` | 单个 step 的命令行形式（旧命令行仍可用） |
| `tools/ope3_parity_join.py` | 给 φ×φ tower 加 parity |
| `tools/data_inventory.jl` | v0.3.0：从各 run 的记录生成"算了哪些 sector、哪些数据"的清单 |
| `configs/production/N05.toml … N12.toml` | 以 plan 形式写出的生产计算；`inventory_index.toml`：生产数据目录 |
| `test/` | 测试（§5） |
| `analysis/` | KK 输出的 primary/descendant 分析，每种规则一个目录（A 硬切 —— blindpd，N5–12；B 线性权重；C 有界开关加家族检验 —— N12），以及 N12 φφJ channel；见 [ANALYSIS.md](ANALYSIS.md) |

`kk/` 与 `ope/` 目录保存早期生产代码（Zhou v0.0.5）的原样副本，`src/` 由它们移植而来；只有 `kk/KKProjection.jl` 被
`src/kkstage.jl` include，其余仅作对照，不会被运行。

## 2. 一个计算一个文件：plan

```toml
[run]
N = 8
g = 0.8903705662882018
out = "results/main/N8"

[plan]
sectors = "all"            # 或 [[0,0],[0,1],[0,2]]：integer (sA,sB) pair
lmax = 4                   # block L = 0..lmax（KK source）；KK target window 到 L = lmax+1
delta_max = 6.2            # target window 覆盖 Δ <= 6.2 的 KK source
half = true                # pipeline OPE 含 (1/2,1/2) sector
steps = ["coverage", "ope3", "parity", "parity_join", "fullq", "stageb", "rawtarget"]

[spectrum]                 # window（每个 block / X sector 的态数）
nev = 80
[coverage]                 # 扩大 window，直到每个 block 到 Δ >= 6.0（或已完整）
delta_cut = 6.0
kmax = 400
[targets]
initial_nev = 80
max_nev = 4000
[ope3]                     # 见 METHODS §9
int_ranks = [1, 2, 3, 4]
half_lmax = 3
[fullq]                    # 默认：run 的全部 pair；rank_max = 4
[stageb]                   # sector "half" = (1/2,1/2)，"11" = (1,1)
sectors = ["half"]
lmax = 4                   # KK source 与 OPE spin 0..4，raw window 0..5
raw_delta_max = 6.8
```

```bash
julia --project=env --threads=64 bin/tcc.jl N08.toml            # plan 中全部 step
julia --project=env --threads=64 bin/tcc.jl N08.toml stageb     # 只跑一个 step
```

* plan 展开成 pipeline 的键（`spectrum.blocks` = sector × L0..lmax，按字典序；`targets.source_delta_max`；`ope.half`）；
  同一个键给了两个不同的值会报错。没有 `[plan]` 的文件按原来的方式读，行为不变。
* **step**：`basis tune spectrum targets kk ope summary`（pipeline stage）、`coverage`、`targets_pairs`
  （`[targets_pairs] pairs = [[a,b],…]`：只算部分 pair 的 target window，供多个节点并行）、`ope3`、`parity`、
  `parity_join`、`fullq`、`stageb`、`rawtarget`。输出目录默认为 `<run.out>_<step>`（`<run.out>_stageb_<sector>`），
  可在该 step 的表里用 `out = …` 指定。
* 每个 step 都从自己的 checkpoint 续算；每个 checkpoint 都绑定其物理输入（N、g、basis SHA、window），续算不会混用不同输入
  的数据。pipeline 拒绝物理键不同的 run 目录。
* **记录**：pipeline 把 plan 写进 `manifest.toml`；其余每个 step 在输出目录写 `plan.toml`（plan、该 step 的选项、代码版本和
  commit）。`tools/data_inventory.jl` 由这些记录生成数据清单。

原来的独立脚本，现在都是 plan：

| 原脚本 | plan |
|---|---|
| `xy_half_extend.jl`（N5–10 half，N5–7 (1,1)） | `[stageb] sectors = ["half", "11"]`，`lmax = 4` |
| `xy_half_resume.jl`（N11 half，spin 0–3） | `[stageb] lmax = 3` |
| `xy_half_lean.jl`（N12 half，多作业并行算 window） | `[stageb] lmax = 1`；一个作业 `step = "windows"`、`windows = [0, 1]`，另一个 `[2]`，最后 `step = "all"` |
| `xy_half_lean.jl` stageB-v2.1-lean（partial checkpoint、`XY_STOP_AFTER_K`） | `[stageb] partial_checkpoints = true`（默认），`step = "windows"` 时 `stop_after_k = k` |
| `xy_half_lean.jl` stageB-v2.2-lean（`XY_EXTRA_STATES`、`XY_COMPLEMENT_TOL`、`XY_FINAL_POLISH_TRIGGER`） | `[stageb] extra_states = 4`、`complement_tol = 1e-6`、`final_polish_trigger = 1e-9`（默认）；设为 `0, 1e-10, 0` 即 v0.3.0 / stageB-v2-lean 的 certificate |
| `xy_half_prelim81.jl`（`XY_PRELIM_L2_PARTIAL`、`XY_PRELIM_COMPLEMENT`） | `[stageb] prelim_top_window = "<out>/windows/partial/L2_k081.ckpt"`、`prelim_complement = true` |
| `xy_half_rawtarget.jl` | step `rawtarget`（或 `[stageb] rawtarget = true`） |
| `xy_full_sources.jl` / `…_sectors.jl`（N12 的 `TCC_XY_SECTORS`） | step `fullq`，`[fullq] sectors = [[0,1],[0,2],[0,0]]`，`rank_max = 3` |
| `bench/targets_run.jl`（按 pair 算 target window） | step `targets_pairs` |
| N12 KK 补边、N11 定向 KK | pipeline 的 `plan.sectors`、`kk.pairs`、`kk.lmax` |

## 3. 生产计算
`configs/production/N05.toml … N12.toml` 写出每个 N 实际算了什么（sector、L、window、Δ 截断、后处理 step）；DATA.md §2
列成表，`docs/data/DATA_INVENTORY.md` 逐项给出数值和出处文件。生产数据本身由 Tcc v0.2.7 和当时的原脚本产出
（DATA.md §2.3）；§6 说明 v0.3.0 能重现它们。

## 4. 资源开关
见 METHODS §2.5：`basis.ph_half`（最大 segment sector ≥ 2000 → PH 半量构建）、`spectrum.residency`（segment basis
> 16e9 字节 → `pair`）、`threads.native_dim_max`（block 维数 2×10⁷）、Stage B 内存上限（Slurm 分配的 85 %）。按这些规则，
每个生产 run 得到的选择与当时相同。都可以显式指定。

## 5. 测试

| 测试 | 检查内容 |
|---|---|
| `test/regress.jl N out [golden]` | segment operator、有无 X 的 spectrum、residency 模式、KK/Γ² edge、与 golden 比较 |
| `test/t11_extend.jl`、`t12_gates.jl` | window 扩展；验收门槛 |
| `test/t13_ph.jl N out projectors` | PH 半量构建与直接构建张成相同的 multiplet 子空间 |
| `test/t14_v028.jl` | 审计 A3/A4：half sector edge 身份、上游摘要 |
| `test/t15_stageb_restart.jl` | 审计 A2：Stage B 续算复用 window、edge、projection；部分丢失的输出能补齐 |
| `test/t17_stageb_v031.jl N out OLD_TREE` | v0.3.1 的 Stage B 选项与 v0.3.0 对照（§6.1） |
| v0.3.0 回归（§6） | 整条计算链与生产代码对照 |

## 6. v0.3.0 与生产代码的回归对照
2026-11-02 决定：只做小 N 回归。在本机用与生产 run 相同的输入（相同 g、window、截断、选项）把完整计算链跑了：
N5 三次、N6 三次——
* **ref**、**ref2**：生产代码 —— Tcc v0.2.7（`bench/coverage_run.jl`、`ope3_run.jl`、`parity_run.jl`）加原脚本
  `xy_full_sources.jl`（7d131f7d）、`xy_half_extend.jl`（53d551e2，half 与 (1,1) 两个 sector）、`xy_half_rawtarget.jl`、
  `xy_half_lean.jl`（`XY_MAX_KK_L = 3`，即 N11/N12 的路线；只把它读 `/proc` 的内存遥测改成可移植写法）；
* **new**：v0.3.0，一个 plan 文件，`bin/tcc.jl`；另加一个 `[stageb] lmax = 3` 的 plan。

生产代码本身跨进程不逐位复现（多线程 BLAS 使最后几位、进而 eigenvector 的符号在进程间不同；见台账 11-01 Stage B 省内存版
回归）。所以 **new** 以 **ref** 与 **ref2** 之间的差异为基线来判断：数值按绝对值比较，每列统计符号翻转（只允许出现在 matrix
element 和本应为零的量上，如 singlet 的 C₂、精确 primary 的 K²），文本逐字比较。

**N5**

| 输出 | 行数 / 数值个数 | 生产代码跑两次：绝对值之差的最大值 | 生产代码 vs v0.3.0：同上 | 文本差异 | 符号翻转（列） |
|---|---|---|---|---|---|
| spectrum, coverage (`summary.tsv` energies/Δ/C₂; residual columns excluded) | 770 | 4.3e-14 (rel 3.7e-15) | 4.3e-14 (rel 3.9e-15) | 0 / 0 | C2 |
| KK projection (`projected_states`, `channel_coverage`, primaries) | 1286 | 1.8e-13 (rel 5.9e-12) | 1.5e-13 (rel 8.1e-12) | 0 / 0 | K2 |
| pipeline OPE, physics report | 48 | 1.7e-13 (rel 4.1e-12) | 6.8e-13 (rel 7.1e-12) | 0 / 0 | half_vs_integer_phi_energy_difference, ope.half_vs_integer_phi_energy_difference, signed_amplitude_arbitrary_phase |
| ope3 (all tables) | 781 | 2.6e-12 (rel 1.7e-11) | 9.9e-12 (rel 1.2e-11) | 0 / 0 | gates.QG_vacuum_forbidden, gates.T14_spin0_integer_vs_half, gates.T14_spin2_integer_vs_half, matrix_element, value |
| parity (states, KK modes) and φφ-tower join | 2445 | 1.8e-13 (rel 1.7e-11) | 1.5e-13 (rel 1.2e-11) | 0 / 0 | C2, K2 |
| full-Q integer sectors | 1644 | 8.6e-14 (rel 6.1e-12) | 6.9e-14 (rel 7.6e-12) | 0 / 0 | Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–4 | 1359 | 9.1e-14 (rel 2.0e-11) | 1.4e-13 (rel 1.1e-11) | 0 / 0 | me_1, me_2 |
| Stage B (1,1), spins 0–4 | 695 | 6.1e-14 (rel 8.1e-12) | 7.2e-14 (rel 1.6e-11) | 0 / 0 | me_1, me_2 |
| Stage B (½,½), spins 0–3 (N11/N12 route) | 1614 | 8.1e-14 (rel 2.0e-11) | 1.3e-13 (rel 1.1e-11) | 0 / 0 | me_1, me_2 |
| raw targets (15 binary edges) | 13260 | 1.7e-13 (rel 4.2e-11) | 9.4e-14 (rel 5.6e-11) | 0 / 0 | element |

**N6**

| 输出 | 行数 / 数值个数 | 生产代码跑两次：绝对值之差的最大值 | 生产代码 vs v0.3.0：同上 | 文本差异 | 符号翻转（列） |
|---|---|---|---|---|---|
| spectrum, coverage (`summary.tsv` energies/Δ/C₂; residual columns excluded) | 1521 | 1.8e-12 (rel 1.8e-13) | 5.2e-13 (rel 1.2e-13) | 0 / 0 | C2 |
| KK projection (`projected_states`, `channel_coverage`, primaries) | 1906 | 1.7e-12 (rel 3.6e-11) | 1.6e-12 (rel 4.2e-11) | 0 / 0 | K2 |
| pipeline OPE, physics report | 75 | 1.1e-12 (rel 2.5e-09) | 9.7e-13 (rel 5.4e-09) | 0 / 0 | half_vs_integer_phi_energy_difference, ope.half_vs_integer_phi_energy_difference, signed_amplitude_arbitrary_phase |
| ope3 (all tables) | 1049 | 9.5e-12 (rel 9.2e-11) | 1.9e-11 (rel 2.8e-10) | 0 / 0 | gates.T14_spin0_integer_vs_half, gates.T14_spin2_integer_vs_half, matrix_element, value |
| parity (states, KK modes) and φφ-tower join | 4402 | 1.8e-12 (rel 3.1e-11) | 1.6e-12 (rel 2.8e-10) | 0 / 0 | C2, K2 |
| full-Q integer sectors | 2386 | 1.5e-13 (rel 5.4e-11) | 1.7e-13 (rel 1.2e-10) | 0 / 0 | Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–4 | 1874 | 6.3e-12 (rel 1.0e-09) | 1.7e-12 (rel 1.7e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| Stage B (1,1), spins 0–4 | 1259 | 1.9e-11 (rel 2.7e-10) | 1.8e-11 (rel 1.4e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–3 (N11/N12 route) | 2263 | 6.3e-12 (rel 4.1e-10) | 1.9e-12 (rel 2.3e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| raw targets (15 binary edges) | 21210 | 1.3e-12 (rel 1.9e-09) | 1.3e-13 (rel 2.3e-10) | 0 / 0 | element |

**结论。** 两个 N 的每一组输出中，生产代码与 v0.3.0 之间的差异，与生产代码自己跑两次之间的差异同量级（绝对差 ≤ 2e-11；
离零较远处相对差 ≤ 3e-10，最小的 OPE 量在两种比较中都到 6e-9）；行数相同，没有文本差异；符号翻转只出现在 matrix element
（eigenvector 符号）和本应为零的量上（singlet 的 C₂、精确 primary 的 K²、应为零的门槛量）。排除了一个诊断列：full-Q 的
`source_support_count`（KK mode 中严格非零系数的个数），它取决于某个系数是 0 还是 ~1e-17，在生产代码自己的两次运行之间就已不同
（1 对 5）。v0.3.0 的身份字符串（SHA、binding、路径、代码版本）按设计与原脚本不同，不参与比较。

对照脚本和逐文件结果在 `test/regression_v030/`。

### 6.1 v0.3.1 的 Stage B 选项与 v0.3.0 对照（2026-11-06）
`test/t17_stageb_v031.jl 6 out OLD_TREE`（本机，8 线程，N = 6，g = 0.95，half sector，lmax = 2，raw L0–3；L1 的
D = 508，所以 window 走 Lanczos）。表中数值是四个导出文件所有非 SHA 单元格上 |abs − abs| / max(1, |x|) 的最大值：

| 对照 | raw_spectrum | projected_catalog、xy_blocks_raw | kk_coverage | 结果 |
|---|---|---|---|---|
| v0.3.0 对 v0.3.0（噪声基准：多线程求和顺序） | 0 | 4.9e-13 | 0 | — |
| A：旧键（`extra_states = 0`、`complement_tol = 1e-10`、`final_polish_trigger = 0`）对 v0.3.0 | 0 | 6.3e-13 | 0 | 通过（window 相同；≤ 10 倍噪声） |
| B：默认值对 v0.3.0 | 3.3e-15 | 3.1e-12 | 0 | 通过（≤ 1e-7）；每个 window 都由 `extra_states` 认证 |
| C：`stop_after_k = 1` 后重跑，对 B | 0 | 3.3e-13 | 0 | 通过：在 L0 干净停下，从 partial window 续算，partial 已清除 |
| D：partial top window（L3，24 态，frontier Δ 5.0）对 B | — | φ–J 控制量与 φ→J 矩阵元完全相同 | — | 通过：status 为 preliminary，去掉 117 个 KK source，partial 的 complement check 通过 |

lean 脚本本身在用于生产前已在集群上用 N8 做过回归（v2.1 为 R2 = 作业 6193，v2.2.1 为 R3 = 作业 6649，prelim81 为 6435；
见台账）。v0.3.1 本身尚未部署到集群。

## 7. 贡献者
仓库所有者（[dantengs](https://github.com/dantengs)）；Claude Code（[claude](https://github.com/claude)），编写 Tcc v0.0.1–v0.3.0；
Codex（[chatgpt-codex-connector[bot]](https://github.com/apps/chatgpt-codex-connector)），编写了 Tcc 所依据的 Zhou v0.0.x 代码。
详见 AUTHORS.md（原路径 `../../AUTHORS.md`）。

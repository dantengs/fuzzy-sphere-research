# Tcc 输出的 primary/descendant 分析（`analysis/`，2026-11-06）

English version: [../en/ANALYSIS.md](../en/ANALYSIS.md)。运行命令见 [analysis/README.md](../../analysis/README.md)。

Tcc 的 KK 步骤（METHODS §7）对每个 guarded eigenstate 给出 lowering generator 到相邻 L 各态的矩阵元 M_ts。哪些
eigenstate 是 primary、哪些是 descendant，是之后根据这些导出矩阵另行判定的。2026-10-21 至 11-06 之间先后形成了
三种规则，代码分散在几处、有多个版本。本目录**按规则**整理：每种规则一个目录，放最终版代码、冻结的规则和测试，
以及所有使用这条规则的后续步骤。

## 1. 三种规则

三种规则都按能量差 ω = Δ_t − Δ_s 把 generator 分成 lowering 部分 K 和 raising 部分 P，并先去掉 |ω| ≤ atol 的等能带。
等能带对应角动量 L^μ，与 D 对易。primary 的判据是 κ = λ(K†K)/(2Δ̄)：在 (SO(5) C₂, L, P) 固定的 sector 里，K†K 的小本征值。

| | 规则 A：硬切（`hardgate/`） | 规则 B：线性权重（`n12_blind_weighted_kk/`） | 规则 C：有界开关（`n12_blind_switch_kk_v3/`） |
|---|---|---|---|
| K | ω < 0 时 K_ts = M_ts | K_ts = (1 − ω)/2 · M_ts（arXiv:2611.03817 式 (4.2)） | K_ts = f_w(ω) M_ts，f_w = clip((w − ω)/2w, 0, 1)，w ∈ {0（即 A）, 0.25, 0.5} |
| 门槛 | 由 N6–10 的 log₁₀ κ 直方图谷值确定（`blindpd/thresholds.py`）：**κ_c = 0.04217** | 固定网格 0.01 / 0.03（中央）/ 0.10 | 同一个 κ_c = 0.04217；稳定带取它所在的谷值 bin [0.0316, 0.0562] |
| 逐态判定 | 低 κ 子空间中的原始能级权重 ≥ 0.90；descendant span 选项 B，到第 7 级；跨 N 追踪（跳变 ≤ 0.3） | 权重 ≥ 0.90：两种加权方式在 0.01 都达到为 robust，在 0.10 都达不到为不支持 | 3 种方法 × 3 个门槛下判 robust / sensitive / low |
| 家族 | descendant span（`blindpd/descspan.py`，规则 `docs/RULES_descendant_span_v1.md`） | — | `family/`：K 像的父态非相干传播；`family/coherent/`：用带符号的 P 映射逐级生成后裔子空间，按 sector 做 Löwdin 分解 |
| 尺寸 | N5–12 | N12 | N12 |
| 状态 | 2026-11-11 前为正式结果（gate090，blindpd v0.5.1）；2026-11-12 起**正式结果改为它的纯盲重跑 `pure_blind/official_R1`**（同一规则，分类、轨迹和 701/707 条 OPE 曲线逐位相同） | 已审查，**被 C 取代**（§3） | 最新分析，尚未解盲 |

**规则 A 的纯盲重跑（2026-11-12，`analysis/pure_blind/`）。** blindpd v0.6.0_pureblind 做了三处改动：去掉多 N 生产行表 `per_N_rows.csv`（CG 由 `so5cg.py` 用 SO(5) 群论计算，Z 和回归行读各 N 自己的文件）；删掉对照代码；在从未读过论文数值的独立会话中执行。用 v0.5.1 规则（R1）重跑 N5–12 的 blind_v9 结果，原始能级分类、162 条轨迹、S3/S4 最终类别和 707 条 OPE 曲线中的 701 条逐位相同。其余 6 条的差别只来自群论 CG 表更完整：35′ 改用 s0_s2 副本，并新增两条通向 105 表示的曲线。`so5cg.py` 已经过第二方复核。详见 `analysis/pure_blind/README.md`。

w = 0 的规则 C 就是规则 A 的拆分。规则 C 在保存窗口内是精确的：只有当所有出边的 frontier 都高于 Δ_s + 0.5 时
才使用这个 source，所以窗口外的 target 都满足 ω > w，f = 0。规则 B 没有这个性质，它的 Gram 矩阵只是全空间 Gram 的下界。

## 2. 各目录的内容与来源

### 规则 A：`hardgate/`（blindpd v0.5.1）
| 部分 | 内容 | 来源 |
|---|---|---|
| `blindpd/`、`tests/`、`config/{blind_v7,descendant_span_v1,harden_v1}.json`、`docs/`、`cluster/`、`tools/ds_dryrun_report.py`、清单 | 冻结的流水线：逐 block 的 spectrum 与 KK、门槛、原始能级分类、descendant span、跨 N 追踪、精确 OPE 重收缩、harden 检查、S3/S4 消解；`python -m blindpd.formal` 一次跑完 | blindpd v0.5.1 发布版（2026-11-02 冻结），未改动（`CODE_MANIFEST_v0.5.1.sha256` 仍然成立） |
| `config/blind_audit_v1.json`、`…_gate085.json` | 正式 N5–12 运行的 config（N12 = 主链 3889）及其 0.85 门槛变体，保持冻结原样 | 2026-11-01 的 N ≤ 12 审查 |
| `config/*.template.json` | 同两份 config，输入根目录换成 `${AUDIT_INPUTS}`、`${PIPELINE_INPUTS}`、`${NLE10_RELEASE}`、`${XY_MISSING}`、`${REPO_ANALYSIS}`，由 `analysis/tools/localize.py` 填入 | 新增 |
| `tools/kappa_threshold.py` | 由 N6–10 原始 KK 预登记的 κ_c。规则 C 和 φφJ 把它的输出 `threshold_from_raw.json` 当作冻结输入 | 原为 2026-10-28 N12 分析中的 `threshold()` 一步，现独立成工具 |
| `channels/phiphiJ/` | N12 φφJ：先按量子数和 KK 支持选定 φ、J，再做收缩；两条 checkpoint 路线（3663 正向、6436 prelim81 投影）；对门槛、κ 和 L2 前缀（81/54/27）的敏感性；`ADOPTED_VALUE.json` 和采用那次运行的冻结记录 | 2026-11-06 的 N12 φφJ 分析；`analyse.py` 中 4 个本机路径改为命令行参数 |
| `comparison/unblind.py` | 与已发表表格对照（含 Table III 数值）；只能在冻结结果上运行 | blindpd v0.5.1 |

更早的版本（v0.3.x–v0.5.0）没有放进来。v0.5.1 只改了写法：v0.5.0 与 v0.5.1 的
gate090 输出逐字节相同（`FROZEN_CODE_v0.5.1.json`）。

### 规则 B：`n12_blind_weighted_kk/`（v2，Codex 所写）
`run.py`（freeze | run）、`diagnose_transitions.py`（以 T 定标的跃迁诊断）、`review_mixed_descendants.py`（对照规则 A 的
N12 输出，复核 2026-10-28 的混合态家族）、`protocol.md`、`freeze_v2.json`、`REPORT.md`、`REVIEW.md`（2026-11-05 审查）、
`audit/preflight/`。来源：Codex 分支 `codex/n12-blind-weighted-kk`（2026-11-05）。

### 规则 C：`n12_blind_switch_kk_v3/`
| 步骤 | 文件 | 输出 |
|---|---|---|
| 拆分与 primary 候选 | `run.py`、`test_v3.py`（6 项测试）、`protocol.md`、`freeze.json`、`audit/preflight/`（首次冻结，跨 Casimir 检查改为相对门槛之前） | `results/{states,modes,sectors}.csv`、`anchors.json` |
| 冻结后读出 | `summarize.py`（与规则 B 对照）、`spectrum.py`（逐能级；SO(5) 表示由 s0_s{k} ⇔ λ₂ = k 确定）、`modes_readout.py`（47 个集中方向 + 13 个分散方向）、`charge_fit.py`（描述性） | `levels.csv`、`mode_levels.csv`、`charge_fit.json` |
| 非相干家族检验 | `family/{family.py, test_family.py, readout.py, protocol.md, freeze.json}` | `family/results/` |
| 相干家族检验 | `family/coherent/{coherent.py, test_coherent.py, readout.py, protocol.md, freeze.json}`、`audit/preflight_probe/` | `family/coherent/results/` |
| 报告 | `REPORT.md`、`REVIEW.md`、`ANALYSIS_N12.md`、`family/REPORT.md`、`family/coherent/REPORT.md`、`HANDOFF_20261105.md` | — |

来源：同一分支，2026-11-05 编写（在该分支上尚未提交）。B、C 两个目录保留原名，因为冻结代码
`summarize.py` 按 `../n12_blind_weighted_kk/results` 读取 B 的结果。

B、C 的 `results_receipts/` 保存 2026-11-05 那次运行的 receipt 和 summary，复跑时不需要结果表也能对照。结果表本身不提交。

本机路径：冻结记录里原本写有冻结时那台机器的绝对路径。这些根目录已换成占位符 `${NAME}`（`analysis/tools/redact.py`），
`analysis/REDACTIONS.json` 记下每个文件原样和脱敏后的 SHA-256（共 18 个文件）。有私人根目录文件时，`redact.py restore`
可以逐字节还原原件，冻结检查就在还原后的副本上运行。

### 没有放进来的
- 2026-10-25/28 的 N12 包装脚本（dual gate、main chain、latest 三套）：经 ssh 从集群取数、工作簿、交付检查，以及对 v0.3.5 / v0.5.0 运行的独立复核。后续工作只依赖
  其中的 κ 门槛一步（已成为 `tools/kappa_threshold.py`）；正式的 N12 分类包含在 N5–12 的 gate090 运行里；
- 2026 年 9 月 Zhou 时期的盲轨迹与 VST 对照，早于 Tcc 及其 KK 步骤；
- 相干家族秩的 2%–10% 奇异值门槛重数（2026-11-05 在会话中临时运行，未保存）；
- 所有数据。输入是 Tcc 的 KK 导出（`cluster/export_kk.jl`）、Stage B / OPE 导出和 run 的 physics 表；
  `paths.example.json` 给出路径文件的键。

## 3. 结果摘要

**规则 A，正式运行 gate090（blind_audit_v1，2026-11-01/02）**，各 N 的 primary 数：

| N | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|
| primary（+ primary_resolved） | 48 | 53（+1） | 55 | 56 | 57 | 64 | 64 | 53（+4） |
| descendant | 166 | 191 | 187 | 173 | 166 | 172 | 176 | 155 |
| 能级总数 | 292 | 382 | 391 | 369 | 349 | 336 | 329 | 264 |

其余能级为 mixed，或只有部分家族覆盖、没有家族覆盖。2026-11-02 的规则核查确认判定规则里不含答案。但冻结规则前看到过
部分论文标签，所以论文中不能称为“盲分析”或“预注册”。

**规则 B**（N12，2026-11-05 审查）：实现正确（复跑逐字节一致，独立重算差 1.4e-14）。方法有三处问题：
1. 有限尺寸下后裔能隙 ω ≈ 0.7–0.9，primary 自身的 P 跃迁漏进 K，T 在门槛 0.01 下失去支持。
2. K 无界，结果依赖窗口。
3. “硬切更接近共形代数”这句结论比较的是两种不对等的对易子检验，已撤回。

**规则 C**（N12）：
- **primary 支持：** 192 个可判态中 47 个 robust、2 个 sensitive、143 个 low。hard 与两种开关宽度在 9 个“方法 × 门槛”
  组合下给出相同结果。J、T 锚点通过。T 落在 Δ ≈ 3 只是 g 调参条件的复现，不是独立检验。中央低 K†K 子空间是 60 维：
  47 个方向集中在单个原始能级上，13 个方向分散在 2–3 个 low 能级上。
- **非相干家族检验：** 47 primary / 76 robust descendant / 68 mixed。后裔能隙每级 0.99、2.03、3.01、4.18。完整槽计数
  闭合：预期 103，占据 99.2。要计数闭合，13 个分散方向必须计为 primary。
- **相干家族检验：** 完整槽秩 103/103，无缺额。冗余比 ≤ 0.021，禁止槽 ≤ 0.023。检验区内残差 ≤ 0.078，家族间 cos² ≤ 0.016，
  即没有漏判、没有重复计数。逐态：47 P / 69 D / 40 mixed / 36 uncovered，uncovered 全部在 Δ ≥ 5.08。两种家族检验都判为
  D 的 62 个态，家族和级完全一致。

**N12 φφJ**：f = 0.7623487，λ_iso = 1.0781239。两条路线一致，所有敏感性变体下数值都不变（DATA.md，N12）。

## 4. 仓库副本的回归（2026-11-06，本机 Windows）

| 检查 | 结果 |
|---|---|
| blindpd 测试（`test_units`、`test_harden`、`test_fixes_v041`、`test_descspan`、`test_regression_kk`） | 全部通过（KK 回归：44 个 channel，K² 最大相对差 4.1e-15） |
| A：用本地化后的 `blind_audit_v1` 跑 `blindpd.formal`，对照 `gate090_v051` | 50 个文件中 45 个逐字节一致；其余 5 个（`run/`、`harden/`、`resolve/` 的 MANIFEST，`harden_config.json`，`harden/SUMMARY.json`）只差路径和日期；1447 个输入哈希全部相同 |
| `tools/kappa_threshold.py` 对照 2026-10-28 的 `threshold_from_raw.json` | 逐字节一致（κ_c = 0.042169650342858224，2851 个模式） |
| B：`run.py`、`diagnose_transitions.py`、两项复核 | 7 个输出逐字节一致；两份复核 receipt 只差其中记录的绝对路径（哈希相同） |
| C：测试、`run.py` 与 4 个读出、`family/`、`family/coherent/` | 测试全部通过；11 + 10 + 10 个结果文件与 2026-11-05 逐字节一致 |
| φφJ `analyse.py`（Python 3.14，Julia 1.11.7） | 13 个解码文件和 `STATE_SELECTION.json` 逐字节一致；`RESULT.json` 只差 399 个读取文件的路径（哈希相同）；λ_iso = 1.078123899460343 |

## 5. 限制
- 只有规则 A 跑过 N5–12；规则 B、C 只跑过 N12，因此还没有有限尺寸外推。
- 本仓库中没有任何规则与文献标签做过解盲对照。解盲用 `comparison/unblind.py`，并且只能作为冻结后的独立步骤运行。
- 规则 C 缺 L = 4 的 block，Δ ≈ 5.8 以上的态没有覆盖。
- 规则 A 的 config 键 `L_max`、`null_singular_value`、`bin_width_log10` 有一部分写死在代码里（RELEASE_v0.5.0 §3）。

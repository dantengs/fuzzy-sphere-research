# blind_pd_pipeline v0.5.0-dev：后裔空间规则 descendant_span_v1 的实现与干跑（2026-10-25）

本目录由 v0.4.1 复制而来，实现了已冻结的 `descendant_span_v1`。代码改动见 `docs/CHANGES_v0.5.0-dev.md`，干跑结果（选项 B / A / S1′，并逐案报告 24 个双通过）见 `docs/DRYRUN_descendant_span_v1.md`。config 中没有 `descendant_span` 时，本版本与 v0.4.1 逐字节等价。代码清单为 `CODE_MANIFEST_v0.5.0-dev.sha256`；v0.4.1 的 manifest 和 `FROZEN_RULES.sha256` 原样保留，作为来源记录。这是开发版本，干跑结果不是正式结果。

---

# blind_pd_pipeline v0.4.1：复查缺陷修复分支（2026-10-25）

本目录由 v0.4.0 分支复制而来，修复了代码复查中的 R1–R6；改动、验证和逐项差异归因见 `docs/CHANGES_v0.4.1.md`。另外，这里冻结了后裔空间修订规则：`config/descendant_span_v1.json`、`docs/RULES_descendant_span_v1.md`，sha 登记在 `FROZEN_RULES.sha256`。这套规则尚未实现，留给 v0.5.0-dev。代码清单见 `CODE_MANIFEST_v0.4.1.sha256`；v0.4.0 的清单原样保留，作为来源记录。

运行方法与 v0.4.0 相同，cwd 设为本目录：
```
<冻结 venv>\python.exe -X utf8 -B tests\test_fixes_v041.py
<冻结 venv>\python.exe -X utf8 -B -m blindpd.run <gate090.json> <新目录>
<冻结 venv>\python.exe -X utf8 -B -m blindpd.harden config\harden_v1_on_v041run.json <新目录>
```

以下是 v0.4.0 的原说明。

---

# blind_pd_pipeline v0.4.0：冻结后的强化检验分支（2026-10-25）

本分支依据 `E:\CodeXFiles\DQCP_vstmixing\BLIND_PD_ENHANCEMENT_HANDOFF_20261025.md` 的 T1–T7，在**冻结的 v0.3.5 结果之上**新增一层强化检验 `blindpd/harden.py`。

- **性质**：保留盲规则的独立强化检验，也就是冻结后的方法修订。由于部分论文标签此前已被看过，**不能**称为严格独立的盲分析。
- **原有内容不改**：原有输出、κ 阈值、0.90 权重门槛、家族规则、跟踪方法、OPE 数值都不变。新标签、证据和原因单独写出。
- **没有读取**任何已发表的表格，也没有使用解盲目录或 weight_gate 分支的报告。

## 基线与环境
- **基线**：`E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090`。这是 v0.3.5 在 N5–12 上的运行，w=0.90，由另一个会话在 Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3（Windows）下完成。源码快照的 21 个代码文件与 `blind_pd_pipeline/CODE_MANIFEST_v0.3.5.sha256` 逐字节一致。
- **运行环境**：使用同一个冻结 venv（`...\N12_blind_dual_gate_20261025\.venv`），并加 **`-X utf8`**。原因是 `run.py` 读配置时没有指定编码，Windows 上默认按 GBK 解码，会把中文路径读成乱码。
- **代码改动**只有三处：
  - `spectrum.analyse_size` 新增可选参数 `extra`：只把内部对象交给强化层，返回值不变；
  - 新文件 `blindpd/harden.py`、`tests/test_harden.py`；
  - 版本号改为 0.4.0。

## 运行
```
cd <本目录>
<venv>\python.exe -B tests\test_units.py
<venv>\python.exe -B tests\test_harden.py
<venv>\python.exe -X utf8 -B -m blindpd.harden config\harden_v1.json results\<新目录>
```

## 回归（全部通过）
- **`results/regress_run_on_gate090/`**：用本分支代码在基线配置上重跑 `run.py`。20 个输出与 gate090 **逐字节相同**（MANIFEST 除外），说明 `extra` 参数没有副作用。
- **harden 内部门槛**：在 N5–12 上重算 `analyse_size`，每个副本的分类都与基线完全相同，权重差 ≤1e-9；primary 模式按 pid 对齐后，Δ 差 ≤1e-9。
- **溯源门槛**：基线的全部输出 sha、KK/physics 输入 sha，都与基线 MANIFEST 一致。

## T1–T7 完成情况
| 项 | 状态 | 做了什么 / 结果 | 没做的、缺数据的 |
|---|---|---|---|
| T1 双通过 | **完成**（整数扇区） | `pass_P` 和 `pass_D` 分开判定。同副本双通过 24 个（N5 15、N6 4、N7 1、N12 4；N8–11 为 0），归并为 17 个物理能级；跨副本分裂 1 个（N5 35 L1⁻ 6.124）；stageB 与整数扇区之间的 P/D 冲突 0 个。**原因分类**：24 个副本里 23 个属于 overcomplete，即该 (C2,X,P) 扇区中 primary 维数加后裔有效维数超过了扇区维数，后裔空间填满了扇区，w_D≈1 失去区分力，应算作“信息不足”而不是反证；另 1 个属于 near_overlap（N7）。**N12 的 4 个全部是 overcomplete。** 另有 56 个投影 primary 模式本身落在后裔空间里（‖Π_D v‖² ≥ 0.9），其中 38 个 Δ≤6.25。 | stageB（half、11ext）本身没有做强化 |
| T2 逐态代数 | **部分完成** | 对 4194 个源态计算 Σ_A‖P_Aψ‖² − ‖K_Aψ‖² − 6Δ。P 部分利用导出的全空间像 Gram，是**精确值**；K 部分在守护条件下完整（4159 个态满足，35 个缺边）。**控制态随 N 收敛**：φ 从 0.21（N6）降到 0.059（N12），T 从 0.089 降到 0.028，J 从 0.22（N5）单调降到 0.049（N12）。残差随 Δ 增大并变负（中位数：Δ 3–4 为 −0.15，Δ 5–6 为 −0.41），与 FFK 2024 Fig.10–11 的 UV 截断行为相符。投影模式的窗口外部分只有上界。**只作信息展示，不进入修订分类**：目前没有独立依据可以确定接受容差。 | 分量级的 [K_μ,P_ν] 与 [D,K] 算符检验；S 参与了定标，不能作为独立证据 |
| T3 窗口 | **部分完成**（只做缩窗） | 每个源窗口和目标窗口都去掉顶部 ΔΔ = 0.25 和 0.5，重新分类并重配模式。Δ≤4 的能级和模式**全部稳定**；不稳定的集中在接近窗口顶端处。Δ≤6.25 内：323 个能级、79 个模式被标为不稳。结论只能写成“对现有窗口的截断稳定”。 | 扩窗比较需要补算更大的窗口；N12 (0,0) L3→L4 边仍然缺失（3889 未完成），该窗口的 P 不予认证（原本就是 unguarded） |
| T4 κ | **完成** | 逐扇区局部谱隙：gap_x3 有 814 个，no_clear_gap 有 123 个。直方图规则变体（bin 宽 0.2/0.25/0.3、起点三档、pool 为 N6–10 或 N6–12）给出阈值 0.028–0.045，是基线的 0.67–1.06 倍；谷底计数为 5–17，**不是空 bin**，所以汇总直方图本身不能证明存在物理谱隙。向量层面 ÷3/×3 都稳健的模式：1397/1595。绝对截断 K²≤0.25 和 ≤0.17 分别比 κ 规则少选 40 个和 65 个模式（都在高 Δ 处），没有一个模式是只被绝对截断选中的。 | — |
| T5 随 N | **完成**（只汇总，不拟合） | 162 条轨迹：no_flag 47、window_sensitive 29、insufficient_points 28、conflict 26、identity_ambiguous 19、kappa_sensitive 13。低能主轨迹（φ、T、S、stress、J、30、35、55 的最低轨迹）全部是 no_flag。 | 跨 N 的波函数重叠认证（没有共同嵌入） |
| T6 近短化后裔 | **完成** | 在 Δ≤6.25 内，按 FFK 式 (3.2) 的 λ<1 条件找到 19 个候选：12 个的父态在有限 N 下低于幺正下限（λ≤0），5 个的实测 K² 远小于 λ（排除），2 个的 K² 高于区间，**没有一个“与近短化后裔相符”**。**归一化检验**（独立于定标）：守护后裔能级的实测 ⟨K²⟩/λ_pred，在 level 1 时中位数 1.001（四分位 0.97–1.06，94 个），level 2 时 1.005（0.90–1.08，54 个）。这说明我们的 K² 与 FFK 的 \|K\|² 归一化相同，生成元在低能后裔上符合共形表示的预言。level 3、4 偏低（0.68、0.51），多半来自窗口截断和混合。 | — |
| T7 判定层 | **完成** | 修订分类见 `T7_levels_revised.csv`：保留原 `cls`，新增 `revised_class` 和 `revised_reason`。原有 457 个 primary 能级中：393 个仍为 primary；17 个改为 ambiguous_primary_descendant_overlap，1 个改为 ambiguous_cross_copy_split；38 个改为 primary_uncertain_window，8 个改为 primary_kappa_sensitive。另有 31 个 descendant 改为 descendant_uncertain_window。模式状态见 `T7_primary_modes_status.csv`。OPE：3646 个可发布行中有 555 个标为 caution（窗口 271 个、κ 183 个、模式在后裔空间中 101 个），见 `T7_ope_rows_identity_status.csv`。 | — |

## 运行历史（如实记录）
- run1（已作废）：T1 扇区诊断使用了全部 κ 选中的模式，包括 Δ_max 以上的，导致 near_overlap 被夸大（1078 个扇区）。
- run2（已作废）：改为只用 Δ≤Δ_max 的模式后，near_overlap 仍是 611 个。原因是把后裔空间截到扇区行之后直接做 QR，把约 1e-16 的跨扇区泄漏放大成了完整方向。
- run3（已作废）：改为只保留奇异值大于 0.5 的方向后，near_overlap 为 10 个、overcomplete 为 26 个。T6 中 λ≤0 的条目被误标为候选。
- **run4 = `results/harden_v1_on_gate090/`（最终版）**：在 T6 中增加了 `parent_at_or_below_unitarity_bound` 状态，双通过的原因也写进了 `revised_reason`。

这些修正都是看到结果之后才做的，但它们只涉及诊断与展示。从 run1 到 run4，所有 `revised_class` 与 run1 逐行相同（run1 到 run3 之间，除 T1 扇区表外，其余输出逐字节相同）。

## 主要文件（`results/harden_v1_on_gate090/`）
`SUMMARY.json`、`MANIFEST.json`；`T1_*`（逐副本双通过、扇区重叠诊断）；`T2_*`（逐态与逐模式的代数残差）；`T3_*`（缩窗）；`T4_*`（局部谱隙、规则变体、向量对应、绝对截断）；`T5_track_status.csv`；`T6_*`（候选、归一化检验）；`T7_*`（修订能级、模式状态、OPE 状态、分类迁移）。

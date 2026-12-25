# 权重门槛 0.90 → 0.85：独立结果分支

2026-10-25。依据对话“理解盲分析结果”和正式冻结的 v0.3.4，覆盖 N5–11、Δ≤6.25、L≤4。本次是解盲后的阈值敏感性分析，不能称为一次新的独立盲实验。

## 结果

0.85 减少了原始能级的混合标签，但没有改变 primary 模式、算符轨迹、OPE 数值或已有外推。N5–11 的 2,448 个去重物理能级中，199 个改变分类，比例为 8.13%。

| N | primary 0.90→0.85 | descendant 0.90→0.85 | mixed 0.90→0.85 | nonprimary 0.90→0.85 | 改变分类的能级 |
|---|---:|---:|---:|---:|---:|
| 5 | 54→57 | 186→192 | 33→28 | 18→14 | 11 |
| 6 | 54→60 | 201→216 | 65→43 | 62→63 | 28 |
| 7 | 55→65 | 187→201 | 74→46 | 75→79 | 33 |
| 8 | 56→64 | 175→191 | 85→63 | 53→51 | 29 |
| 9 | 57→67 | 166→189 | 85→58 | 41→35 | 39 |
| 10 | 64→73 | 173→194 | 66→42 | 33→27 | 34 |
| 11 | 64→73 | 176→192 | 62→44 | 27→20 | 25 |
| 合计 | 404→459 | 1264→1375 | 470→324 | 309→289 | 199 |

N5 另有 1 个 not_KK_source 能级，两版都无法认证；其余 N 无此类能级。nonprimary 合并了家族覆盖不足的两个子类，逐类数字见 `comparison/class_counts_per_N.csv`。stageB 是重叠的另一套扇区观测，不与此表重复相加；它的 2,607 个观测中有 238 个改变分类。

199 次分类变化具体为：mixed→primary 51、mixed→descendant 66、mixed→nonprimary 29、nonprimary_partial_family_coverage→descendant 49、descendant→primary 4。

## 0.9 在代码中控制什么

运行链为 `blindpd.run` → `spectrum.analyse_size` → `tracking.build_tracks` / `fits.fit_series` / OPE 收缩。新配置为 `config/blind_v5_weight085_20261025.json`。真正执行的键是 `raw_class_weight`；`raw_class_rule.gate` 是同步更新的描述性元数据。

κ=K²/(2Δ) 的分布谷底先确定 primary 子空间。该 κ 门槛始终是 **0.042169650342858224**，不是本次修改的 0.9。对子空间投影后，原始本征态按如下顺序分类：

1. 守护 KK 源且 wP≥gate：primary。
2. 否则 wD≥gate：descendant。
3. 否则不受 KK 覆盖：unclassifiable。
4. 否则 wP≤1−gate：nonprimary，并用 wD≤0.3 区分家族覆盖不足的子类。
5. 其余：mixed。

因此 gate 从 0.90 降至 0.85，也把 nonprimary 的 wP 上界从 0.10 提高到 0.15；其影响不只是让更多 mixed 变为 primary。

primary 模式是在更早的 κ 投影步骤产生的。权重门槛只改变原始能级的标签和家族挂接，不会增加新的投影模式。重跑证实，两版的 `primary_tracks.csv`、`primaries_per_N.csv`、`primary_modes_all_copies.csv`、`family_spans.csv`、三套主要 OPE 行表及 `ope_curves.csv` 等 **13 个输出逐字节一致**。162 条 primary 轨迹、707 条 source OPE 曲线及其原有拟合均不变。

输入沿用原配置：整数 KK 为 `inputs/kk_export_20261021/export/N{N}`，物理定标为 `inputs/physics_Nle11_20261023/N{N}`，整数 OPE 边为 `inputs/ope_export_20261021/export/N{N}`；half 和 11ext 的窗口、生产行、rawtarget 路径均逐项沿用 v5 配置。原始谱来自保存的本征能级；primary 模式的 Δ 是投影态能量期望，两者不能混用。

## 判定优先级产生的直接翻转

wP、wD 是对两个构造子空间的投影权重，并不保证互补或相加为 1。已有算法优先判 primary。降门槛后，下列 4 个物理能级从 descendant 变为 primary：

| N | 表示 | L | P | Δ | 说明 |
|---|---|---|---|---|---|
| 5 | 14 | 2 | − | 5.251374 | 原有某副本 wD≈1，wP≈0.88；新门槛首先命中 P |
| 5 | 35 | 3 | − | 4.857234 | 原有某副本 wD≈1，wP≈0.864 |
| 6 | 35 | 1 | − | 4.473993 | 原有某副本 wD≈1，wP≈0.854 |
| 8 | 10 | 2 | + | 5.518306 | 同一副本 wP=0.884328、wD=0.998740 |

去重时按分类优先级选择代表副本；前三行的代表块也发生切换，所以跨版本比较代表行的 wD 会看到较大变化，不能解释为底层投影改变。逐副本证据见 `comparison/direct_flip_copies_090.csv` 和 `_085.csv`。

整数副本间分类冲突从 61 个物理能级降至 41 个；stageB 与整数观测的分类相同数从 2440/2607（93.59%）升至 2477/2607（95.01%）。但直接 P/D 跨扇区冲突由 0 处增至 2 处，均为表示 10、L2、P+：N7 Δ=5.522798，half 判 P、integer 判 D；N8 Δ=5.518306 则相反。详见 `comparison/cross_sector_PD_conflicts_085.csv`。

## 与原论文的对照

盲流程完成并冻结 MANIFEST 后，单独调用原 `blindpd.unblind`。未用论文标签调 κ、权重门槛或其他规则。

Table VI 的 N10 对照：一致 **87→87**、部分混合 **9→6**、明确分歧 **3→6**，论文留空 30 项不变。新增的三项明确分歧为：

| 表示 | L | P | 论文 Δ | 论文标签 | 0.90 | 0.85 |
|---|---|---|---|---|---|---|
| 35 | 3 | − | 5.015 | D | mixed | primary |
| 35 | 1 | − | 4.448 | D | mixed | primary |
| 35 | 3 | − | 4.622 | P | mixed | descendant |

Table III 的 φφT、φφS、φφJ、φφstress 数值和误差不变。与论文一致率本身不用于选择阈值。

## 后续稳定谱与 OPE 筛选

复用原 `Nle11_stable_spectrum_OPE_20261023` 的续接和身份检查，核心窗口仍为 N7–11。四种续接方案、替代分配代价差>0.05、残差<0.3、κ 稳定性、父 primary 证明、副本一致性均保留；只把该步骤中的 `MIN_WEIGHT` 从 0.90 改为 0.85，与新的原始分类一致。

| 指标 | 0.90 | 0.85 |
|---|---:|---:|
| 能级续接通过的轨迹 | 222 | 222 |
| P（含 3 条表示未唯一确定的轨迹） | 41 | 44 |
| D（同一父态、同一级数） | 77 | 85 |
| P/D 未定 | 104 | 93 |
| 表示明确的稳定 P/D 主表 | 115 | 126 |
| 主表内非对照且近期三步差分幅度缩小 | 80 | 90 |
| 稳定 OPE 物理通道 | 76 | 76 |

三条新增稳定 P 为 `14|L1|P+1|b1`、`35|L3|P-1|b1`、`35|L4|P-1|b1`。D 净增 8 条，实际是 9 条 U→D，另有 1 条 D→U；后者是表示 10、L2、P+、N11 Δ=5.491971 的轨迹，受 N8 分类翻转影响，不再通过整段的 D 身份检查。完整逐轨迹结果见 `comparison/stable_spectrum_comparison.csv`。

OPE 身份候选物理组从 155 增至 168，但新增 13 组均未通过原有副本一致性要求，所以最终 76 个物理通道的集合完全相同。每版重放 5,173 条 OPE 来源行，以物理身份键重新匹配当前 CSV 行号；未沿用旧环境中可能变化的行序。副本一致性容差仍为 10⁻⁶。近期差分缩小的 OPE 通道仍为 66 条。

这里的“稳定”指原身份筛选规则通过；近期差分缩小也不等于可靠的 N→∞ 外推。既有数列和拟合不因阈值变化而改善；新增谱尚未另做系统拟合和换窗误差评估。

## 校验与复现

- 原版 20 个代码文件、20 个输出和 1,382 个输入文件的 SHA 全部通过。原配置和结果均保留。
- KK 回归覆盖 1059 个通道，最大相对 K² 差约 5.4×10⁻¹⁵；守护源 ID 零不一致。单元测试通过。
- 原结果环境为 Python 3.10.12 / NumPy 2.2.6 / pandas 2.3.3；本次为 Python 3.14.6 / NumPy 2.4.6 / pandas 3.1.0。因此另跑同环境 0.90 基线作为控制：2,448 个物理能级分类零变化，wP 最大差 3.2×10⁻¹⁵，707 条 OPE 曲线的逐 N 系数最大差 4.1×10⁻¹³、拟合截距最大差 1.3×10⁻¹²。两套门槛之间的比较使用同环境结果。
- 新 0.85 与同环境 0.90 的代码、输入 SHA 完全一致；OPE 生产回归 17,739/17,739 行匹配；所有原版与新版本冻结输出复核通过。
- `baseline_090/`、`blind_085/` 各有独立 MANIFEST；`source_snapshot/` 保存代码和配置。结果目录分支不依赖父仓库 Git 分支，该分析目录原本未受 Git 跟踪，未切换共享仓库分支。

在 pipeline 根目录，流程入口为：

```powershell
python tools/weight_gate_085_20261025.py preflight
python tools/weight_gate_085_20261025.py baseline
python tools/weight_gate_085_20261025.py variant
python tools/weight_gate_085_20261025.py unblind
python tools/compare_weight_gate_085_20261025.py
python tools/compare_weight_gate_085_20261025.py screening
python tools/compare_weight_gate_085_20261025.py ope_screening
```

首条命令和正式分析拒绝覆盖已有结果；若要从头另跑，应在入口脚本中指定新的分支名和配置名。只核验/重建比较表可运行最后三个命令。后续筛选的原工具及候选证据 SHA 记录在 `comparison/STABLE_OPE_SUMMARY.json`。

## 使用判断

可保留 0.85 作为较宽松的并列结果分支，它增加了可供后续研究的谱。现有证据不足以说明它整体优于 0.90：一方面 mixed 和副本分类冲突减少，另一方面出现了直接 P/D 翻转、两处跨扇区 P/D 冲突以及三项新增论文标签分歧。涉及双高投影权重或跨扇区冲突的态，应连同权重和副本证据一起使用，不能只看新的离散标签。

常用文件：`blind_085/` 为完整流程输出，`unblind_085/` 为论文对照，`stable_085/stable_PD_spectrum.csv` 与 `stable_OPE.csv` 为后续筛选表，`comparison/changed_levels.csv` 为 199 个变化态的逐项台账。`BRANCH_MANIFEST.json` 固定整条结果分支的文件指纹。

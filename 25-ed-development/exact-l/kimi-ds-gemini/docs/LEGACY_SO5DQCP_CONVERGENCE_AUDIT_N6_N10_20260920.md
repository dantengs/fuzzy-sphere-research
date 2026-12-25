# Kimi 介入前 SO5DQCP N=6–10 结果收敛性审查

审查日期：2026-09-20  
审查对象：原始 SO5DQCP 项目中 Kimi 介入前保存的 N=6、7、8、9、10 谱记录。  
审查目的：确定这些结果可作为后续 N=8/N=10 重构回归基准的证据强度。

## 结论摘要

N=6–8 在已保存的有限谱窗内有较强的逐态数值收敛证据；N=9–10 有 H 残差和窗口闭合记录，但 L²/C² 残差缺测，证据较弱。这里的“收敛”指各固定 N 本征计算的数值残差、正交性、谱窗覆盖及历史谱复现，不代表 N→∞ 连续极限已经物理收敛。跨 N 的耦合参数逐 N 调谐，不能将不同 N 的裸谱变化直接解释为求解器误差。

Atlas 的 `SUCCESS`、`VALIDATED`、SHA256 和 schema 状态仅证明文件/清单一致与流程检查通过；物理数值证据来自算子残差、Gram 正交性、离散对称标签、窗口端点以及历史结果匹配。

## N=6–10 证据矩阵

| N | 旧模型参数 | 谱覆盖 | 最高 H/L²/C² 残差 | 历史记录匹配 | 证据判断 |
|---:|---|---|---|---|---|
| 6 | `u0=1, v0=-0.8617` | 20 个零权重离散扇区 × 72 态，共 1,440 态；端点越过 Δ=5.5 | `2.49e-8 / 2.98e-7 / 4.68e-8` | 240 条旧态匹配；E/L²/C² 最大差 `2.69e-12 / 2.20e-12 / 8.95e-13` | 强：独立逐态算子复核与旧结果吻合 |
| 7 | `u0=1, v0=-0.8717` | 20 × 72，共 1,440 态；窗口闭合 | `2.02e-8 / 3.31e-7 / 5.62e-8` | 200 条旧态匹配；最大差 `1.84e-12 / 2.96e-12 / 1.15e-12` | 强：低于门限；L² 最大残差相对接近门限 |
| 8 | `u0=1, v0=-0.8904` | 20 × 72，共 1,440 态；窗口闭合 | `1.05e-8 / 3.18e-7 / 4.52e-8` | 240 条旧态匹配；最大差 `1.20e-12 / 1.24e-12 / 5.54e-13` | 强：适合作为本次逐态回归基准 |
| 9 | `u0=1, v0=-0.915` | 20 × 50，共 1,000 态；闭合端点最低 Δ≈5.9358 | H=`1.2462e-7`；L²/C² 缺测 | 1,000 条来自 `legacy_50_state_endpoint_closure_reuse`，差为零但不是独立重算 | 中等/有限：支持记录谱窗，缺少完整 Casimir 复核 |
| 10 | `u0=1, v0=-0.9437` | 20 × 50，共 1,000 态；闭合端点最低 Δ≈5.9451 | H=`2.2619e-7`；L²/C² 缺测 | 1,000 条来自同源端点闭合复用，非独立复算 | 中等偏弱：另有 `kk_status=not_computed_at_N10` |

N=6–8 验证器重建 H、L²、C² 并检查态 Gram 矩阵；记录门限为各算子残差 `5e-7`、正交性 `1e-8`。表中数值是每个 N 全部保存根的最大值，而不是只挑低能样例。N=9–10 CSV 中 L²/C² 残差为空字段，必须视为无遥测，不能解释为零。

当前机器保留了 SO5DQCP 项目的验证器/清单和谱 CSV，但没有远程 `.jls` 本征矢缓存；本审查不能在本机重载旧本征矢独立重算残差。因此 N=6–8 的“独立复核”依据是旧记录随附的 Julia v4 验证记录及其重建算符契约，而非本轮重新对远程向量做运算。

## N=8 旧原始结果与物理态映射

旧运行源位于原始 SO5DQCP 项目快照：

`SO5DQCP_branches/initial/dqcp_reproduction/dqcp_analysis/local_runs/20260901T171905_n8_spectrum/so5_nm8_spectrum_sector_states.csv`

旧 CSV 与导入 Atlas 的 `full_spectrum_inputs_20260905_v1/n8_spectrum_sector_states.csv` 字节一致，SHA256 为 `2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838`，与 `atlas_v6/nm8/legacy_regression.csv` 的旧源哈希一致。旧计算记录参数为 `N=8, u0=1, v0=-0.8904, calibration=current`，旧表含 20 个零权重离散扇区各 12 态，共 240 行；Atlas 中 N=8 表含相同 20 扇区各 72 态，共 1,440 行。

跨记录匹配必须依据物理 tuple 与 multiplicity，不能依据 global rank、sector ID 或 `state_index` 的序号直接对应。旧表没有 `parity` 列，建议使用 `(ell, so5_rep, particle_hole, cartan_x1, cartan_x2, exchange_x, rotation_y)`，并检查 L²、C² 与能量。关键锚点如下：

| 物理态 | 旧量子数摘要 | Δ | Atlas raw key |
|---|---|---:|---|
| 真空 | `ell=0, rep=1, PH+, C1+, C2+, X+, Ry+` | 0 | `nm8_s01_k0001` |
| S | `ell=0, rep=1`，同真空 tuple | 2.8654187801 | `nm8_s01_k0003` |
| current J | `ell=1, rep=10, C²=3, PH+, C1+, C2−, X=0, Ry−` | 2（current calibration 定义） | `nm8_s06_k0001` |
| stress T | `ell=2, rep=1`，同 S 的内部 tuple | 2.9999825557 | `nm8_s01_k0004` |
| φ | `ell=0, rep=5, PH−, C1+, C2+, X−, Ry+` | 0.5827827433 | `nm8_s13_k0001` |
| φ 标量后代 | `ell=0, rep=5`，同 φ tuple | 2.9729489046 | `nm8_s13_k0004` |
| 高 vector scalar | `ell=0, rep=5`，同 φ tuple | 4.3624119168 | `nm8_s13_k0009` |

current J 与标量后代是不同量子数态；任何把 `ell=1, C²=0` 的标量后代当作 `ell=1, rep=10, C²=3` 的 J 的映射都不成立。SO(5)[14] 的 T、标量后代及 T′也可从零权重表识别。T′的 K 投影不是单一本征态；应比较投影子空间、K²、Hamiltonian 方差和 OPE，不能强行等同最近的原始能级。

## “全部扇区”的范围说明

N=8 完整零权重谱记录覆盖 20 个离散扇区。旧 `nm8_default` K/OPE 流水线的六个全局物理请求是两个 q00 扇区，以及四个选定 q11 扇区：`q11_P−_X−_Ry±` 和 `q11_P+_X+_Ry±`。这六个请求不等于完整的 20 个零权重扇区，也不覆盖所有 8 个 q11 离散扇区。旧 q11 扇区索引按 `(PH,X,Ry)` 排列，不能与零权重 Atlas sector ID 互换。

本次 N=8 验收需明确区分：

1. 运行了哪些 exact-L / q / 紧化特征扇区；
2. 哪些输出对应上表及六个 K/OPE 请求；
3. 哪些物理态或完整谱扇区没有新计算/没有一对一量子数匹配。

旧证据支持逐态比较时，可按旧运行的匹配口径要求物理量子数和 multiplicity 一致，E/L²/C² 绝对差不超过 `1e-8`；新结果本身需提供 H/L²/C² 残差不超过 `5e-7`、Gram 缺陷不超过 `1e-8` 的证据。简并态按完整子空间/主角度比较，不按本征矢相位或列序匹配。任何必需请求未映射或未计算，都不能标为 N=8 物理比较通过。

## 证据文件

- 原项目快照：`SO5DQCP_branches/initial/dqcp_reproduction/dqcp_analysis/local_runs/20260901T171905_n8_spectrum/`
- 独立旧新匹配与逐态上限：`SO5DQCP_branches/shared_artifacts/remote_results/atlas_v6/nm6..nm10/legacy_regression.csv`
- 全扇区逐态记录：`SO5DQCP_branches/shared_artifacts/remote_results/atlas_v6/nm6..nm10/spectrum_sector_states.csv`
- Atlas 源清单与哈希：`SO5DQCP_branches/shared_artifacts/remote_results/atlas_v6/source_ledger.csv`、`VALIDATED`、`SUCCESS`、`sha256.txt`
- K/OPE 六扇区旧诊断：`SO5DQCP_branches/initial/dqcp_reproduction/dqcp_k_projection/results/nm8_default/sector_diagnostics.csv`

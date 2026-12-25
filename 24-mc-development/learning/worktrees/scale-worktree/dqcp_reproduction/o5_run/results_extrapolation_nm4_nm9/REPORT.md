# O(5) 固定耦合 N_orb=4...9 有限尺寸外推

日期：2026-08-29

## 数据口径

- 六个尺寸全部使用共同耦合 `(U1,h1)=(0.197,-0.0985)`，没有进行 Fitzpatrick 优化。
- N_orb=4,5 从 `scan_nm*.csv` 取固定耦合行；不能使用它们的 `best_nm*.csv`，因为后者位于 `(0.187,-0.096)`。
- N_orb=4...7 来自 `results_extended`，N_orb=8 来自 `results_paper_scale`，N_orb=9 来自远端五分块合并结果 `remote_results/nm9_edf2e09`。
- 六个尺寸都满足 `valid=true`、`full_valid=true`，并使用相同的 14-state 低谱识别口径。N_orb=8,9 明确使用 `tol=1e-9,ncv=36`；旧 N_orb=4...7 CSV 没有内嵌求解器参数。

## 主拟合

沿用本项目原有的最少参数诊断模型

`Delta(N_orb) = Delta_infinity + b/N_orb`

并用全部 N_orb=4...9 数据。括号中的“模型散布”取以下改变所造成的最大截距漂移：拟合窗口 N_min=4...7、横轴由 `1/N` 改为 `1/(N-1)`、加入 `1/N^2` 项，以及 current/stress 两种能标校准。它不是统计误差或严格的 continuum 误差棒。

| 算符 | 1/N 主截距 | 诊断模型散布 | MC/精确参考 | 相对偏差 |
|---|---:|---:|---:|---:|
| Delta_phi | 0.517702 | 0.020689 | 0.516985(45) | +0.139% |
| Delta_S | 1.681680 | 0.073704 | 1.71828(99) | -2.130% |
| Delta_T2 | 1.178527 | 0.036348 | 1.162(10) | +1.422% |
| Delta_J | 1.969399 | 0.024781 | 2 exact | -1.530% |
| Delta_stress | 3.004433 | 0.066562 | 3 exact | +0.148% |
| Delta_T4 | 2.884990 | 0.043357 | 2.77(2) | +4.151% |

相对 N_orb=9 原值，外推明显改善了 Delta_S、Delta_T2 和 Delta_T4 与蒙卡结果的差距；其中 Delta_phi 和 stress 已很接近参考值。Delta_T4 仍明显偏高，是当前最清楚的有限尺寸/调谐张力。

## 能标系统学

全窗口线性 `1/N_orb` 截距如下：

| 能标 | Delta_phi | Delta_S | Delta_T2 | Delta_T4 |
|---|---:|---:|---:|---:|
| global alpha | 0.517702 | 1.681680 | 1.178527 | 2.884990 |
| stress 校准，逐尺寸强制 Delta_stress=3 | 0.516613 | 1.681605 | 1.175452 | 2.875405 |
| current 校准，逐尺寸强制 Delta_J=2 | 0.523699 | 1.691355 | 1.193861 | 2.928347 |

global alpha 的 cost 本身使用目标标度维数辅助定标，因此它与蒙卡的接近不能被解释为完全独立的预测。另一个警告是 protected current 的主截距仍为 1.9694，而不是 2；这说明上表的“模型散布”仍可能低估未建模的固定耦合漂移。

## 蒙卡参考的含义

- 对 Delta_phi 和 Delta_S，当前最精确的直接 O(5) lattice phi^4 蒙卡结果仍是 Hasenbusch 2022：`eta=0.03397(9)`、`nu=0.7802(6)`，由此得到 `Delta_phi=(1+eta)/2=0.516985(45)`、`Delta_S=3-1/nu=1.71828(99)`。
- 最新的相关 O(5) 蒙卡是 Bonati 和 Soler Calero 2025；它首次直接测得自旋二次扰动 `y_2,2=1.838(10)`，所以 `Delta_T2=3-y_2,2=1.162(10)`。该文对 `nu,eta` 仍引用上述 2022 高精度结果。
- 对 Delta_T4，直接蒙卡基准仍是 Hasenbusch、Pelissetto 和 Vicari 2005 的 `y_4,4=0.23(2)`，即 `Delta_T4=2.77(2)`；2025 模型禁止生成该扰动，没有更新这个数值。

## 结论边界

这是一条固定共同耦合序列的诊断性外推，不是已经受控的最终 CFT continuum 极限。要达到正式论文误差棒，需要增加 N_orb>=10 数据并控制伪临界 running，或逐尺寸以 protected 条件重新调谐后做联合外推；只增加多项式阶数不能替代这些信息。

## 一手来源

- [Hasenbusch, Three-dimensional O(N)-invariant phi4 models at criticality for N>=4 (2022)](https://arxiv.org/abs/2112.03783)
- [Bonati and Soler Calero, O(5) multicriticality in the 3D two-flavor SU(2) lattice gauge Higgs model (2025)](https://arxiv.org/abs/2505.03446)
- [Hasenbusch, Pelissetto and Vicari, Instability of the O(5) multicritical behavior (2005)](https://arxiv.org/abs/cond-mat/0502327)

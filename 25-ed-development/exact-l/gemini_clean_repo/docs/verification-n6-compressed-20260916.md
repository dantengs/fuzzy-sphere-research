# N=6 端到端对照：kimi 全空间管线 vs flavour-HW 压缩管线（ds 分支）

日期：2026-09-16。分支：`codex/fuzzy-sphere-physics-core-kimi-ds`（自
`codex/fuzzy-sphere-physics-core-kimi` = `bad4d8a` 复制）。
环境：本地 Julia 1.11.7，8 线程，BLAS 1 线程，`theta=(U1=0.197,h1=-0.0985)`。

目的：在做任何压缩相关的进一步开发前，确认**同一条端到端物理管线**在
flavour-HW 压缩基底下给出与 kimi 分支全空间基底一致的结果。

后续：同一对照已推广到 N=8 并在 cluster-example 上完成，见
`docs/verification-n8-compressed-20260917.md`。

## 1. 本次在 ds 分支上的改动（Phase 1c-b 最小实现）

| 文件 | 改动 |
|---|---|
| `experiments/n8_pipeline.jl` | `model_preparation(...,compressed=false)`：为 o5 增加压缩分支——复用已装配（或已从 checkpoint 载入）的全扇区，取 `flavour_hw_isometry` 得 W，物化 `W' A W`、`W' C2 W`、`W' L2 W`；`run_pipeline(model,N,output;compressed=false)` 透传；summary 增加 `compressed`、`full_dimensions` |
| `experiments/raw_helpers.jl` | 新增 `sandwich(O,source,target)`：带 `W` 的扇区把全空间算符物化为 `W_target' O W_source`；不带 `W` 的扇区原样返回（kimi 路径逐位不变） |
| `packages/.../projection.jl` | 修复随分支带过来的 A3 批量 `apply!(Y,A::IsometryAction,X)`：仅在 source/target 为稠密 strided 等距矩阵时走一次 GEMM 的批量路径，其余回退逐列 `mul!`（见 §5） |

分析代码本身**没有**任何分支：`scalar_projection`、K 投影、OPE 比值、
RBM/holdout、subspace tracking 全部是同一份实现，只换了扇区基。

## 2. 基线可复现性（重构未改变 kimi 路径）

先用未改动代码跑一次 full 模式（`runs/n6_full_baseline`），再在改动后重跑
（`runs/n6_full_refactored`）：除新增键与噪声级诊断量外逐项一致
（`alpha` 相对差 3.8e-15，`delta_s` 2.4e-15，OPE 8.4e-14，
`raw_K2_eigenvalues` 1.4e-14，全部 ≤ 4e-14）。因此下面的 full 列即
kimi 分支的基线结果。

## 3. N=6 端到端对照（四扇区：scalar L=0 / descendant L=1 / stress L=2 / vector L=0,q1=1）

扇区维数与等距质量：

| 扇区 | 全空间维数 | 压缩维数 | ||C2 W - c W||_F |
|---|---|---|---|
| scalar (casimir 0) | 284 | 22 | 2.2e-13 |
| descendant (0) | 702 | 15 | 2.1e-13 |
| stress (0) | 1090 | 45 | 3.4e-13 |
| vector (2) | 189 | 21 | 1.7e-13 |

物理量（full = kimi 基线，compressed = ds 压缩管线）：

| 物理量 | full | compressed | 差 |
|---|---|---|---|
| vacuum_energy E0 | 0.24416437611872646 | 0.24416437611872668 | 2.2e-16 |
| alpha = 3/(E_T-E0) | 17.813288404500234 | 17.813288404500256 | 2.1e-14 |
| delta_s | 1.5585916728856097 | 1.5585916728856144 | 4.7e-15 |
| fit_rank / fit_accepted | 3 / true | 3 / true | — |
| fit_coefficients | [-519.1479574210584, 96.92158027700415, 58.11026854088301] | [-519.1479574211795, 96.92158027700492, 58.11026854088309] | 1.2e-10 (rel 2.3e-13) |
| fit_residual | 1.04e-15 | 1.73e-15 | 7e-16 |
| fit_condition | 2.8797207201815698 | 2.8797207201815946 | 2.5e-14 |
| raw_calibration | 1.7655546850129622 | 1.7655546850129646 | 2.4e-15 |
| raw_K2_eigenvalues | [0, 0, 1.33e-15, 3.186540042275383] | [0, 0, 1.33e-15, 3.1865400422753827] | 4.4e-16 |
| raw_projected_gaps | [0, 0.08749601070242893, 0.20310581703804836] | [0, 0.08749601070242932, 0.20310581703805164] | 3.3e-15 |
| projection_H_residuals | [0, 0, 0.01669282521950746] | [0, 0, 0.016692825219507542] | 8.3e-17 |
| ope_original | 0.2753942031906784 | 0.2753942031907240 | 4.6e-14 (rel 1.7e-13) |
| ope_raw_projected / expanded_target / expanded_source | 同上 | 同上 | 4.6e-14 |
| raw_unused_vacuum_leakage | 0.005895288024069128 | 0.005895288024069529 | 4.0e-16 |
| fitted_unused_vacuum_leakage | 8.656446120318773e-06 | 8.656446120075748e-06 | 2.4e-16 |
| K2_target_window_difference | 1.06e-14 | 0.0 | — |
| projection vacuum/singlet fidelity | 1.0000000000000009 | 1.0 | 8.9e-16 |

结论：**端到端物理结果一致**。最大相对偏差 2.3e-13（`fit_coefficients`
的第一个分量，本身是近零泄漏方向上的拟合系数，条件数 2.88，属可预期的
放大）；其余物理量相对偏差 ≤ 2e-13，多数在 1e-15 量级。

## 4. 压缩到底丢掉了什么：只有分析不使用的通道

窗口态表可以直接对照（scalar 扇区，能量）：

```
full (13 states) : 0.244164 0.313114 0.313114 0.331660 0.418501 0.418501
                   0.418501 0.428754 0.428754 0.434040 0.464016 0.464016 0.468332
                   C2        : ~0       5        5        5.0e-14* 14 ...
compressed (4)   : 0.244164 0.331660 0.434040 0.468332      (全部 C2 = 0)
```

压缩后的列表**恰好等于**全空间窗口里 `channel(·,0)`（C2 = casimir）的那部分，
逐个能量相符；descendant（43→3：0.381423/0.479132/0.532309）与 stress
（13→3：0.412578/0.428230/0.480835）、vector（10→3：C2=2 的 0.273769/
0.377154/0.486453）同样一一对应。分析管线（`channel(s,0)`、`channel(t,0)`、
`channel(stress,0)`、`channel(vector,2)`）本来就只取这些通道，所以压缩不
改变任何被使用的态。

副产物：压缩后 target 窗口在同一切断内已是完整的单态谱，
`K2_target_window_difference` 精确为 0（全空间为 1.06e-14 的窗口截断噪声），
即压缩基底下窗口/守卫机制反而更干净。

## 5. 随分支带过来的未测改动：A1–A3 与一个真实缺陷

ds 分支复制了 kimi 工作树里"已写未测未提交"的 A1–A3
（`filter.jl`、`RowSparseAction` 默认 worker 上限、`IsometryAction` 批量
`apply!`）。首次运行回归套件时 `dqcp_exact_l.jl` 报
`CanonicalIndexError: getindex not defined for SO5DQCP.OrbitIsometry`：

> A3 的批量 `apply!(Y,A::IsometryAction,X)` 直接写 `A.source * X`，
> 而 `SO5DQCP.OrbitIsometry` 只定义了 `mul!(y,U,x)`（向量）与
> `*(U,x::AbstractVector)`，没有块乘法；该更具体的方法覆盖了原来的
> 逐列回退路径，于是走到了 `AbstractMatrix` 的通用 `*` 并要求 `getindex`。

修复：批量路径仅在 source/target 为稠密 strided 矩阵时启用，其余回退逐列
`mul!`（即改动前的行为）。修复后 ds 分支回归 **544/544 全通过**
（155+9+55+6+33+7+95+74+50+32+28；输出见 `runs/ds_runtests.txt`）。

注意：该缺陷与本次压缩开发无关，属于继承的未提交改动；kimi 分支
（`bad4d8a`）本身不含 A3，不受影响。

## 6. 范围与限制

- 本次用的是设计文档 §2 的 **N ≤ 9 物化路线**（`W' O W`），因此 N=10+
  仍需 `IsometryAction`/lazy 的免物化矩阵元（Phase 1c-c）。
- 对照只做了 N=6；N=8/N=9 的端到端对照、以及集群 N=9 的
  `subspace_err_vs_dense`（作业 2442）仍待完成。
- 窗口语义未改：full/compressed 使用同一套 `E0+Δ/alpha` 切断与守卫规则，
  差异仅来自压缩后该切断内的态数变少。
- 压缩仍依赖"H 是 SO(5) 味道标量"这一精确性（对易子实测 ≤4.5e-16）与
  C2=casimir 通道无简并碰撞（单态 0 / 矢量 2 唯一）。

## 7. 复现命令

```powershell
$env:JULIA_DEPOT_PATH='X:\research\fuzzy sphere计算优化\.julia-depot'
$julia='C:\Users\researcher\AppData\Local\Temp\fuzzy-sphere-exactl-n8-20260914\runtime\julia-1.11.7\bin\julia.exe'
$proj='X:\research\fuzzy sphere计算优化\kimi-ds'
& $julia --startup-file=no --threads=8 --project=$proj "$proj\experiments\n8_pipeline.jl" o5 6 <outdir> full
& $julia --startup-file=no --threads=8 --project=$proj "$proj\experiments\n8_pipeline.jl" o5 6 <outdir> compressed
& $julia --startup-file=no --threads=8 --project=$proj "$proj\test\runtests.jl"
```

对照工具：`X:\research\fuzzy sphere计算优化\tools\compare_summaries.py`
（逐键打印两份 `summary.toml` 的绝对/相对差，自动跳过计时类易变字段）。

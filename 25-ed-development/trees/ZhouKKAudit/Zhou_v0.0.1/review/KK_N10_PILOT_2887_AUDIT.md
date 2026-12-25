# KK N=10 pilot 2887 与 9 月 5 日结果：独立只读审计

2026-09-24。审计对象是 Zhou SO3lver 的 KK pilot 2887 与旧 Fock KK 缓存结果。本文没有改动 KK 实现、没有提交 N=10 重计算。**结论：当前 pilot 不能算作旧 KK 的数值复现；也还没有证据判定哪一端的矩阵元有误。**

## 已证实相同的输入

- 旧模型的 `u0=1, v0=-0.9437, N=10` 记录于 `zw_v0.0.3/evidence/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3/summary.csv:2`。新谱使用 `H=Hden-0.9437 Hpair`；两边真空能量约 `13.317396353878`，标量 `S` 能量约 `17.915367585777`，且 `α≈0.61577984639944, ΔS≈2.83133801892757`。新 pilot 的标量后代候选 `E=19.66901462179448`，与旧 `pick_nearest_dimension` 规则一致（`zw_v0.0.3/project/dqcp_analysis/dqcp_cached_projected_ope_20260905.jl:581-593`）。
- 旧环境的 `FuzzifiED 1.3.0` 由 `zw_v0.0.3/project/Manifest.toml:49-53` 确定；本机同版本源码在 `.julia-depot/packages/FuzzifiED/TI4R3`。与 pilot 使用的 2.0.1 `src/models/sphere_obs.jl` 逐行比较，数值代码相同，仅 `L^z` 注释变成 `L^Z`。因此 `GetDensityObs`、`GetPairingObs`、球谐乘法、`GetComponent` 和半径归一化的版本变化不能解释差异。
- 新候选构造见 `.agent-worktrees/ZhouKKBackend/Zhou_v0.0.1/kk_backend/ZhouGenerator.jl:18-50`。Job 2894 的 N=4/6 全四味 `rank=1,m=0` Terms 展开门槛将实际 `CoupleDecomps` 与旧 Fock `GetComponent` 逐算符串对照：密度 184/684 项、配对 112/440 项，最大相对系数差分别不超过 `1.04e-16/5.89e-16` 与 `2.08e-16/1.47e-16`；门槛源码 `kk_backend/gate_decomposition_terms.jl:19-61`。这个结果验证算符代数表达式，不验证两套基底上的作用矩阵。

## 确定的比较口径差异

旧 `fit_generator` 用指定 Fock 源/目标基底计算两个候选的真空图像 Gram，再约束 `S→∂S` 振幅为 `√(2ΔS)`（`zw_v0.0.3/project/dqcp_k_projection/dqcp_k_projection.jl:373-410`）。源扇区为 `[PH+,Cartan++,X+,Ry+]`，目标仅 `[PH+,Cartan++,X+,Ry−]`（同文件 `:164-179`；缓存扇区顺序见 `dqcp_kk_cache_contract_20260905.jl:14-25,57-62`）。因此旧 Gram 是**投影到这个离散目标扇区以后**的范数。

新 pilot 则用完整 Zhou `(sA,sB)=(0,0),L=1` 复合空间的图像计算 Gram（`kk_backend/run_zhou_kk.jl:43-60,82-110`），未再投影到旧 PH/X/Ry 目标。两者最小化的是不同的二次型。旧 `generator_fit_condition=4585.85065`、真空泄漏 `0.000456576385`（旧 `summary.csv:2`）；新 Gram 本征值 `[1.04572334360421e-6,8.61369890405576e-6]`，条件数 `8.23707`，显然不是同一个二次型。

另外，K² 截断也不同。旧 `k2_spectrum.csv:2-5` 只有 4 个标量源态、3 个 `L=1` 目标态，得到 `[0,0,0.0114907666,8.93173845]`。pilot 在同一 Casimir 通道使用 5 个源态和 4 个目标态，额外包括源态 `E≈21.986319`、目标态 `E≈23.338323`，得到 `[0,0,3.06e-16,0.000260557,11.220336]`。`kk_backend/run_zhou_kk.jl:113-151` 按实际保存窗口筛选；`KKProjection.jl:123-148` 用 `K²=3Λ†Λ`。这两个特征值列表不能直接按位置比较。

## 同窗口仍未解释的矩阵元差异

用 pilot 保存的真空 Gram

```text
G = [1.1331380814741184e-6  8.086477993699626e-7;
     8.086477993699626e-7  8.526284166185856e-6]
```

代入旧拟合系数 `(-678.8481390009334,647.4376803695202)`，得到完整 Zhou 目标空间泄漏 `cᵀGc=3.38537870696`，与旧投影泄漏 `0.000456576385` 不同。pilot 的 `S→∂S` 两候选振幅为 `[0.0006658071262165358,0.00044650367815256866]`；旧系数在新作用上的振幅为 `-0.162898622906`，其绝对值远小于共同目标 `√(2ΔS)=2.37963779552`。新拟合系数为 `[3588.75772983175,-21.90950656819601]`，完整空间真空泄漏约 `14.4708`。这些数据来自 Job 2887 的 `n10_pilot/summary_s0_s0_s0_s1.ckpt` 和 `pairs/s0_s0.ckpt`；远端根目录 `/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/`。

即使仅采用旧结果所含的相同 4 源/3 目标能级，新 Zhou overlap 配旧系数给 `K²=[0,0,1.54293e-7,0.00839770]`；配新系数给 `[0,0,0.000260557,11.2203]`。窗口差异**不足以**解释旧值 `[0,0,0.0114908,8.93174]`。该同窗计算复用 pilot 的小型 overlap，没有重算 N=10 算符。

## 尚未判定的机制与最小复核

1. **旧 Fock 的 `red_q=1`：**旧 `fit_generator` 强制指定它（`dqcp_k_projection.jl:376-383`），旧版 FuzzifiED `src/core/operator.jl:11-13,37-42` 描述了简化条件，跨基默认 `0`。Job 2897 已在 **N=4/6 同一旧 Fock 基底**分别计算 `red_q=0/1`：真空 Gram 与 `S→∂S` 两候选振幅的最大差均在 `4e-18` 左右。N4 Gram 的首行是 `[7.2961246456e-7,7.9645343156e-7]`、振幅 `[-0.00302267642,0.00682336101]`；N6 首行 `[1.1765944109e-6,1.3177045881e-6]`、振幅 `[-0.00174351541,0.00528240904]`。门槛源码 `.agent-worktrees/ZhouKKBackend/Zhou_v0.0.1/kk_backend/gate_fock_redq.jl`，回执 `/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/redq-2897.out`。**小尺寸已排除 `red_q` 标志单独造成差异**；没有作 N10 同基重算。
2. **SO3lver 跨 L 作用：**`src/so3lver/core/seg_operator.jl:72-114` 从 `m` 分量除 Clebsch–Gordan 系数提取段 reduced matrix element；`comp_operator.jl:97-109,180-200` 经 9j 重新耦合。对 `L=0,M=0 → L=1,M=0`，总 CG 系数应为 1；单凭这一点不能排除段相位、9j 或基底约定问题。须在 **N=4/6**用相同 Fock 算符串比较旧 Fock 与 Zhou CompOperator 的候选单态矩阵元，允许逐态整体相位。
3. **离散目标投影：**若低 N 作用矩阵元一致，再将新空间限制到旧 `[PH+,Cartan++,X+,Ry−]` 目标，比较投影 Gram；只用 `C₂=0` 或能量窗口代替该投影没有保证。明确投影及同窗通过以后，才复核 N=10 旧 KK 数值。不要启动 N=10 全量 KK 来猜测归一化系数。

审计状态：**未通过数值复现门槛，保留 pilot 为诊断结果。**

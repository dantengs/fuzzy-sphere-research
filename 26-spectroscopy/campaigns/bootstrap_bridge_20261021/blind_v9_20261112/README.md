# fs_curves_in_boot_blind_v9.csv（2026-11-12，台账 T08）

FS→bootstrap（autoboot AutoEqu_O5_VST 约定）换算表，由 blind_v9（N5–12，含 N12 半整数扇区 L0–L1，blindpd v0.5.1）的 `ope_curves.csv` 和 `primary_tracks.csv` 生成。

- **输入：** `E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_v9_N12half_export_20261112\runs\blind_v9\run`。只用 `iso_intercept`（canonical-I 主系数），不读任何论文对照列。
- **换算公式：** 与 `crosscheck_claude_20261021/convert_fs_to_boot.py` 完全相同（脚本直接 import 原文件）：λ_boot = λ_iso · G · h_ℓ，其中 G = (d_Z/(d_X d_ins))^{1/4}，h_ℓ = √(ℓ!/(2ℓ−1)!!)。ℓ>0 的行以 block 归一化“对角首项为 z^Δ”为前提。
- **[convert_fs_to_boot_v9.py](convert_fs_to_boot_v9.py) 只改了两处：**
  1. 外部算符改为按盲名查轨迹编号：φ=`5|L0|P-1|b1`，S=`1|L0|P+1|b2`，T=`14|L0|P+1|b1`。原脚本写死的是 v0.3 时代的 T0041/T0002/T0085。在 v0.3.3 和 blind_v9 上，按名字查到的编号都是这三个。
  2. 由脚本生成 `lambda_boot_phase_aligned` 和 `phase_note` 两列，规则与 v0.3.3 表相同：只取模的曲线取绝对值，带符号的曲线保留原符号。
- **回归：** 用 blind v0.3.3 的输入重跑，275 行、24 列与 `fs_curves_in_boot_v0.3.3.csv` 一致，字符串列和 NaN 位置完全相同，数值差 ≤9e-16（见 regress_v0.3.3.txt（原路径 `regress_v0.3.3.txt`））。

## 与 v0.3.3 版相比（compare_v0.3.3_vs_v9.txt（原路径 `compare_v0.3.3_vs_v9.txt`））

- **行集合：** 都是 275 行，完全相同。其中 integer 160 行、half 115 行；phi 路线 121 行、T 路线 93 行、S 路线 61 行。
- **点数：** 124 行现在用 N5–12（v0.3.3 只到 N10），65 行用 N5–11。
- **λ_boot 的变化：** 中位数 0.0037，最大 0.064；用新旧误差合成后，中位数 0.31σ，没有一行超过 2σ。
- **关键通道：**

| 通道 | β | v0.3.3 λ_boot | blind_v9 λ_boot |
|---|---|---|---|
| φφJ（phi，ℓ=1） | β[v,v,A(−)] | 0.8696 | **0.8733 ± 0.0061** |
| φφT，φ 插入 | β[t,v,v] | 1.0714 | **1.0701 ± 0.0043** |
| φφT，T 插入（交叉检验，见 T07） | β[t,v,v] | 1.0426 | 1.0486 ± 0.0185 |
| φφS（phi） | β[s,v,v] | 0.2390 | **0.2416 ± 0.0066** |
| φφ→能动张量（phi，ℓ=2） | β[v,v,S(+)] | 0.2855 | 0.2898 ± 0.0109 |

## 说明

- 同一条通道会以 `integer_exact_blind_vectors` 和 `half_exact_blind_vectors` 两个 source 各出现一行。其中有 3 条通道（例如 φφT 的两条插入路线）两个扇区的值逐位相同，因为两个扇区算的是同一组态。
- φφT 用 φ 插入路线（误差更小，与生产值逐位一致）；T 插入路线只作交叉检验，不取平均。
- v0.3.3 的提醒仍然适用：half 扇区中目标 Z_Δ>5 的通道，需另加跨扇区系统误差。
- N12 半整数扇区只有 L0–L1，ℓ≥2 的半整数通道仍只用 N≤11。

# N≤12 统一数据格式（2026-11-01 审查版）

原文件一律未改、未删。本目录是副本：`data/N{NN}/` 按轨道数 N 分类，另有 `data/multi_N/` 放跨 N 的表。

## 目录

```
data/N{NN}/
  authoritative/cluster/...   Tcc 权威文本数据，保留集群相对路径，逐文件与集群 SHA 一致（catalog/authoritative_copy_check.csv）
  blind_inputs/{kk,physics,ope}  盲分析输入副本（N5–11 对集群 SHA；N12 主链由只读内存导出器重新导出后逐字节相同）
  unified/*.csv               由 authoritative 生成的统一表（下表），后续分析优先读这里
  raw/<family>__<version>/<quantity>/<sha8>__<原文件名>   本地全部版本的去重副本（含旧代码、旧快照）
  raw/cluster_only__<root>/<sha8>__<原文件名>            集群有、本地原先没有的文本数据
```

副本到原路径的映射在 `catalog/file_manifest.csv`：`sha256, size, N, family, version, quantity, copy_path, n_original_paths, original_paths`。内容相同的文件只存一份。

## 统一表（`unified/`，N5–12）

所有能量是未减 E₀ 的原始本征值，Δ = α(E − E₀)，α 取 `calibration.csv`。

| 文件 | 一行是什么 | 主要列 |
|---|---|---|
| `calibration.csv` | 该 N 的定标 | N, g, alpha, E0, E_current, F, c1, c2, Z_phi, Z_T, Z_S_raw, beta, vev_Os, tcc_version, code_tree, 各权威目录 |
| `spectrum_all_copies.csv` | 块窗口里的一个本征态（SO(5) 副本未合并） | N, g, block, sA, sB, L, X, energy, Delta, C2, C2i, P, P_raw, P_res, C2_res, H_res, converged（该扇区收敛的态数）, sector_dim, in_parity_window |
| `levels_dedup.csv` | 一个物理能级（同 L、C2、P 且 \|ΔE\|≤1e-7 的副本合并） | N, g, L, C2, P, energy, Delta, n_copies, blocks, max_copy_dE, H_res, C2_res |
| `parity_all_windows.csv` | 宇称表（block 与 target 窗口） | 原列 sA, sB, L, window, index, X, energy, Delta, C2, P_raw, P, residual，加 N, g |
| `kk_modes.csv` | 生产 KK 投影模式（四个阈值都有） | pair, L, C2, mode, threshold, energy, delta, K2, status, SO5_irrep_types |
| `kk_modes_parity.csv` | 阈值 0.25 模式的宇称 | sA, sB, L, threshold, C2, mode, energy, Delta, sigmaE, K2, P_expectation, P |
| `kk_channels.csv` | KK 通道覆盖状态 | 原列 |
| `ope_named.csv` | 命名 OPE | channel, basis, value, convention, states |
| `ope_phiphi_spin.csv` | φφ→自旋 ℓ 塔（带宇称） | sector, basis, spin, state, C2, energy, Delta, sigmaE, K2, ratio, c_l, CG_SO5, lambda_canonical, note, P, P_source, P_matches |
| `ope_three_point.csv` | 三点矩阵元 | basis, insertion, ket, bra, C2_*, Delta_*, sigmaE_*, matrix_element, normalization, CG, value, … |
| `ope_fullq_raw.csv` | 整数扇区 fullQ 原始分量（盲重收缩回归基准） | 原列 me_1, me_2 等；符号未定号（见下） |
| `ope_half_raw.csv` | stageB 半整数原始分量（N5–11） | 同上 |
| `gscan_fig3.csv` / `gscan_stfig5.csv` | 固定 g 扫描（Tcc 代码） | Fig.3 的 E0, E_phi, A_phi, m²；stfig5 的 g, operator, E, Delta, P_phys 等 |

## 约定（不要重复处理）

- `ope_fullq_raw`、`ope_half_raw` 只有原始 me_1、me_2，没有做 Z、CG、组合；本征向量符号任意。三处定号（带号 Z_S、带号对角 CG、me = me_1 + (−1)^ℓ me_2）在 `blindpd` 下游。
- `ope_named` 的 `phi_phi_stress_canonical` 是 canonical-I（c₂ = √(15/2)），等于旧 f_H 的 2 倍，不要再乘 2。
- `lambda_canonical`、`phi_phi_*` 采用的 CG 见 `convention` 列。`phi_phi_S_Gamma2` 是带 CG=1 的 φφS；盲分析的 λ_iso 多一个 √5。
- **盲分析边界：盲分析只能读 `unified/` 和 `blind_inputs/`，不要读 `raw/`。** 副本不收录路径或文件名含 `unblind`、`paper`、`tableVI` 的文件（清单在 `catalog/blinded_paths_not_read.txt`，未读），但这个过滤只看路径：`raw/` 里仍有 184 张表带论文派生列或解盲内容，清单在 `catalog/raw_tables_with_paper_columns.csv`。

## N 的覆盖

| N | 整数块 | 半整数 | 说明 |
|---|---|---|---|
| 5–10 | 6 对 × L0–4 | stageB half（N5–7 另有 (1,1) 扩窗） | supp_v027_20261016 |
| 11 | 6 对 × L0–4 | stageB half（KK L≤3） | supp_v0116_20261012（段基来自 Zhou v0.0.3） |
| 12 | (0,0),(0,1),(0,2) × L0–3 | 无（作业 5824 在算） | 3888 + 3889 主链（段基来自 Zhou v0.0.5）；(1,1) 只有 cross35p 交叉检验 |
| 3、4 | 只在旧代码烟雾测试和本审查的独立 ED 中出现 | | 不进盲分析 |

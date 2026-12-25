# N12 φφJ 相关数据（2026-11-06 从集群下载）

两条路线给出的 N12 φφJ 小文件都在这里：一条是生产路线（3663），一条是 stageB 初步路线（81 态，作业 6436）。大的本征向量文件留在集群上没有下载。

- 打包文件：`n12phiJ.tar`（sha256 ff7743de…，与集群端一致）。
- 逐文件校验：`SHA256SUMS`，共 93 个文件，本机复核 0 个不符。`run_N12/` 下的 4 个文件是后来单独下载的，sha256 也与集群一致，见下文。

## 关键数值

| 量 | 值 | 来源 |
|---|---|---|
| f_φφJ（生产约定） | 0.7623487202677025 | `production_3663/run_N12/physics_report.toml` |
| λ_iso = √2·f_φφJ（盲分析约定） | 1.0781239 | 由上一行换算 |
| φ→J 原始矩阵元 \|me\| | 0.10847631565638495 | `stageB_prelim81/raw_current_control.toml`（新旧两条边之差为 0，status = pass） |
| Δ_J | 2.000000000000011 | 同上 |
| K2(J) | 0（J 的模式就是原始态） | `stageB_prelim81/projected_catalog.csv` |

## 目录

### `production_3663/`：生产路线（3663）

集群路径：`/nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261012/N12`，以及 run 目录 `…/supp_v0116_20261012/N12`。

- `ope3.toml`、`ope3_input.toml`：OPE 的归一化（E0、alpha 等）和输入。
- `ope3_named.csv`、`ope3_phiphi_spin.csv`、`ope3_three_point.csv`、`ope3_spin2_singlet_insertion.csv`：生产路线的 OPE 表。
- `half/edges/half_gamma2_r{0..3}_{phi,rev}_L{0..3}.ckpt`：半整数扇区的 Γ² 边。φφJ 用的是 `half_gamma2_r1_phi_L1.ckpt`。
- `edges/`：整数扇区的 OPE 边（共 9 个）。
- `snapshot_after_N12a/`：N12a 阶段之后的快照。
- `run_kk/calibration.ckpt`：KK 标定（E0、alpha、生成元系数）。
- `run_N12/`：`physics_report.toml`（含 f_phi_phi_J）、`manifest.toml`、`physics_primaries.csv`、`spectrum.tsv`。
  - sha256：`physics_report.toml` d19ae72a…，`manifest.toml` 64dd7c07…，`physics_primaries.csv` 6a588a04…，`spectrum.tsv` c52daba1…。
- `coverage_run.toml`、`run_dir_listing.txt`：run 的配置和目录清单。

### `stageB_prelim81/`：stageB 初步路线（作业 6436，L2 取 81 态检查点）

集群路径：`/nfs/work/researcher/Tcc_XY_Prelim81_20261104/stageB/half/N12_prelim81`。

- `xy_blocks_raw.csv`：L0–L1 的全部 OPE 原始分量，共 522 行，只有原始分量。10-22 修正的三处 OPE 符号要在下游用 blindpd v0.3.1 及以上版本处理。
- `projected_catalog.csv`、`kk_coverage.csv`：KK 投影目录和覆盖情况。
- `prelim_truncated_sources.csv`：按 L2 frontier（Δ≈6.33）去掉的 33 个 L1 源。
- `raw_current_control.toml`：φ→J 控制量，新旧两条路线差 0。
- `raw_spectrum_Lle2.csv`：L0–L2 原始谱，含 C2 和宇称。
- `kk/L0.ckpt`、`kk/L1.ckpt`：KK 投影。`kk/edges/`：L0→L1、L1→L0、L1→L1、L1→L2 四条 KK 边。
- `edges/`：OPE 边（Γ²、tensorG、singlet 各有 L0、L1 两条），另有 `raw_phi_J_control.ckpt`。
- `stageB_manifest.toml`、`input_binding.toml`、`lean_jobs/`：身份信息和作业记录。
- `logs/`：6436（N12）和 6435（N8 门槛回归）的日志。
- `code/`：变体脚本 `xy_half_prelim81.jl`、`prelim_regress_check.py`，以及 `docs/CHANGES_prelim81.md`。

## 状态和限制

- **这是初步结果：** 6436 在 11-06 09:27 被取消，KK/OPE 的输出完整，但 81 态窗口的补空间检验没有做完。J 下面没有 C₂=3 的态，所以 φφJ 不受影响。
- **正式结果还没有：** 正式的 stageB 结果要等 5824 写出 L2 窗口后再跑 KK/OPE。截至 11-06 14:47，5824 仍在算 122→183。
- **大文件没下载：**
  - 5821 的 L0/L1 窗口：`/nfs/work/researcher/Tcc_XY_Lean_20261028/stageB/half/N12/windows`。
  - 6194 的 81 态检查点（约 91 GB）：`/nfs/work/researcher/Tcc_XY_Lean_v21_20261102/stageB/half/N12_L2/windows/partial/L2_k081.ckpt`。
  - 3663 的 `half/blocks`（81 GB）和 `half/segment.ckpt`（9.6 GB）。
  - 6436 的 `operator_terms`（379 MB）。
- **相关分析：** 截断测试、N5–12 序列和外推见 `../phiphiJ_N12_prelim81_20261104/`（`README.md`、`N12_prelim81_result.md`）。

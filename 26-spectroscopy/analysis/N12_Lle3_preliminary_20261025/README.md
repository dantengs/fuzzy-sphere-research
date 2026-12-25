# N12（L ≤ 3）初步数据包（2026-10-25）

SO(5) DQCP fuzzy sphere 模型 N=12 的整数扇区 (0,0)、(0,1)、(0,2)，L0–3。内容包括：KK、宇称、fullQ 插入边、三点函数的集群记录，以及盲分析（blind_pd_pipeline v0.3.5，配置 blind_v6）中 N12 部分的结果。

**状态：初步版。** 两条限制：
- **(0,0) L3 没有 KK 守护源**：它缺 L3→L4 边，因为 (0,0) L4 的 target 窗口要等 3889 算完。所以这个扇区的能级只能被判为 descendant 或 unclassifiable，不会出现 primary。
- **盲分析结果来自开发环境**：本机 Python 3.14.6 / numpy 2.4.6 / pandas 3.1.0，不是冻结的 3.10.12 / 2.2.6 / 2.3.3，正式运行还没做。

3889（N12b 主链，12 个 block，KK 统一在一个 run 里）完成后，会按正式数据重做并替换本包。

本包不含任何解盲内容，也没有读取 arXiv:2306.16435 的数值或标签。

## 数据来源

| 内容 | 作业 / 脚本 | 结果 |
|---|---|---|
| block 本征态（8 个扇区） | run 3888（`supp_v0116_20261012/N12`） | (0,0) L0、L2；(0,1) L1、L3；(0,2) L0–3 |
| kkext：以 target 窗口为源的 KK | 5353 补边，5442 classify（5438 因拒绝覆盖旧文件失败） | (0,0) L1、L3；(0,1) L0、L2 |
| shadow run（硬链接合成） | 5440 `build_shadow` | 12 个投影，29 条边 |
| N5 回归（parity 和 fullQ 的改版脚本） | 5439 | parity 逐字节相同；fullQ 最大差 1.4e-17 |
| 物理宇称 | 5441 `parity_run_targetonly.jl` | 24 个窗口全部是纯宇称态；峰值 315 GiB |
| fullQ 插入边 | 5537 `xy_full_sources_sectors.jl` | 758 行，13 条边；1 h 09 m；峰值 97 GiB |
| 三点函数 ope3（N12a lowL） | 5425（epyc9755，image_bytes 40e9） | 18 个命名通道；52 min；212 GiB |
| 盲分析导出 | `export_kk.jl` v0.3.5、`export_ope_edges.jl`（登录节点，只读） | `export_N12_20261025.tgz`，sha256 efae744d… |

## 目录
| 目录 | 内容 |
|---|---|
| `01_cluster_records/` | 集群文件原样，路径相对 `/nfs/work/researcher`，共 57 个：<br>• `review/n12_blind_prep_20261024`：shadow、parity、fullQ、回归作业的脚本和日志<br>• `review/kkhelper_20261021/N12`：kkext 的 fill 和 classify<br>• `review/ope3_20261012` 与 `logs`：5425<br>• `blind_pd_20261021/review_v035`：导出脚本和日志<br>• `results/*`：shadow、ope3、fullQ、parity 的轻量结果文件（csv、toml、tsv） |
| `02_blind_inputs/` | 盲分析的输入包：`kk/N12`（meta.json 和 29 个边二进制）、`ope/N12`（13 条边和 xy_blocks_raw.csv）、`physics/N12`（parity、ope3、run 文件）；内含 SHA256SUMS |
| `03_blind_results_dev_env/` | v6 开发运行中 N=12 的行：primary、原始能级分类、family、敏感性、精确 OPE 行；含 N12 点的轨迹和 OPE 曲线；`gates_N12.json`；完整运行的 MANIFEST；`blind_v6.json` |
| `04_summary/` | 便于查阅的汇总：`N12_sector_coverage.csv`（逐个 (扇区, L)：源类型、窗口态数、Δ 范围、守护 Δ、缺失的边、各分类计数）；`N12_primaries_Delta_le_6p25.csv`；`tracks_with_N12_compact.csv`；`ope_insertions_phi_S_T_with_N12.csv` |

## 要点
- 门槛：
  - K² 回归 40 个通道，最大相对差 5.3e-15；
  - OPE 回归：N12 的 758 行全部匹配；
  - gauge 检查：27 条边的 target 列 sha 与源窗口完全一致；
  - 扇区泄漏 5.2e-17。
- 锚点：J 的 Δ=2；stress 的 Δ=2.999996；φ 0.5899、T 1.4695。三者的 KK κ 都为 0，Pnorm 闭合在 1.01–1.06 之间。
- 106 个 primary 模式，264 个原始能级。Δ≤6.5 的 80 个 primary 全部接上 N5–11 已有的轨迹。
- 覆盖缺口：
  - (0,0) L3 有 18 个能级为 `unclassifiable_unguarded`；
  - (0,1) 在 L0 没有 Δ≤5 的标量 KK 源，所以没有 fullQ 边（N11 也一样）；
  - 没有 L4；
  - 半整数扇区 (½,½) 不在本包中（stageB half 仍为 N5–11）。
- 盲重收缩与生产 ope3 一致：φφS 0.2007、φφT 1.1940、SSS 0.3605。SSS 从 N9 到 N12 依次为 0.168、0.248、0.310、0.361，单调增长；它的 1/N 外推受模型主导，不可靠。

## 相关文档
- `analysis/n12_blind_prep_20261024.md`：shadow、parity、fullQ 的准备过程
- `analysis/n12_ope3_5227_node_reboot_20261024.md`：5227 / 5425
- `analysis/blind_pd_pipeline/docs/CHANGES_v0.3.5.md`：导出器和流程的改动与回归
- `analysis/handoff_20261025.md`：第 4b 节

`SHA256SUMS` 列出本目录下除它自己之外的全部文件；同级的 `N12_Lle3_preliminary_20261025.zip` 是本目录的打包。

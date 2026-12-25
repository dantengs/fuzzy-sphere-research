# blind_pd_pipeline v0.3.4（2026-10-23）：并入 N11

配置：`config/blind_v5.json`。
- sizes 5–11；main fit 6–11；窗口拟合用 [5–9] 和 [7–11]。
- κ 阈值池保持 N6–10 冻结。
- Delta_max 对所有 N 统一为 6.25。
- half 扇区的 stageB 和原始窗口边都覆盖 N5–11。

结果：`results/blind_v0.3.4_20261023`。独立复跑 `_repro` 的 20 个输出逐字节一致，MANIFEST 只有 created 字段不同。
- MANIFEST 记录了 1382 个输入文件的哈希；1245 个 bin 读取时逐个核验了 sha。
- 运行环境：Python 3.10.12、numpy 2.2.6、pandas 2.3.3，与 v0.3.3 相同。
- 单元测试和 KK 回归（N5–11）全部通过。N11 的 KK 回归：150 个通道，K² 最大相对差 3.8e-15，guarded id 不一致数为 0。

## N11 输入（集群作业 5327，见 `inputs/export_N11_20261023/README.md`）
- **kk、ope（fullQ）、stageB half**：由 export_kk、export_ope_edges、export_stageB 导出。stageB 的数据来自 `resource_changes/N11_L4raw_KK3_256c_20261020/output`。
- **half 原始窗口边**：12 条，由 `xy_half_rawtarget_v2.jl` 算出（sha 5b25091a，XY_RAWTARGET_LMAX=3，N11 的 KK 只到 L≤3）。集群端门槛：投影回归 ≤1.5e-14，Gram 回归 ≤7e-16。
- **physics**：`inputs/physics_Nle11_20261023/N11`。其中 ope3.toml 和 parity.csv 与集群上的 `ope3_20261012/N11`、`parity_20261013/N11` sha 一致。
- **production rows**：`stageB_production_rows_20261023/half/N11/xy_blocks_raw.csv`，取自导出包里的 `xy_blocks_raw_production.csv`。

## 代码改动（v0.3.3 → v0.3.4）
- 没有 release 行的 N（即 N11），归一化 Z 从 ope3.toml 读取。已有 release 行的 N，代码会核对两处的 Z 一致。
- 整数扇区的 OPE 回归：N11 改为对照 fullQ 导出行，用新配置键 `ope_fullq_rows_extra`。结果 17739/17739 行匹配，最大绝对差 3.6e-14。
- 有原始窗口边时，不再查找 image norm：`truncation_out_image_norm` 记为 NaN。这一列只是诊断，不影响物理值。
- 回归检查：用 v4 配置跑 v0.3.4，20 个输出中 19 个与 v0.3.3 逐字节相同。剩下的 stageB 行表只差上面那一列诊断。

## 与 v0.3.3 对比（`results/blind_v0.3.4_20261023_compare/`，脚本 `tools/compare_v033_v034.py`）
- **N≤10 的逐 N 结果，物理上不变**：
  - 以下各表的 N≤10 部分完全相同：raw_levels_classified、primary_modes_all_copies、raw_levels_all_copies、ope_rows_integer_exact、ope_rows_half_production、cross_sector_classification、stageB_raw_levels、family_spans、borderline_levels。
  - ope_rows_stageB_exact 只差 truncation_out_image_norm（见上）。stageB_primaries 只差 dDelta_to_integer，最大 2.7e-14。
  - primaries_per_N 有 47 个多副本 primary 换了代表副本：phys_id、Δ（差 ≤3.4e-14）、分类、轨迹名都相同，只有 block、pid、X、dominant_index、Pnorm_ratio、level1_deviation 这几个随副本而变的诊断列不同。原因是 `run.py:108` 用 `sort_values("sigma_Delta")`（默认的非稳定排序）挑代表副本，而 sigma_Delta 大量为 0，并列时的排序结果会随整表行数变化。物理上无影响；下一版可以改成稳定排序，并加入明确的并列规则。
- **κ 阈值不变**：0.04217，因为阈值池仍是 N6–10。
- **轨迹**：162 条，名称完全相同，其中 123 条有 N11 点。
  - 外推截距变化：中位数 0.008，90% 分位 0.024，最大 0.070（5|L4|P+1|b1）。
  - fit ok 由 112 条变为 109 条。35|L4 b2、35p|L3 b1、105|L3 b1 三条的 N10 能级 Δ≈6.48，超出 N11 覆盖的范围（约 6.0），所以变为 partial_main_window。1|L0 b4 和 1|L3 b1 多了 N11 点，由 insufficient_points 变为 partial_main_window。
- **OPE 曲线**：707 条，与 v0.3.3 一一对应，其中 560 条有 N11 点；拟合成功的由 599 条增至 604 条。
  - 截距绝对变化：中位数 0.0054，90% 分位 0.032，最大 0.186（S|4 14|L0 b2→14|L4 b2，v0.3.3 的误差为 0.87）。
  - 599 条可比曲线中，567 条的变化落在 v0.3.3 的 err_main 以内。
- **关键通道**（λ_iso，主拟合 6–11）：

  | 通道 | v0.3.3（N6–10） | v0.3.4（N6–11） | N11 值 |
  |---|---|---|---|
  | φφS（1\|L0 b2） | 0.5343(92) | 0.5374(121) | 0.4389 |
  | φφT（14\|L0 b1） | 1.2385(35) | 1.2377(43) | 1.1905 |
  | φφJ（10\|L1 b1，half） | 1.0935(31) | 1.0958(53) | 1.0748 |
  | φφstress（1\|L2 b1） | 0.7820(184) | 0.7881(243) | 0.5904 |
  | SSS | 1.12(20) | 1.09(23) | 0.3102 |
  | TTS（S 插入） | 0.6498(108) | 0.6542(151) | 0.7814 |

  所有关键通道的变化都在原误差以内。误差略有增大，因为 err_main 现在包含 [7–11] 窗口的差。
- **N11 自身**：
  - primary 模式 470 个，raw 能级 531 个。
  - 分类：primary 64、descendant 176、mixed 62、nonprimary 27（N10 依次为 64、173、66、33）。
  - 跨扇区分类一致率 96.5%（N10 为 97.6%）。
  - 锚点：J 为 2.0；stress 为 3.0000024；φ 为 0.5874；T 为 1.4631。
  - stageB half 的 primary 有 109 个（N10 为 129 个），因为 N11 的覆盖只到 Δ≈6.0。

## 解盲与最终表格（2026-10-23 晚）
- **解盲**：`python3 -m blindpd.unblind results/blind_v0.3.4_20261023 ../Nle10_corrected_release_20261019/inputs/paper/table_vi_paper_inventory.csv results/blind_v0.3.4_20261023_unblind`。运行前先按 MANIFEST 校验了盲结果，未作任何修改。
  - **Table III（N6–11 线性外推，论文约定）**：

    | 通道 | 本文 | 论文 | 差/合并误差 |
    |---|---|---|---|
    | φφT | 1.2377(43) | 1.242(7) | −0.52σ |
    | φφS | 0.2403(54) | 0.235(8) | +0.55σ |
    | φφJ | 0.7748(37) | 0.771(3) | +0.80σ |
    | φφstress | 0.1246(38) | 0.121(8) | +0.41σ |

  - **Table VI（N10）**：87 个一致，9 个部分混合，3 个不一致，30 个论文为空白，与 v0.3.0 相同（N10 的逐 N 结果没有变化）。
- **表格**：`tools/make_tables_v2.py` 在 make_tables.py 的基础上做了三处改动：N 列表改为从数据读取；T1 增加 Δ_N11 列；新增 T2c_levels_N11；T3 增加 λ_iso_N11 列。输出在 `results/blind_v0.3.4_20261023_tables/`。

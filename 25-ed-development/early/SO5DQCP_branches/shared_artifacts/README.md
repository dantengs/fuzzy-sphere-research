# SO(5) DQCP 共享下载产物

来源：`X:\research\fuzzy sphere技术学习\remote_results`

这里只复制具有明确 `so5_dqcp_sp4_half_filled` 身份的结果，没有复制 O(5) vector-model 的 `protected_tuning_a168450` 或 `nm9_edf2e09`。

## `clusterseu_prod_20260905_kk_n9_projected_ope`

N=9 的缓存/projected-OPE 结果。包含结果表、投影信息、验证状态和哈希；供 N=9 external-OPE 与 RBM 缓存身份核对。

## `clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3`

N=10 缓存驱动 projected OPE 正式结果，包含：

- `SUCCESS`、`VALIDATED`；
- `summary.csv`；
- `projected_ope.csv`；
- `projection_coefficients.jls`；
- `k2_spectrum.csv`、`k2_sensitivity.csv`；
- cache index/validation；
- SHA-256 与 recovery provenance。

它是 `so5-dqcp-n11-census-scale` N=10 adapter 的关键只读输入旁证。复制的结果文件不包含完整大状态缓存；CSV 内的 NFS 路径仍指向原 cluster-example 位置。

## `atlas_v6`

N=6--10 full-spectrum atlas，包含：

- normalized spectrum；
- sector-state ledger；
- physical multiplet membership；
- legacy regression；
- source ledger；
- `SUCCESS`、`VALIDATED` 和 SHA-256。

## `plans_v6`

与 atlas 对应的 N=6--10 计算计划、channel plan、shard plan、level ledger 和 physical multiplet membership。它描述了全谱/K 投影任务如何分片和闭合，不等于所有 raw eigencache 都已复制到本机。

## 源内容清单（不含本说明文件）

- 文件数：95；
- 总大小：约 5.37 MiB；
- 所有目录均保持源目录文件名和层次，未改写内部路径或哈希字段。


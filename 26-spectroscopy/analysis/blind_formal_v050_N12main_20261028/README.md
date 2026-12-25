# 正式盲分析 v0.5.0：N12 换成 3889 主链（2026-10-28）

本目录只放这次正式运行的输入、配置和结果。代码用冻结的 `analysis/blind_pd_pipeline_v0.5.0_20261025`，一行未改；那个目录的 config 是只读的，所以新配置放在这里。

## 输入（`inputs/`，全部是复制件，旧输入未改）

| 目录 | N5–11 | N12 |
|---|---|---|
| `kk/` | 与 `blind_pd_pipeline/inputs/kk_export_20261021/export` 逐文件相同 | 3889 主链的 KK 导出（30 条边 + meta），取自 `fuzzy sphere计算事务/N12_mainchain_blind_20261028/exported/mainchain/kk/N12`，导出收据见该目录的 `mainchain_export_receipt.json` |
| `physics/` | 与 `physics_Nle12_20261025` 逐文件相同 | 3675 宇称（parity.csv、parity_kk.csv）、3663 ope3（ope3.toml 等）、3889 run 文件；14 个文件已与集群现值逐个核对 SHA |
| `ope/` | 与 `ope_export_20261021/export` 相同 | 待作业 5813 的 fullQ 完成后，由 `cluster/post_fullq_export.sh` 导出 |

## fullQ 作业

- 脚本 `fuzzy sphere计算事务/N12_mainchain_blind_20261028/fullq_job/fullq_mainchain_v2.sbatch`，集群副本在 `review/n12_mainchain_blind_20261028/`。
- 相对原 v1 只改了三处：节点改为 xeon8474c-512-1（epyc9755 全部被其他项目占用）；增加 parity_kk 覆盖 12 个扇区的检查；增加内存采样。`/usr/bin/time` 改为可选，因为作业 5812 在该节点上找不到这个命令，主计算开始前就退出了，没有写出任何输出。
- 5813：10-28 11:46 CST 开始运行。输入为 3889 run 与 3675 parity_kk.csv（SHA `42072929…`），代码 v0.2.7 src 树（`5da4202f…`），脚本 `xy_full_sources_sectors.jl`（`e561eb36…`）；输出到新目录 `results/fullQ_mainchain_20261028/N12`。

## 配置

- `config/blind_v8.json`：blind_v7 只改输入路径、`ope_fullq_rows_extra`、`window_policy_N12`、`run_id` 和 `status`，其余规则完全相同。
- `config/blind_v8_gate085.json`：在 blind_v8 基础上只把原始态权重门槛改为 0.85，作为敏感性对照，不是正式门槛。

## 运行方式（OPE 输入就绪后）

```
cd E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.0_20261025
"E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\.venv\Scripts\python.exe" -X utf8 -B -m blindpd.formal <本目录>\config\blind_v8.json <本目录>\results\blind_v8
```

0.85 对照版的运行方式相同，输出到 `results/blind_v8_gate085`。

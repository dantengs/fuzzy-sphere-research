# export_N11_20261023

来源：集群作业 5327（`/nfs/work/researcher/Tcc_XY_Missing_20261017/rawtarget_20261022/jobs/n11_export_rawtarget.sbatch`，example-node-384-4，2026-10-23 11:26–12:44）。
- 集群包：`/nfs/work/researcher/blind_pd_20261021/export_N11_20261023.tgz`，sha256 bf0b23f5d58cf1ce195a6b69cbbc97777f7fe6ad4789f6584976e08963f188a4（下载后已复核一致）。
- 包内各部分在盲分析 inputs 中的位置：
  - kk/N11 → `kk_export_20261021/export/N11`
  - ope/N11（含 fullQ 的 xy_blocks_raw.csv）→ `ope_export_20261021/export/N11`
  - stageB/half/N11（bin、stageB_meta.json）→ `stageB_export_20261021/exportB/half/N11`
  - stageB/half/N11/xy_blocks_raw_production.csv → `stageB_production_rows_20261023/half/N11/xy_blocks_raw.csv`
  - rawtarget_half_N11 → `stageB_rawtarget_20261023/half/N11`（rawtarget_manifest.toml 在顶层，bin 与 rawtarget_meta.json 在 export/ 下）
- 集群端门槛：原始窗口边 12 条，投影回归 ≤1.5e-14，Gram 回归 ≤7e-16，源/目标 sha 全部一致。

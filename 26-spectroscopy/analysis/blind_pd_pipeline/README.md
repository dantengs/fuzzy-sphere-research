# blind_pd_pipeline v0.3.0

模糊球 SO(5) DQCP 数据的盲分析流程：KK 投影定 primary → 用 P 像构造后裔家族并挂父 primary → 跨 N 对应（不用能量排序）→ 1/N 外推 → OPE 系数按自洽约定重新挂接 → 冻结后才解盲。约定见 `docs/CONVENTION_v2.md` 及其增补 `docs/CONVENTION_v3.md`（v1 保留作历史）；论文附录草稿见 `docs/APPENDIX_draft_v2.md`。

## 目录
| 路径 | 内容 |
|---|---|
| `cluster/export_kk.jl` | 集群端只读导出器：KK 边与投影（只依赖 Base、Serialization、SHA） |
| `cluster/export_ope_edges.jl` | 集群端只读导出器：fullQ 插入算符边（供 OPE 精确收缩） |
| `cluster/export_stageB.jl` + `.sbatch` | 集群端只读导出器：stageB 扇区（半整数窗口、(1,1) 扩窗）的窗口标签、KK 边与模式、插入算符边。窗口文件很大，须用作业运行 |
| `tools/make_tables.py` | 由盲分析结果和解盲结果生成工作簿与 CSV（含归一化台账、跨扇区对比） |
| `blindpd/` | Python 包（依赖 numpy、pandas）：io、kk、thresholds、spectrum、tracking、fits、ope、run、unblind |
| `tests/` | `test_regression_kk.py`（必须复现生产 K² 本征值）、`test_units.py` |
| `config/blind_v1.json` | 本版全部判据，运行前冻结 |
| `inputs/kk_export_20261021/` | N5–10 导出数据及其 tgz（SHA256 d686d0ff…） |
| `results/<run_id>/` | 每次运行一个新目录，含 MANIFEST.json（输入、代码、输出的 SHA） |

## 运行
1. 集群导出（每个新的 run 目录做一次）：
   `julia --startup-file=no cluster/export_kk.jl <Tcc run dir>/N<n> <out>/N<n>`
   `julia --startup-file=no cluster/export_ope_edges.jl <fullQ dir>/N<n> <out>/N<n>`
   打包下载后放进 `inputs/<新目录>/export/`，并在 config 中设置 `kk_export` 和 `ope_export`。
2. 回归门与单元测试：
   `python3 tests/test_regression_kk.py config/<cfg>.json`
   `python3 tests/test_units.py`
3. 盲分析：
   `python3 -m blindpd.run config/<cfg>.json results/<new_run_id>`
4. 解盲（只在第 3 步结果冻结之后做，会先校验盲结果的 SHA）：
   `python3 -m blindpd.unblind results/<run_id> <table_vi_inventory.csv> results/<run_id>_unblind`

## 扩展到新数据
- 新的 N 或新的 run：先导出，把 N 加进 config 的 `sizes`，并同步更新 `main_fit_sizes` 和 `window_fit_sizes`；`physics` 目录下要有该 N 的 `parity.csv`。
- 判据只能通过新建 config 文件修改，旧 config 和旧结果目录都不改。
- 程序拒绝写入非空的输出目录。

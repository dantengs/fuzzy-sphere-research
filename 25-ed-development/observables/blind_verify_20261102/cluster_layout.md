# 集群与 NAS 目录约定（交给 S5；只有路径和命名规则）

## 集群工作盘（SSD）
- 根目录：`/nfs/work/researcher/`
- 谱、KK、OPE 主程序的运行输出：`Tcc_v0.0.1_20261011/results/<运行名>/N<n>/`，部分运行名下直接就是 N 子目录。每个运行目录里有 `manifest.toml`（版本、代码树、阶段状态、配置摘要）和运行配置 `*.toml`。
- 检查点格式：目录名以 `.ckpt` 结尾，里面是 `payload.jls`（数据）和 `sha256.txt`（数据的 sha256）。
- 三点系数（ope3）输出：`Tcc_v0.0.1_20261011/results/ope3_<日期>/N<n>/`。
- 宇称、fullQ 等后处理：`Tcc_v0.0.1_20261011/results/parity_<日期>/`、`fullQ_<日期>/`。
- 半整数扇区补算：`Tcc_XY_Missing_20261017/`；N12 半整数低 L：`Tcc_XY_Lean_20261028/`（**作业仍在运行，其中的数据一律视为“未完成”**）。
- 部分 N 的段基底输入：`Zhou_v005_ParallelTune_20261006/inputs/N<n>/`，以及 `Zhou_v0.0.3_*` 目录下的检查点。
- 其他复核目录：`review/<名称>/`。
- **不要读：** 任何 `*.md`、`*.txt` 报告和日志正文、csv/tsv 结果表、`physics_report*`。

## NAS 备份（HDD）
- 根目录：`/archive/researcher/fuzzy_sphere/SO5DQCP/`
- `ckpt_le11_20261022/`：N5–N11 各一个包 `SO5DQCP_N<NN>_ckpt_20261022.tar.zst`，包旁有 `N<NN>.paths`、`N<NN>.source.sha256`、`N<NN>.VERIFIED`、`N<NN>.pruned.tsv`（从 SSD 删除了哪些文件）；另有补充包 `SO5DQCP_supp_20261023.tar.zst`。
- `ckpt_nonN10N12_20261031/`：两个窗口包，包旁有 `*.source.sha256`、`*.VERIFIED`。
- `ssd_cleanup_20261102/N<NN>/<分支>/SO5DQCP_N<NN>_<分支>_<数据集>.tar.zst`：包旁有 `.paths`、`.source.sha256`、`.VERIFIED`、`.pruned.tsv`。总清单 `units.tsv`。（这批备份完成后才存在完整内容。）
- 包内路径都相对于 `/nfs/work/researcher/`。解压方式：`tar -I zstd -xf <包> <包内路径>`。

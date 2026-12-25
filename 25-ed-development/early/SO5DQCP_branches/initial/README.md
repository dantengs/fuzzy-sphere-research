# 原技术学习仓库 SO(5) DQCP 工作区快照

## 来源

- 原目录：`X:\research\fuzzy sphere技术学习`
- 复制日期：2026-09-14
- 原主工作区分支：`codex/o5-rbm-pilot`
- 原 HEAD：`6cf69dcfa098160a646ac9f014f343f737becc12`
- 同提交正式 DQCP 分支名：`codex/so5-dqcp-k-projection`

## 为什么单独保存

原主工作区包含大量未提交的 SO(5) DQCP 代码、调度控制、CSV、图和本地/集群结果。它们对解释后续 `so5-dqcp-n11-census-scale` 和 N=10 publication pipeline 很重要，但不能伪装成 `6cf69dc` 的 Git 提交内容。

因此本目录以“dirty working-tree snapshot”形式整体复制：

- `dqcp_reproduction/dqcp_k_projection/`：提交后继续发展的 queue projection、测试和 N=6--8 结果；
- `dqcp_reproduction/dqcp_analysis/`：full-spectrum、K cache、projected OPE、N=10 pipeline、有限尺寸外推、atlas、验证和调度脚本。

复制时没有删除原目录，也没有包含原仓库 `.git`、Julia runtime/depot 或 O(5) vector-model 的 `o5_run`。

## 源内容清单（不含本说明文件）

- 文件数：805；
- 总大小：约 226.35 MiB；
- Julia 文件：53；
- Python 文件：69；
- Markdown 文件：18。

## 使用注意事项

1. 此目录不是 Git commit snapshot；可复现引用应优先指向相邻两个 `git_snapshot`。
2. 很多脚本保留原 cluster-example 绝对路径，复制后不会自动变成可本地运行路径。
3. `results/`、`local_runs/`、`full_spectrum_inputs_*` 中既有验证结果，也有 smoke/intermediate 数据；应读取各自 `SUCCESS`、`VALIDATED`、manifest 和 validation 文件，而不能只按目录名判断成熟度。
4. 新的 external-OPE Julia 修复位于 `../so5-dqcp-n11-census-scale_a25da0f/git_snapshot`，优先级高于这里的旧副本。
5. 不建议直接在本快照继续开发；它的用途是历史恢复、输入追踪和结果核对。

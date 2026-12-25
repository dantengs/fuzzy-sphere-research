# 多参数整链任务

一个计划使用同一份冻结发布和 OpenBLAS。每个参数点引用一个已冻结的配置，数组中的链号覆盖配置的 `chain_id`。例如，下面的 `plan.json` 用两个随附的小配置演示流程，样本量仅适合检查程序。

```json
{
  "points": [
    {"config": "tiny.json", "chains": [0, 1, 2]},
    {"config": "n8_probe.json", "chains": [0, 1, 2]}
  ]
}
```

在 Linux 项目根目录，令 `R` 为冻结目录、`BLAS` 为冻结时登记的动态库、`OUT` 为尚不存在的独立目录。先只读检查整个计划。

```bash
python -B -m frontend.campaign "$R" "$BLAS" "$OUT" plan.json
```

预检核对清单成员的文件摘要、可执行文件、作业脚本、BLAS 和每个配置。配置名直接取自 `src/configs`，例如扫描耦合常数时先为各点准备完整配置并一起冻结。链号为非负整数。程序拒绝重复的配置名、除随机流标识以外完全相同的参数计划和重复的 PCG64 初态。不同参数点可用相同的链号，但要通过不同的 `task_id` 或 `root_seed` 区分随机流。

每个点使用配置名去掉末尾 `.json` 后的名称作为输出子目录。计划文件占用 `OUT/campaign.json`，因此预检会拒绝 `campaign.json.json` 及其同名大小写变体。

确认发布已通过所需的标杆后，可显式提交。可选的 `--node` 对所有点生效。

```bash
python -B -m frontend.campaign "$R" "$BLAS" "$OUT" plan.json --submit
```

提交时重新预检，独占创建输出目录，将清单、二进制、库和配置的 SHA-256 以及配置和链号写入 `OUT/campaign.json`。随后按计划顺序调用原来的 `frontend.submit.submit`。各点分别提交一个 Slurm 数组，生成如 `OUT/tiny/chain-0` 的链目录和 `OUT/tiny/audit` 下的提交记录。预检失败不会提交任何任务。提交过程中如果调度器报错，先前已经提交的任务仍会运行，应先核对各点审计文件和作业状态，避免重复提交。

全部完成后按原计划汇总。

```bash
python -B -m frontend.campaign "$R" "$BLAS" "$OUT" plan.json --analyze > results.json
```

汇总时复核计划与冻结摘要，对每条链核对配置、链号和程序库身份。每个点都重新调用 `frontend.analysis.analyze` 读取完整检查点或只读分析包，结果分别位于 `reports.tiny` 和 `reports.n8_probe`。任一点缺链、不完整或身份不符都会终止汇总。只有进程成功退出时才能使用重定向的 JSON。不同参数点之间不合并统计量，误差估计和物理适用范围沿用[物理约定](physics.md)。

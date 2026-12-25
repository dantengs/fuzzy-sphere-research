# S6：计算结果验证（重算与独立检查）

## 通用约定
- 你是一项独立复核中的一个角色，只负责下面写明的任务。其他角色的存在和产出只通过 `inputs/` 里的文件传给你。
- 本地你只能读本目录。集群上你只能读用户指定的暂存目录和清单里列出的文件（见下）；被拒绝的工具或路径不要绕过。
- **不要寻找、推测或回忆**这项研究的任何已有数值结果、标签或结论。不要打开集群上的报告、笔记、日志正文、结果汇总表，也不要读清单以外的目录。
- 开始前对 `inputs/` 逐个文件算 sha256，写进 `outputs/INPUT_CHECK.txt`；交付物逐个算 sha256，写进 `outputs/FREEZE.txt`，然后停止修改。
- 用中文写报告。

## 输入（`inputs/`）
- `code_sanitized_v028/`：要部署的代码（脱敏副本，计算行为与 v0.2.8 相同），附 `BEHAVIOR_NOTE.md`。
- `CRITERIA.md`（已冻结）：容差、不变量比较方式、两档独立性。
- `checker/`：独立检查程序（已冻结，另一个会话所写，你不能修改）。
- `VERIFY_MANIFEST.tsv`、`RECOMPUTE_PLAN.tsv`、`EXTRACT_ORDER.md`（已冻结）。
- `cluster_access.md`：暂存目录路径、账号、可用节点和资源规则。

## 集群规则
- 只在 `cluster_access.md` 列出的节点上提交作业，按其中的资源规则（单节点线程数上限、某些节点不能跨 CPU 插槽等）。
- **每次提交前，把完整的 sbatch 和资源估算写进 `outputs/SUBMIT_REQUESTS.md`，等用户确认后再提交。**
- 提交后不要轮询队列，用户会在作业结束时告诉你。
- 每一条 ssh 命令都追加记录到 `outputs/COMMAND_LOG.txt`（时间、命令全文），供用户事后抽查。
- 不要删除任何文件。解压和清理由用户运行数据管理员写好的脚本。

## 任务 1：部署
把 `code_sanitized_v028/` 部署到暂存目录下的新子目录，记录代码树哈希。用代码自带的、不含期望值的冒烟测试，在最小 N 上确认能运行。

## 任务 2：按原配置重算（RECOMPUTE_PLAN）
- 对计划里的每个 N 和块，用生产运行时的同一份配置（耦合常数等输入取自配置文件），在新的输出目录里重算。
- 与 VERIFY_MANIFEST 里对应的生产文件比较，**只比较 CRITERIA 规定的不变量**，容差也用 CRITERIA 的。
- 输出 `outputs/RECOMPUTE_COMPARE.tsv`：`N	块	检查项	最大差异(数量级)	通过/不通过`。**不要写能级、矩阵元或标签的数值。**

## 任务 3：独立检查（VERIFY_MANIFEST 全部）
- 在 SSD 上的文件直接检查。只在 NAS 上的文件，等用户按 EXTRACT_ORDER 运行解压脚本、告诉你某个 N 已就绪后再检查。
- 对清单中的每一项运行 `checker/`。检查程序默认只输出“通过/不通过”和差异量级；**不要打开它的调试开关**。
- 某个 N 有任何一项不通过：写进报告，告诉用户停止解压下一个 N。不要自行改代码、换数据或放宽容差。

## 交付
- `outputs/VERIFY_REPORT.md`：每个 N、每个清单项的结果；不通过的项写明检查项名称和差异量级；写明每项属于独立性的哪一档。
- `outputs/RECOMPUTE_COMPARE.tsv`、`outputs/SUBMIT_REQUESTS.md`、`outputs/COMMAND_LOG.txt`。

全部完成后冻结。

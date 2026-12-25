# 源码树状态快照

外层工作区及四个隔离树的观测时间：2026-12-20 09:11:20.213532 至 09:11:21.360162 UTC。源码父仓库另于 09:13:03.917324 至 09:13:04.154718 UTC 补充核对。这里只读取 Git 分支、HEAD、状态及文件名，没有读取源码内容、差异正文、物理数据、数值报告或封存内容。Git 命令设置 `GIT_OPTIONAL_LOCKS=0`；未修改代码、索引或提交。n3 正在独立开发，以下 n3 状态保留原 09:11 快照，没有重新检查其状态。

`E:/research/DQCP_PQMC` 是独立的外层工作区仓库。实际源码父仓库及主工作树是其下的 `dqcp_standalone`；`git worktree list --porcelain` 确认 v1、v2、n3 的隔离树均由这个源码仓库登记管理。外层仓库的分支与脏状态不能替代源码父仓库或各隔离树的分支与状态。

| 目录及角色 | 分支 | 本次 HEAD | 工作树状态 |
| --- | --- | --- | --- |
| 外层工作区仓库 `E:/research/DQCP_PQMC` | `v2/redesign` | `a8e11d163d48d2e220a0d58090a6b74b4ef5b6e1` | 09:11 快照：9 个已跟踪文件修改；另有未跟踪文件和目录 |
| 源码父仓库／主工作树 `E:/research/DQCP_PQMC/dqcp_standalone` | `codex/feature-singlet-bridge-audit` | `4f2cdae90e8c7cdf01db901fd5a09d2a1e8ead7b` | 09:13 补充快照：Git 状态干净 |
| `.worktrees/ising-af-gk-v2`：冻结小规模 v2 的 MC 与审计源码来源 | `codex/ising-af-gk-v2` | `392708389f66d4f1803faee8b9750f1491b70ed2` | Git 状态干净，与 `final-freeze-spec.json` 的 MC/audit 提交一致 |
| `.worktrees/ising-af-gk-ed-v2`：冻结小规模 v2 的独立 ED 源码来源 | `codex/ising-af-gk-ed-v2` | `aab9fc9d17fa743fa10d328251aacb8aa9907bd3` | Git 状态干净，与 `final-freeze-spec.json` 的 ED 提交一致 |
| `.worktrees/ising-af-gk-n3`：独立 n3 MC/审计开发树 | `codex/ising-af-gk-n3` | `727f3c3fda554de6da656f7118a86b82588f8506` | 本次 Git 状态干净；这不构成冻结或科学验收 |
| `.worktrees/ising-af-gk-ed-n3`：独立 n3 ED 开发树 | `codex/ising-af-gk-ed-n3` | `aab9fc9d17fa743fa10d328251aacb8aa9907bd3` | 存在未跟踪目录 `experiments/ising_af_gk_reference_n3/`，其新增文件尚不属于本次 HEAD |

六个目录的 HEAD 在各自观测前后相同。分支、HEAD 和状态由多个只读命令依次获得，不宣称正在开发的目录具有原子快照一致性；尤其不能把 n3 的当前文件自动视作已冻结版本。09:13 的父仓库 worktree 元数据仅用于确认管理关系，不覆盖表中的 09:11 n3 状态快照。

## 角色与文件名

以下角色由部署元数据和目录分工确定，仅列文件名，不评价其算法或科学正确性。

- v2 MC/audit 的项目目录是 `experiments/ising_af_gk/`，包含 `CONTRACT.md`、`PLAN.md`、`REFERENCE.md`，以及 `audit.py`、`estimator.py`、`evidence.py`、`model.py`、`sampler.py`、`spectrum.py`、`supervisor.py`、`test_synthetic.py`、`transport.py`、`workflow.py`。生产 MC 与后续审计在冻结包中按既定白名单分开部署；同一源码树不表示在同一 worker 内执行。
- v2 ED 的项目目录是 `experiments/ising_af_gk_reference/`，包含 `README.md`、`SHA256SUMS`、`reference.py`、`sealed.py`、`sector_contract.py`、`test_sealed.py`、`test_sector_contract.py`。
- n3 MC/audit 的同名项目目录还列有 `CONTRACT_N3.md` 和 `test_minors.py`。本次只确认这些文件名属于 Git 清单，没有读取内容。
- n3 ED 在保留已有 `experiments/ising_af_gk_reference/` 跟踪文件的同时，新目录 `experiments/ising_af_gk_reference_n3/` 出现 `CONTRACT_N3.md`、`reference.py`、`sealed.py`、`test_sealed.py` 四个未跟踪文件。这是开发中状态，不能用旧 HEAD 代表这四个文件的字节。

外层工作区仓库九个已跟踪修改文件是：`dqcp_v2/analysis.py`、`cluster_stage1_campaign.py`、`correlators.py`、`parallel.py`、`propagator.py`、`run_targeted_validation.py`、`sampler.py`、`so5_pqmc.py`、`stabilization.py`。未跟踪项包含 `.coordination/`、`.worktrees/`、`dqcp_standalone/`、`fuzzy_ising_3d_v2/`、`ising_sphere_v2/` 及若干计算入口、原生后端和测试文件。本次未评估这些既有改动的来源或内容，也未进行合并。

完整 Git 元数据及四个隔离树的已跟踪/未跟踪文件名保存在 `source-tree-metadata-snapshot.json`，SHA256 为 `86d5316914f0181ac5df1205ab96443e066f992f8814ee1dc8760e025494c4ca`。Git 清单遵循忽略规则，不是所有忽略文件的文件系统清单。

源码父仓库的补充元数据保存在 `source-parent-metadata-snapshot.json`，SHA256 为 `b5cbdfed7ac249311c4ddf876acf9a76695a8214764d11017f3b9234c7878e03`。

## v1 保全

另行生成的 `v1-preservation-check.json` 在 2026-12-20 09:10:58.736169 至 09:10:58.813668 UTC，逐一以二进制流重算 `preserved-v1.json` 登记的 81 个文件 SHA256 和长度。结果为 **81/81 完全一致**，每个文件在哈希前后的大小及修改时间等元数据也保持稳定。

保全报告 SHA256：`611b72bd4a62658768c2369d955cfa20bc47ecbca4cbcff793d5b42ec4cae1b3`。检查没有解析或显示这些文件的正文；结果只覆盖登记的 81 个文件，不扩展为对未登记文件的完整性声明。物理结果的盲态门禁仍保持关闭。

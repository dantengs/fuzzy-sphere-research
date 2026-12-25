# 主线、试验与合并验收

这个仓库单独维护 DQCP 的 DMRG。版本目录与早期归档路径一致。默认主线 `main` 只接收已验证的提交，日常工作在 `feature/` 下进行。原仓库名、原分支和旧提交号出现在历史说明及收据中，可在[导入对应表](imported-history.tsv)查 197 个初始提交的原编号、新编号和相同的目录树对象。首个导入点为 `7d81bae`。合并到新仓库后，只用新提交号记录测算。

已在 `archive/20261223/` 下保留五个静态标签，分别为 `split-roots`、`spin5-j`、`spin5-t`、`physics-jt`、`verify-jt`。[另 109 个历史提交](experimental-history.tsv)与主线初始的 197 个提交没有交叉，全部 306 个目录树均与原仓对应提交的 `dqcp_dmrg/` 相同。标签仅用于复核历史实现，性能试验以当前功能分支为准。使用方法见[性能复审](../v0.4.0/docs/review/README.md)。

## 分工

| 分支 | 职责与合并条件 |
|---|---|
| `feature/merge-check` | 独立仓库说明、基准、原生依赖检查、合并前后小规模验收 |
| `feature/calibration-n12` | N=12 的四点、留出点、候选实算、同点升档和各点内存。保留粗档不合格样本 |
| `feature/calibration-n14` | N=14 的预测、有限键维实测、故障与续算。保持与 N=12 盲测隔离 |
| `feature/epyc-scaling` | 核心绑定、同父态往返和各阶段计时。只比较物理量通过的配置 |
| `feature/spin5-t` | 内部单态 T 的非零轨道磁投影、中心压缩和对原末态的独立核验 |
| `feature/spin5-j` | 守恒流 J 的辅助表示和中央压缩。检查峰值及末态核验成本 |
| `feature/split-roots` | 独立真空与 S、共享环境的顺序局部解。保留不加速的对照 |
| `feature/performance-review` | 全局独立审查、跨通道相容性、成本与优化取舍 |
| `feature/pair-env` · `feature/pair-env-next` · `feature/pair-transfer` | 双根共享环境、C++ 路径和同收敛条件下的换点。须保留原版、同父态对照和检查点身份 |
| `feature/spin5-t-warm` · `feature/spin5-t-readout` | T 的跨耦合续算和四个标量的独立读取。区分读数成本和真实求解成本 |
| `feature/jt-local` · `feature/jt-onesite` | J、T 的局部阈值和单站点试验。双站点恢复对照须独立保留 |
| `feature/t-matching` · `feature/sweep-budget` | 审查仅换 T 对四态匹配的影响，以及单个高精度端点能否减少整扫 |
| `feature/v4-guide` | [v0.4.0 开发导航](../v0.4.0/docs/README.md)，连接现行入口和历史证据 |

历史试验按原版本保留。三条单根路线的检查点字段、表示和通道范围有差异。不能整目录覆盖生产求解器。需要合入的实现先在基于最新主线的分支中做最小适配，按 N=6、8、10 顺序比较物理精度、耗时和峰值。N=6 的回归测算独立于这些专项实验。

## 每次合并

1. 从已验证主线开分支。先查组件库，列明行为改动及失败回退。保留对应试验数据。提交前检查版本、差异和文档链接。
2. 对功能分支最新提交执行 [N=6 小试](../qa/n6/README.md)。完成后把实测收据和完整提交号交给 `python -B qa/proof.py record $sha $receipt`。程序重新读取 Git 归档，核对全部运行输入、冷启动和换点结果，随后将收据写入 `refs/notes/dmrg-n6`。合并前有改动就对新提交重新验收。
3. 从当前 `main` 创建临时集成分支，执行 `git merge --no-ff feature/任务名`。在这个实际合并提交上再申请一次 N=6 测算，使用独立目录和作业号。重复上一步的收据核验与记录。检查时用 `python -B qa/proof.py check $sha`，其中 `$sha` 是合并提交的完整编号。脚本分别验证功能分支、合并后两份收据，还比较两个提交在两点的物理读数。
4. 全部通过后，切回 `main` 并以 `git merge --ff-only 集成分支名` 前进到已经测过的同一提交，不新增未测提交。推送主线及测算记录时使用 `git push --atomic origin main refs/notes/dmrg-n6`。复核远端的私有性、默认分支、提交号和收据。任一步失败都保留日志和分支，修复后验证新的提交。不得把失败的合并提交推进到主线。
5. 新检出时先执行 `git fetch origin refs/notes/dmrg-n6:refs/notes/dmrg-n6`，再用 `git config --local core.hooksPath qa/hooks` 开启[本地推送前验证](../qa/hooks/pre-push)。本地钩子检查主线的第一父链和两次物理测算，拒绝没有测算的提交。它只在配置了钩子的工作副本生效。完整验证须保留对应历史。检查时从二进制 Git notes 读取收据，勿用文本编辑器改写。

默认小试只运行 DMRG，直接调用 [gate.py](../qa/n6/gate.py)。历史 `point.sbatch` 的 N=6 `score` 入口会调用精确对角化，不能用作本仓库的日常验收。新的大规模任务还需先核对实际可用内存和临时盘空间，使用独立的任务临时目录。

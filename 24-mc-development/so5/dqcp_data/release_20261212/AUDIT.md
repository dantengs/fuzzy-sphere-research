# DQCP 独立版发布复核 · 2026-12-12

[私有 GitHub Release](https://github.com/dantengs/dqcp-pqmc/releases/tag/standalone-v4-frozen-20261212) · 本地源码包 (`dqcp-standalone-v4-frozen-20261212.tar.gz`) · [发布说明](RELEASE.md)

## 分支决策

发布前的远端 main 为 `96b6f3d`，独立版工作树 main 为 `4e4e742`。按提交可达性核对，以下每条分支相对独立版 main 的独有提交数均为零。无需重复合并。

| 分支 | 头提交 | 用途 |
|---|---|---|
| feature | 96b6f3d | 固定场精度检查 |
| codex/standalone | 130beda | 独立版基线 |
| codex/feature-variational | c6777ab | 变分补测 |
| codex/feature-masked-reanalysis | 3ee6ea5 | 匿名分析 |
| codex/feature-masked-audit | 4e4e742 | 封存结果复核 |

GitHub 查询未见开放 PR。旧工程的 freeze/v1-20261208 和 v2/redesign 含不同布局及历史 GPU、结果与配置，独立保留。外层工作树的 v2 对照源文件中，独立版已跟踪的 51 个文件在统一换行后全部相同，包括外层全部 9 个已修改的受控文件。没有把外层未追踪项整体并入，也未清理或提交外层工作区。

新发布分支 `codex/release-standalone-v4-20261212` 在独立复审后快进并入 main。GitHub 读回 main 和标签解引用均为 `4bd2e985f9758228499b512d739c3e53db31cdc2`，树为 `6d9daf05b4c292dcfe3b071b8c7a5caa352427b3`。GitHub 返回附件已发布，406846 字节，SHA-256 为 `b5fb03cfae8e0cca58ba53aacc39dd6c55676b9f950fd0e122327e09cfd9ebd3`。本地包内 164 个文件分别比对 Git 对象和工作树通过。未提交集群任务。

## 代码审查与证据

- 修复标杆原件与输出同路径、别名和日志覆盖问题。审核临界集体更新后单侧 QR 记录，在新链记录实际顺序并验证精简包传递。旧链缺字段时沿用接受位推断。终代原日志缺失成功状态时仍拒收，避免改变原盲分析准入。
- φ⊥ 对易子改用等价表达式消去极小 g 的相消误差。补上虚拟环境匿名运行、谱警告一致性和极限舍入测试。8 组历史匿名结果复算与原复核记录 (`verification.json`)一致，未改样本。
- 修复前 Linux 日志 (`baseline.log`) 记录虚拟环境加载、NumPy 返回复类型和 Windows 挂载目录不支持 0700 的失败。最终使用 Linux 原生临时区并检查暂存权限。最终 Linux 测试 (`release.log`) 123 项全过。Windows 测试 (`release-windows.log`) 111 项通过，12 项平台或原生限定跳过。
- 旧 BLAS 依赖 Fortran 共享库，初测最小环境未加载成功。为独立测试构建显式库路径 (`build-release.log`)后，默认内核在 N=8 标杆 (`benchmark.json`) 超过门槛。按旧标杆请求 Zen 后8 项均通过 (`benchmark.json`)，其中 N=8 的最大混合误差为 0.0625 ε，原上限为 64 ε。两种内核下的版本对照 (`kernel-comparison.json`) 分别核对修改前后的 55 个原有数组，均逐字节一致。内核名为请求值，未跟踪实际动态分派。
- 解析试验 (`physics.json`)、局部与集体判定边界 (`boundary.json`)、桥权重 (`bridge.json`)、病态场 (`spot.json`)、独立小系统验证 (`validation.json`)、N=3 场重放 (`replay.json`)、N=8 场重放 (`replay.json`)均通过。

测试只覆盖上述数值环境和样本。没有验证新集群提交、热化极限或平台的物理可靠性。旧样本分析仍限于探索。

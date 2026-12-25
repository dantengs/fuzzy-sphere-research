# N=8 DQCP cluster-example 恢复与回归工作记录

记录日期：2026-09-20  
目标项目：kimi-ds-gemini/  
目标分支：codex/fuzzy-sphere-v0.7.0-gemini-gpt  
记录状态：**r14 已冻结；远端脚本语法检查与 job 2569 代码门通过。物理作业 2573–2575 均在 solver 启动前 exit 1，没有谱输出。q00/q11 三处源码修复已写入本地未提交工作树，但尚未测试、部署或在集群验证。N=8 物理门未通过，N=10 未运行。**

## 1. 目标与工作约束

本轮目标是在代码重构后，于 cluster-example 运行 N=8 DQCP 的 q00/q11 谱回归，并逐 sector 与 Kimi 介入前的 SO5DQCP 旧结果核对。只有 N=8 的所有必需物理谱门均通过，才进入 N=10；如果发现不一致，必须保留具体 sector、分支、态匹配和数值证据，不能将缺数据或调度脚本错误称为物理谱不匹配。

用户约束包括：作业提交前先审核资源；提交前审核脚本（本人或独立 reviewer）；使用 cluster-example；后续子智能体使用 5.6 Luna Max Max；当前独立 reviewer 为 Luna Max。历史代码检查与物理谱计算是不同门槛，代码测试通过不代表 N=8 物理结果通过。

## 2. 本地项目、部署与旧基线

- 目标项目分支为 codex/fuzzy-sphere-v0.7.0-gemini-gpt，本地基线 HEAD 为 286e2ac906b51473782d7495175ee61068c9872f。工作树尚有未提交的重构和 N=8 相关改动。
- 已冻结的 r13 部署位于 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-r13，deployment id 为 r13，base commit 为 286e2ac906b51473782d7495175ee61068c9872f，来源清单 SHA-256 为 66fd2bcab0c0aecdf526deafdba235d473c4c37c5e705c8679a31dc5b31a6eda。r13 保持为不可变快照且未修改。
- 新的 r14 已在 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-r14 建立并冻结只读。identity：deployment_id n8-gemini-gpt-20260920-r14，base commit 286e2ac906b51473782d7495175ee61068c9872f，source manifest SHA-256 791f6c1bd8cbc7c90f695a795cde29eaa0d1f7c45377196658c899632369ae14；manifest 覆盖 154 个 source files。重算清单与 manifest 完全 cmp、sha256sum check、read-only 与 symlink gate 均通过。
- q11 旧源码输入使用已核验的只读快照：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920。它不是原项目可写目录；q11 exporter 以固定源文件哈希和 schema/provenance 验证来源。
- N=8 旧谱收敛审查见[旧 N=6–10 收敛审查](LEGACY_SO5DQCP_CONVERGENCE_AUDIT_N6_N10_20260920.md)。当前报告复用该报告已有证据，不声称本轮在本机重新计算了远端旧本征矢。

## 3. 工作时间线与当前证据

| 阶段 | 证据与结果 |
|---|---|
| 历史 r12 尝试 | job 2560/2561 在 Julia 源码加载阶段因 docstring 中的 <code>$SLURM_CPUS_PER_TASK</code> 被 Julia 插值而 parse/load 失败；job 2562 因 q11 immutable source hash mismatch 失败。均未形成有效 N=8 物理谱。当前 Julia help/docstring 文本将 shell 变量写为字面量（例如 <code>\$SLURM_CPUS_PER_TASK</code>），q11 输入改由固定只读快照和哈希门验证。 |
| r13 代码回归 | job 2564 的 Julia 主套件、robust 套件和 Python FakeSlurm 合约套件均为 <code>exit_zero</code>。它验证 r13 代码回归流程，不包含 N=8 物理求解，不能替代 r14 回归。 |
| r13 物理尝试 | jobs 2565（raw240）、2566（Atlas）、2567（q11）均在物理 solver 启动前因身份 gate 拒绝。实际 Slurm 名为 <code>bootstrapcluster</code>，旧 wrapper 却要求 <code>SLURM_CLUSTER_NAME=cluster-example</code>。没有 N=8 物理解或谱文件；这是环境身份配置错误，**不是 N=8 mismatch**。 |
| r14 冻结 | r14 只读快照位于 <code>/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-r14</code>。identity：deployment_id <code>n8-gemini-gpt-20260920-r14</code>，base commit <code>286e2ac906b51473782d7495175ee61068c9872f</code>，source manifest SHA-256 <code>791f6c1bd8cbc7c90f695a795cde29eaa0d1f7c45377196658c899632369ae14</code>，154 个 source files。重算清单与 manifest 完全 cmp、sha256sum check、read-only 与 symlink gate 均通过；r13 未修改。 |
| 最终静态审查与脚本语法 | 独立 Luna Max reviewer 对最终 patch 给出 **GO（无 P0/P1）**，未运行测试或作业。Windows 本机 Bash service 返回 <code>E_ACCESSDENIED</code>；随后在 cluster-example 的 frozen r14 上对 <code>cluster/code_regression.sbatch</code>、三个物理 wrapper 和 <code>deployment_identity.sh</code> 共五份脚本运行 <code>bash -n</code>，全部通过。 |
| r14 代码回归 | job 2569 使用 <code>normal</code> 分区、8 CPUs/16G/4h；Julia 主套件于 <code>2026-09-20T04:53:50Z</code>、robust Julia 于 <code>04:56:50Z</code>、Python FakeSlurm 于 <code>04:56:51Z</code> 均为 <code>exit_zero</code>，job 总状态于 <code>04:56:51Z</code> 为 <code>exit_zero</code>。<code>source_deploy.sha256</code> 与 <code>source_stage.sha256</code> 完全匹配。<code>node.txt</code> 记录 canonical 名 <code>cluster-example</code>、运行时/配置 Slurm 名 <code>bootstrapcluster</code>、8 CPUs/task。此代码回归未调用物理 N=8 runner。 |
| raw240 只读基线 | 原始 raw240 文件权限为 <code>-rw-r--r--</code>：SHA 正确但 owner 可写。原始档案保持不变；另建只读副本 <code>/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv</code>。副本逐字节一致，SHA-256 <code>2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838</code>；目录 555、文件 444，无 symlink/写权限位。raw240 作业使用该副本，输出放在只读基线目录外。 |
| r14 物理作业提交与退出 | 已提交 2573 raw240、2574 Atlas、2575 q11。首次 <code>squeue</code> 查询三者均为 <code>RUNNING</code>：2573 raw240 8 CPUs/64G 与 2574 Atlas 8 CPUs/128G 同在 <code>example-node-256-0</code>（合计 192G/256G）；2575 q11 8 CPUs/128G 在 <code>example-node-256-1</code>。三者随后均在约 49 秒内以 exit 1 结束；solver 未启动、没有谱输出。 |
| 物理失败诊断 | raw240 与 Atlas 在 <code>n8_legacy_regression.jl:113</code> 调用 <code>enumerate(lines, 3)</code>，Julia 1.11 报 <code>MethodError: no method matching enumerate(::Vector{String}, ::Int64)</code>。q11 exporter 在 <code>legacy_n8_q11_export.jl:525</code> 调用冻结源码 <code>dqcp_model_spec</code> 时报告 <code>method too new to be called from this world context</code>。代码扫描另发现 <code>experiments/n8_q11_global_regression.jl:160</code> 的 <code>enumerate(lines[2:end], 2)</code> 是 Julia 1.11 不支持的调用；r14 q11 执行在更早的 exporter world-age 错误处停止，因此日志没有触达此行。该潜在阻断已并入 q11 修复范围，尚待新部署重跑验证。 |
| 当前状态 | jobs 2573–2575 的身份/provenance、<code>bootstrapcluster</code>、输入哈希与只读检查、Slurm 调度均正常；实际 exit 1 属于源码/运行时兼容错误，不是集群身份、资源或物理谱 mismatch。q00/Atlas 的 Julia 1.11 enumerate 修复、q11 exporter 的 world-age 修复、q11 manifest parser 的 enumerate 修复均已写入本地工作树并完成静态审阅，但没有运行任何测试或集群作业。r14 保持冻结；修复后需建立新不可变版本并重跑远端代码回归。job 2469 不得干预。N=8 物理 solver 未启动、没有新谱；N=10 未提交、未运行。

## 4. 问题、证据与解决方案

| 问题 | 证据与影响 | 处理及剩余验证 |
|---|---|---|
| Slurm 集群名与 SSH 标签混淆 | 权威运维总册 <code>X:\research\集群处理\BootstrapCluster_集群配置与运维总册_2026-09-05.md</code> 第 8.2 节指定 <code>ClusterName=BootstrapCluster</code>；实时配置返回小写 <code>bootstrapcluster</code>。<code>cluster-example</code> 是 SSH/canonical 项目标签，不是 Slurm 环境值。旧 r13 wrappers 因将 canonical 标签当实际 Slurm 名，导致 2565–2567 在 solver 前退出。 | 当前 helper 和四个 wrappers 只接受大小写归一后的 <code>bootstrapcluster</code>；要求 Slurm 注入的 <code>SLURM_CLUSTER_NAME</code> 非空且与 <code>scontrol show config</code> 一致，不设置/覆盖该运行时变量；另设 <code>N8_CLUSTER_NAME=cluster-example</code> 与 <code>N8_SLURM_CONFIG_CLUSTER=bootstrapcluster</code>。q11 provenance/schema 同时保存 canonical 与实际名。r14 identity 已验证正常。 |
| q11 旧源码输入身份不稳定 | 历史 job 2562 因 immutable source hash mismatch 失败；直接使用可写旧项目路径不满足可重复基线条件。 | 使用已核验的 pre-Kimi 只读快照，检查固定源文件及清单哈希、只读性、无 symlink；r14 q11 gate 和本次输入检查均正常。 |
| 隔离代码回归 stage 缺文档 | <code>test_n8_q11_eight_sector_contract.jl</code> 从隔离 stage 读取 q00 与 code-regression 两份提交文档；初始 wrapper 只复制 q11 文档。 | 已在预检、stage copy、deploy/stage 两侧 hash manifest 中加入 q00、q11、code-regression 三份文档；job 2569 三阶段通过且哈希匹配。参见 [合约测试](../test/test_n8_q11_eight_sector_contract.jl) 和 [代码回归提交说明](cluster-code-regression-submit.md)。 |
| r12 Julia docstring 变量插值 | <code>$SLURM_CPUS_PER_TASK</code> 出现在 Julia 源码文档/用法文本时触发插值解析错误，属于源码加载失败。 | 当前 help/docstring 将 shell 变量转义为字面文本；r14 code regression 三阶段通过。但本次物理作业还暴露两类实际触发的 Julia 兼容错误，静态扫描另发现一项未触发的 q11 enumerate 问题；均须修复后以新部署复验。 |
| Bash 语法检查 | Windows Bash service 返回 <code>E_ACCESSDENIED</code>，本机无法执行 <code>bash -n</code>。 | 在 cluster-example frozen r14 上对三个物理 wrapper、code regression wrapper 和 identity helper 共五份脚本执行 <code>bash -n</code>，全部通过。 |
| raw240 原档 owner-writable | 原始文件 mode 为 <code>-rw-r--r--</code>，owner 可写；SHA 正确不能证明基线只读。 | 原档保持不变；另建副本 <code>/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv</code>。已逐字节比较，SHA-256 <code>2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838</code>，目录 555、文件 444、无 symlink/写权限位。job 2573 使用该副本；输出位于基线目录外。 |
| raw240/Atlas Julia 1.11 API 不兼容 | jobs 2573/2574 约 49 秒内 exit 1；<code>n8_legacy_regression.jl:113</code> 的 <code>enumerate(lines, 3)</code> 在 Julia 1.11 报 <code>MethodError: no method matching enumerate(::Vector{String}, ::Int64)</code>。solver 未启动，没有物理谱。 | 本地修复改用单参数 <code>enumerate(lines[2:end])</code>，以偏移量恢复 CSV 原始物理行号（空行仍计入行号）；对应静态契约已更新。尚未运行，须纳入新部署验证；r14 保持冻结。不得把启动错误称为物理 mismatch。 |
| q11 冻结源码 world-age 错误 | job 2575 约 49 秒内 exit 1；<code>legacy_n8_q11_export.jl:525</code> 调用冻结源的 <code>dqcp_model_spec</code> 报 <code>method too new to be called from this world context</code>。q11 solver 未启动，无谱输出。 | 本地 exporter 已把 include 后的整个后处理流程（校验、模型构造、八扇区求解与结果发布）移入 <code>run_loaded_export</code>，并在 <code>Base.include</code> 后经 <code>Base.invokelatest(run_loaded_export, ...)</code> 进入最新 world；private module 和 include 前源哈希检查保留。尚未运行；需在新部署上验证，r14 和 q11 只读基线保持不变。 |
| q11 runner 静态扫描发现潜在 enumerate 兼容问题 | <code>experiments/n8_q11_global_regression.jl:160</code> 使用 <code>enumerate(lines[2:end], 2)</code>，Julia 1.11 不支持该调用。该位置在 q11 exporter world-age 异常之后执行，因此 r14 实际日志没有触发或报告此错误。 | 本地修复按 <code>2:length(lines)</code> 遍历并保留 CSV 物理行号；对应静态契约已添加。这是静态扫描发现、r14 未触发的潜在阻断。尚未运行；新不可变版本需验证。 |
| 集群身份、输入与资源误判风险 | 三个 job 的身份/provenance 显示 cluster-example 与 <code>bootstrapcluster</code> 对应正确；输入 hash/read-only gate 和 normal 调度均正常。 | 将 exit 1 归为 Julia 源码/运行时兼容故障；它不构成集群身份/资源错误，也不是 N=8 物理 mismatch。当前三个作业无 solver 产物。

## 5. Kimi 介入前 N=6–10 旧结果审查状态

现有审查报告指出，N=6–8 的保存谱窗有较强的固定 N 数值收敛、正交性和历史谱匹配证据；N=9–10 缺少 L²/C² 残差遥测，证据较弱。这里的“收敛”不是 N→∞ 连续极限的物理收敛。N=6–8 的旧报告引用随附的 Julia v4 验证记录；当前本机没有远程旧 .jls 本征矢缓存，因此本轮没有从头独立重算这些残差。

| N | 旧谱覆盖 | 报告中的最大 H/L²/C² 残差 | 旧谱匹配证据 | 报告结论 |
|---:|---|---|---|---|
| 6 | 20 扇区 × 72 态 = 1,440 | <code>2.49e-8 / 2.98e-7 / 4.68e-8</code> | 240 条旧态匹配；E/L²/C² 最大差 <code>2.69e-12 / 2.20e-12 / 8.95e-13</code> | 强 |
| 7 | 20 × 72 = 1,440 | <code>2.02e-8 / 3.31e-7 / 5.62e-8</code> | 200 条；最大差 <code>1.84e-12 / 2.96e-12 / 1.15e-12</code> | 强 |
| 8 | 20 × 72 = 1,440 | <code>1.05e-8 / 3.18e-7 / 4.52e-8</code> | 240 条；最大差 <code>1.20e-12 / 1.24e-12 / 5.54e-13</code> | 强，适合作逐态回归基准 |
| 9 | 20 × 50 = 1,000 | H <code>1.2462e-7</code>；L²/C² 缺测 | 1,000 条同源 endpoint-closure reuse，不是独立重算 | 中等/有限 |
| 10 | 20 × 50 = 1,000 | H <code>2.2619e-7</code>；L²/C² 缺测 | 1,000 条同源复用；另有 <code>kk_status=not_computed_at_N10</code> | 中等偏弱 |

N=8 对照必须按物理量子数 tuple 与 multiplicity 匹配，不能按 global rank、sector ID 或 <code>state_index</code> 序号直接对应。旧表和 Atlas 的记录覆盖范围不同：旧 raw 表为 20 个零权重扇区各 12 行（240 行）；Atlas 为 20×72（1,440 态）；q11 exporter 从冻结旧源码重建 8 个全局 q=(1,1) 扇区的 320 个能级，并非从历史 8 扇区逐态 CSV 读取。旧 K/OPE 流水线的 6 项请求（2 个 q00 + 4 个选定 q11）不等于全部 20 个零权重扇区，也不覆盖全部 8 个 q11 扇区。完整范围与区分方式见收敛审查报告及 q00 提交说明（原路径 `n8-q00-cluster-example-submit.md`）、q11 提交说明（原路径 `n8-q11-cluster-example-submit.md`）。

## 6. 资源与 cluster-example 运行约束

当前提交说明的保守资源请求如下（不是实测峰值/耗时预测）：

| 门槛 | 分区 | CPU | 内存 | 时间 |
|---|---|---:|---:|---:|
| code regression | normal | 8 | 16G | 4 h |
| q00 raw240 | normal | 8 | 64G | 12 h |
| q00 Atlas | normal | 8 | 128G | 1 day |
| q11 两阶段导出与回归 | long | 8 | 128G | 2 days |

所有结果必须写到冻结部署和只读基线目录之外的可写路径；提交目录及输出路径使用可打印 ASCII，避免空格/特殊字符。Wrappers 检查 job ID、8 CPU allocation、输入身份、输出边界和必要文件，并将结果放在唯一 job 目录；物理门还记录输入/部署哈希与资源遥测。具体命令和输出契约见前述三份提交说明。

## 7. 已完成、未完成与下一步

### 已完成

- 确认目标项目分支、基线提交和 r13 不可变部署身份；r13 保持未修改。
- 建立并冻结只读 r14；154 个 source files 的 identity/hash、sha256sum、read-only 与 symlink gate 均通过。
- cluster-example frozen r14 上五份脚本 <code>bash -n</code> 全通过；Luna Max reviewer 对最终 patch 静态 GO（未运行测试或作业）。
- job 2569 的 Julia 主套件、robust 套件和 Python FakeSlurm 三阶段及 job 总状态均为 <code>exit_zero</code>；deploy/stage 哈希完全匹配。node.txt 记录 canonical cluster-example、Slurm 实际/配置名 bootstrapcluster、8 CPUs/task；没有物理 N=8 runner。
- 保留 owner-writable 的 raw240 原档并另建只读副本；副本哈希、逐字节内容、权限和 symlink gate 已验证。
- 提交 r14 物理作业 2573 raw240、2574 Atlas、2575 q11，并确认三者在 solver 前以 exit 1 结束、无谱输出。
- 已识别两项实际触发错误（raw240/Atlas enumerate、q11 world-age）及一项 q11 静态扫描发现的潜在 enumerate 问题；修复已写入本地未提交工作树并经静态审阅；未运行测试、未部署、未提交新集群作业。

### 未完成

- q00/q11 三处源代码修复尚未测试或在 cluster-example 验证；修复所在工作树仍有大量未提交变更。r14 仍冻结，不修改 r14。
- 尚未从当前工作树建立新不可变部署；需先独立审阅修复与部署清单，再生成新的只读版本（建议 r15），并重新完成远端脚本语法检查和 code regression。
- raw240、Atlas、q11 三个物理门需要在修复部署上重新提交；本次 jobs 没有启动 solver，不能作为物理谱结果。
- N=8 新旧逐 sector 对照未开始，N=8 物理门未通过；N=10 未提交、未运行。

### 下一步顺序

1. 检查当前分支、HEAD 与未提交 diff；独立复核 q00 parser、q11 exporter latest-world 边界、q11 manifest parser 及契约测试。不要把静态断言当作运行时验证。保持 r14 与 pre-Kimi 输入快照不变。
2. 审阅通过后，从完整修复工作树建立新的只读部署（建议 r15）并复核 source manifest；在 cluster-example 对脚本运行 <code>bash -n</code>，再跑 code regression，要求 Julia 主套件、robust Julia、Python FakeSlurm 三阶段全部 <code>exit_zero</code>，且 deploy/stage 哈希完全匹配。
3. 刷新 cluster-example 资源状态；不得取消或干预 job 2469，也不得对忙节点 <code>example-node-384-0</code> 增加请求。
4. 在新部署上重新提交 raw240、Atlas、q11；raw240 使用只读副本 <code>/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv</code>，输出放在只读基线和冻结部署之外。
5. 确认身份、输入 hash 和 solver 启动后，检查完整 sector/branch、窗口、残差、multiplicity、状态和资源遥测；若未启动则按流程错误记录，不称作物理 mismatch。
6. 只有 N=8 所有必需物理门产生结果且与旧谱一致后才进入 N=10；任何必需扇区不一致或证据不足都要先定位和报告。

## 8. 明确的通过与失败定义

**代码/部署门**：r14 identity 与 154-file 来源清单可复核且只读；五份脚本在 cluster-example <code>bash -n</code> 通过；job 2569 的 Julia 主套件、robust 套件、Python FakeSlurm 全部 <code>exit_zero</code>，job 总退出码为 0，deploy/stage 哈希逐项一致。该门已通过，但物理作业发现两项实际触发且回归套件未覆盖的 Julia 兼容错误；代码扫描另发现一项当时未触发的 q11 enumerate 潜在问题。修复部署仍须重新通过代码门。

**当前 r14 物理门**：2573 raw240、2574 Atlas、2575 q11 均 exit 1，solver 未启动、无谱输出。身份、provenance、输入哈希/只读检查和 Slurm 调度正常；失败归类为源码/运行时兼容问题，不能称为物理 mismatch。N=8 物理谱未通过；N=10 未提交、未运行。

**raw240 输入基线**：后续 raw240 runner 使用只读副本 <code>/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv</code>；SHA-256 <code>2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838</code>，与原档逐字节一致，目录 555、文件 444，无 symlink/写权限位。原 owner-writable 文件保持为档案，不作为物理输入。

**N=8 物理比较通过**：raw240、Atlas、q11 三个独立门全部覆盖各自文档规定的 sector、branch、谱窗和 multiplicity；新解最大 H/L²/C² 残差均不高于 <code>5e-7</code>，Gram 缺陷不高于 <code>1e-8</code>；与旧谱按物理 tuple/multiplicity 匹配后，要求的 E/L²/C² 绝对差不高于 <code>1e-8</code>，窗口/简并簇证据充分。K/OPE、J/stress holdout 和跨基底本征子空间验证仍需分别标注，不能被以上谱 runner 自动代替。仅当 N=8 全部所需物理门通过后才可进入 N=10。

**失败或未决**：任何 required sector/branch 缺失、solver 未启动、manifest/hash 不一致、身份 gate 失败、窗口未闭合、残差/正交性超限、物理 tuple 或 multiplicity 不一致，都不得标为 N=8 通过。身份、部署、工具访问或 Julia 兼容错误属于流程/执行失败；只有 solver 真实运行并产生可核对的物理结果后，谱差异才能归类为物理 mismatch。

## 9. 证据边界

r14 manifest/read-only/symlink 与五份脚本远端 <code>bash -n</code> 均通过；job 2569 三阶段与 job 总状态 exit_zero、deploy/stage 哈希匹配。r14 物理 jobs 2573–2575 均 exit 1，约 49 秒内失败，没有 solver 启动或 N=8 谱输出。raw240/Atlas 的 enumerate 错误与 q11 world-age 错误由作业实际日志确认；q11 runner 的第二个 enumerate 问题来自静态扫描，r14 执行未触发。三类修复已写入本地未提交源代码并完成静态审阅，但尚未测试、部署或在集群验证。r14 保持冻结；后续应由接手模型审阅后创建新的不可变版本并重新跑代码门。job 2469 不得干预，Slurm accounting storage disabled、<code>sacct</code> 不可用。当前 N=8 物理门未通过，N=10 未运行。旧 N=6–10 结论仍以[现有收敛审查报告](LEGACY_SO5DQCP_CONVERGENCE_AUDIT_N6_N10_20260920.md)为依据，其 telemetry 和本机无法重载远端本征矢的限制保持不变。
## 10. 交接给接手模型

### 当前交接边界

用户要求先冻结当前工作并交由其他模型处理。本记录之后，当前模型停止实施；接手模型应先审阅本文和下列相关说明，再决定下一步。此前本轮子智能体按 **gpt-5.6-luna / max** 配置；用户现在决定将后续工作转交其他模型，后续模型应遵循用户最新指定。考虑到本轮出现多项启动阶段兼容错误，建议由独立且更强的模型重新审阅源码修复、提交脚本和验收门槛。任何新 Slurm 作业提交前，仍须由主模型或独立子智能体审核提交脚本与资源。cluster-example 是 SSH/canonical 标签，Slurm 实际集群名是 <code>bootstrapcluster</code>。

### 最新本地改动（尚未验证）

- <code>experiments/n8_legacy_regression.jl</code>：q00/raw240/Atlas CSV parser 改用 Julia 1.11 支持的单参数 <code>enumerate</code>，并恢复物理行号。
- <code>experiments/legacy_n8_q11_export.jl</code>：把动态 include 后的完整 q11 后处理调用链放入 <code>run_loaded_export</code>，用 <code>Base.invokelatest</code> 跨越 world-age 边界；源哈希校验仍在 include 前，冻结源码仍置于私有模块。
- <code>experiments/n8_q11_global_regression.jl</code>：修复 manifest parser 的两参数 enumerate，按原始行号遍历。
- <code>test/test_n8_q11_eight_sector_contract.jl</code>：新增上述修复的静态契约检查。

这些改动在共享工作树中，未提交。**没有在本机或 cluster-example 运行这些新修复；没有生成 r15；没有提交新物理计算。** r14 仍是失败前的只读快照，禁止在原路径修改或覆盖。

### 建议执行顺序与硬门槛

1. 检查 Git 分支、HEAD、全部未提交改动及此文档中的路径/hash；注意当前工作树不只有 q00/q11 补丁，还含既有重构代码，不能只部署几个局部文件而漏掉依赖。
2. 独立审阅 parser 行号语义、world-age 调用链覆盖范围、q11 输入哈希/私有模块边界、测试契约以及四份物理 wrapper。不得把静态契约通过当作物理程序通过。
3. 依据已核验的提交说明，刷新 cluster-example 节点状态并审阅 CPU、内存、分区、时限及唯一输出目录。job 2469 在 <code>example-node-384-0</code> 上运行中，明确不得取消或干预，也不要将新工作压到该节点。
4. 新建与 r14 完全分离的只读部署和 manifest（建议 id <code>n8-gemini-gpt-20260920-r15</code>，不得复用 r14/r13 身份）；传输后重算哈希并核对无 symlink 与只读权限。远端先做 shell 语法检查和 code regression，三阶段均成功且 staged/deployed 哈希相符才放行物理计算。
5. raw240、Atlas、q11 使用新唯一输出根分别运行；raw240 只用本文记录的只读副本。确认每个 runner 真正进入 solver 并输出预期完整扇区/分支之后，才评价数值结果。启动失败属于流程失败，不是物理谱不一致。
6. 按物理量子数 tuple、multiplicity、谱窗/简并簇和残差逐 sector 对照 Kimi 介入前结果；不得按 global rank 或行号错配。只有本文第 8 节全部 N=8 条件通过，才可提交 N=10；否则记录具体扇区、运行日志与差异原因并暂停 N=10。

### 接手时首先阅读

- N=8 q00 cluster-example 提交与验收说明（原路径 `n8-q00-cluster-example-submit.md`）
- N=8 q11 cluster-example 提交与验收说明（原路径 `n8-q11-cluster-example-submit.md`）
- [代码回归提交说明](cluster-code-regression-submit.md)
- [Kimi 介入前 N=6–10 收敛审查](LEGACY_SO5DQCP_CONVERGENCE_AUDIT_N6_N10_20260920.md)
- 集群资源和配置依据：<code>X:\research\集群处理\BootstrapCluster_集群配置与运维总册_2026-09-05.md</code>，尤其 §8.2。

# 联合选择耦合、保留空间和扫数

[试验计划](../../../../../main/v0.4.0/scripts/fastg/PLAN.md)将物理量与计算预算分开。搜索有三个不同的决定。每两个单向扫重新测量物理 H 判断是否在当前 M 补扫。到当前档的预算后，把仍不稳的通道交给更大的 M。由真空、J、T 实测值计算 F 及其斜率，决定换到哪个 g。S 不参与选择。当前 M 的候选序列、最高档和双根保留空间仍手动指定。

## 从现有组件启动

工作目录是 research-cluster 上的 `/work/example/dqcp_dmrg/v0.4.0/fastg-02`，与主求解隔离。第一份部署 fastg-01 受 Windows 归档换行影响，在 bash 解析检查时停下，未提交作业。fastg-02 改用 `git -c core.autocrlf=false archive`，核对传输散列、bash 语法、已有求解器与新脚本的文件清单后再启动。

- [move.py](move.py) 复用 [paired.sweep 和 measure](../../../../../main/v0.3.0/fsdmrg/paired.py)、[双根整扫](../../../../../main/v0.4.0/spin_dmrg/sweep.py)、[固定态测量](../../../../../main/v0.4.0/scripts/coupling_n6/observe.py)及两套既有检查点。双根实际沿用主定标的 a11 快照，见 inputs.sha256。首次 J/T 在左端重新初始化。跨点先按旧身份校验，使用拷贝恢复波函数。用新模型复测未更新的态，检查 H 的线性关系、配对项期望和角动量标签。新目录从零计数，独立保存输入身份、父代散列、相邻两扫记录与全部波函数代次。
- [policy.py](policy.py) 使用 [match.summary](../../../../../main/v0.4.0/scripts/calibration/match.py) 的归一化和[变分交叉检查](../../../../../main/v0.4.0/scripts/physics_jt/support.py)。初始能量、斜率、下一步、采用的 g 都有独立字段。forecast 只作局部试探，正式比较取程序实际求解的 point.g。每个 J/T 档在第 2 和 4 扫后比较物理能量，必要时加至 6 扫。不能以 2 扫时的最低辅助本征值取代独立测量。真空/S 热启动每次做两扫，不以它的单次结果声称双根已达到严格收敛。
- [fast.sbatch](../../../../../main/v0.4.0/scripts/fastg/fast.sbatch) 依次接收 N、阶段和角色。阶段 a 仅发 current、stress，再发 report。若 next_g 有值，在阶段 b 的新目录并行发三个角色，再发 report。若 b 没通过，再做 c。报告由程序按预先写定的阈值决定，不读取 ED。每个角色的物理核数与初始配置相符。N=6 先运行 [check6.sbatch](../../../../../main/v0.4.0/scripts/fastg/check6.sbatch) 和[占据基底对照](../../../../../main/v0.4.0/scripts/fastg/check6.py)，通过后锁定 small.sha256，才允许展开 N=10。
- N=10 的交叉验证从独立目录运行主流程的 [reference.jl](../../../../../main/v0.4.0/scripts/calibration/reference.jl)，不向生产求解器传递参考值。短程筛选采用直接期望和目标标签，未重复昂贵的每态全空间作用核验。原有的四态独立冷启动和完整核验另行记录。

## 离线复核

在包含两个试验分支数据的 v0.4.0 工作树中执行。account.py 也可以单独传入主定标 results_cluster 路径，方便在分开的工作树复核。第三个参数指定新的输出目录。

```powershell
python -B tests/test_fastg.py
python -B scripts/fastg/account.py results_cluster/fastg results_cluster replay_fastg
python -B scripts/fastg/extensions.py results_cluster/fastg results_cluster replay_fastg
python -B scripts/fastg/overview.py replay_fastg results_cluster replay_fastg/figures
```

[资源与误差汇总](../../../../../main/v0.4.0/scripts/fastg/account.py) 检查原始文件、阶段身份和换点记录。单列复用的起始双根、追加的作业以及合并后的核时。合并时按原始时间计算运行区间并集。两批之间的空档不应算成连续作业的等待时间。若把锚点的三路同时启动，每阶段取三路中最长的观测时间再加判定作业，只能得到理想并发估计。比较机器、扫数、额外核验和迭代误差时分别列明口径。

[对照图](../../../../../main/v0.4.0/scripts/fastg/overview.py)读取前两步生成的 n10_summary.json、extensions.json 和主定标归档。图中短程计入初始真空/S，ED 采用包含两个区间端点对照的独立定标任务，完整路径包含定标及独立复算，另行列出扩大真空/S 键维的对照任务。

## 单独验证键维和换点

- [键维选择](../../../../../main/v0.4.0/scripts/fastg/CAPS.md)的运行入口为 [caps.py](../../../../../main/v0.4.0/scripts/fastg/caps.py)，在 fastg-caps-01 中使用 [caps.sbatch](../../../../../main/v0.4.0/scripts/fastg/caps.sbatch) 以 current、stress 分别运行。两者完成后再传入 score。该实验只用 N=6 的父代检查点。物理能量稳态仍需配合局部丢弃权重和量子数判断。仅凭末扫能量变化会把 M=256 的结果误判为通过。
- [固定保留空间再移一步](../../../../../main/v0.4.0/scripts/fastg/STEP.md)使用 [step.py](step.py) 和 [step.sbatch](../../../../../main/v0.4.0/scripts/fastg/step.sbatch)。在 fastg-step-01 中传入 N 与角色，三个角色 current、stress、pair 并行。运行前检查父代输入摘要及 B 点记录。三个角色都完成后运行 score。先完成 N=6 的同点占据基底对照，由 n6ok.sha256 锁定结果后再运行 N=10。终点预先由 B 的切线指定，独立实验不修改 B 原先的筛选结果。该实验用跨点固定态预测的差值作为新观测量。单独一个往返不产生同档相邻往返的稳定证据。
- [离线检查](../../../../../main/v0.4.0/scripts/fastg/extensions.py)复核小尺寸每次升档决定、保持同档的每通道两扫和全部原始计时。三阶段成本包含从前一批次复用的真空/S 和 A、B。N=6 的新 C 与历史 C 为两个独立的计时对照，合计时只加新 C。N=10 的同点 ED 单独计时。

## 版本与调用环境

脚本沿用 v0.3.0 的 fsdmrg、v0.4.0 的 spin_dmrg 及原批量环境库。计算节点运行环境与 [主定标](../../../../../main/v0.4.0/scripts/calibration/README.md) 相同。入口文件按各批的 inputs.sha256 放置在作业提交目录根部，底层实现分别保存在 a11 和 batch。每项新实验使用独立目录，父代检查点只读。J、T 每次两扫后测量的记录在角色目录的 result.json 中。占据基底 ED、Tcc 对照和离线诊断不向选点逻辑提供任何输入。

| 批次 | 源码提交 | 附加条件 |
|---|---|---|
| fastg-02 | 4dccd52 | N=6 在 67a555c 追加占据基底核验。N=10 复用校验过的同版求解入口 |
| fastg-caps-01 | 084e2ef | 旧态按其原始身份检查，无默认选档改动 |
| fastg-step-01 | 907fb0e | 两侧采用 B 的输入摘要，读档后重新计算新模型的期望 |

以上编号用于定位源码。分批运行的准确文件集合以原始摘要为准，不能用后续文档提交的编号替代。

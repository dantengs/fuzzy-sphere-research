# 从公开高档父态做 J、T 单站点换点试验

[预案](../../../../../main/v0.4.0/scripts/jt_onesite/PLAN.md)在 `73ec569` 提交，计算入口为独立 AB 单根脚本。没有更改生产求解器。先查 [v0.3.0 组件](../../../../../main/v0.3.0/docs/components/README.md)、[v0.4.0 组件](../../docs/components/README.md)和 [v0.2.0 单站点记录](../../../../../main/v0.2.0/docs/v020_build_record_zh.md)。本实验不求 S 态，不使用 `proj_mpss`。物理数据与资源见[作业记录](../../../../../main/v0.4.0/results_cluster/jt_onesite/README.md)。

## 两种调度

命名中的两个数字分别表示第一轮和严格复核轮的局部站点数。每轮都做两个方向相反的扫描。22 全用双站点，12 先单站点再双站点。两组都从既有完整 AB 检查点换到同一 g、相同名义键维 M，按同一随机流做零噪声更新。第一轮保持父态 Davidson 阈值，严格轮统一为 10⁻¹⁸。从未用单站点的局部截断损失判断收敛。

- [policy.py](policy.py) 根据原始收据复原[六组父态索引](../../../../../main/v0.4.0/scripts/jt_onesite/parents.json)。J 在 N=6、10 使用开放的 current 检查点，N=8 使用旧 J 试验中 AB 作业 44637，物理读数另取同态核验 44667。N=8 元数据逐字节来自 `0ad3f50:v0.4.0/results_cluster/spin5_j/runs/` 并对照集群副本。N=6 补入开放的第 3 代清单与完成标记。三个 T 都复用既有 [T 热启动父代](../../../../../main/v0.4.0/scripts/spin5_t_warm/parents.json)。N=10 的 J 原检查点没有直接存 P，首轮从新点测得的 ⟨P⟩ 把能量反推回原耦合，核对旧 H、L²、C₂。归档复核另匹配同一代独立斜率（原附件 response-10-1.json）的清单、作业号和原始实测值。其余五个父态在求解进程内也核对旧斜率。
- [step.py](step.py) 的首轮、严格轮和最终独立测量在三个进程中顺序运行。复用 [checkpoint.restore/save](../../../../../main/v0.3.0/fsdmrg/checkpoint.py)、[paired.sweep](../../../../../main/v0.3.0/fsdmrg/paired.py) 的 KeepOne 截断、[原 AB 测量](../../../../../main/v0.4.0/scripts/spin5_t_warm/warm.py) 和 [J/T QR](../../../../../main/v0.4.0/scripts/spin5_t/overlay/spin_dmrg/jt_verify.py)。每次从头装配算符和环境。单站点仅用 `adjust_mps(dot=1)` 切换局部空间。发布前再用 `dot=2` 转回双站点形式。提交的是每轮回到原边界的矩阵乘积态，物理量取规范化期望值，避开截断前的局部能量。
- pyblock2 0.5.4 中从右边界的 `L…LC` 把双站点切成单站点时，`adjust_mps` 会把中心从倒数第二站移到末站，也可能返回 `forward=True`。原 [paired.sweep](../../../../../main/v0.3.0/fsdmrg/paired.py) 实际以 `ket.center == 0` 决定方向。首版 `9088fe0` 将方向提示和扇区覆盖合在同一断言中，44786 的 N=8 J 因此在第一次扫描前停止。修正版本 `691c35e` 分开核对完整扇区支撑、实际中心、逐站更新和扫描方向，保留原提示供审计。N=6 起重新跑，两版收据均保留。
- 支撑按同一个正交侧的切口、粒子数、两种双自旋和双磁量子数计数。切口从 2 到 2N−2，排除与端部双站点中心相交的两个边界切口。右侧支撑保留右侧量子数，尤其不能用单态补数公式处理 J。重数变化不等于新增或移除标签。切口只能反映载入或发布时的支撑，不能保证所有物理上需要的方向均已采到。

## 离线复核

在仓库根运行。第一组命令只用标准库和 Git，核对归档提交、完整性、作业终态、同一物理核、检查点身份、每次局部更新以及物理门槛。第二组附加 `--match` 时需要 NumPy、SciPy，复用[原定标关系](../../../../../main/v0.4.0/scripts/calibration/match.py)交叉核对 F 与 ΔS。不会执行 DMRG、ED 或读取集群上的波函数。写表选项仅新建缺失报表或按字节核对现有报表。

~~~powershell
$entry = "v0.4.0/scripts/jt_onesite"
python -B "$entry/policy.py"
python -B "$entry/trial.py" --repo --tables
python -B -m unittest discover -s $entry -q
python -B "$entry/jt_response.py" --match --write
~~~

[trial.py](trial.py) 分别汇总第一次往返、独立严格往返和全量核验，逐项统计实际资源和扇区差异。正式比较是三进程墙钟之和及进程最大常驻集。打印的局部 Tdav 和 T 仅精确到 0.01 秒，中心时长取支撑完全落在编号 N−3 至 N+2 的六个 AB 站点中的更新。[jt_response.py](../../../../../main/v0.4.0/scripts/jt_onesite/jt_response.py) 给出两种调度回验前后对匹配量的贡献，并列一个多点筛选模型。该模型假设每个点代价相同，只给选中的一点做严格回验和完整 QR。它不能替代多点实际试验，也没有包含真空、S 或最终冷启动。

## 集群复现

[dispatch.py](dispatch.py) 与 [run.sbatch](run.sbatch) 在独立路径打包 Git 中的 65 项输入，复用既有 [T 快照](../../../../../main/v0.4.0/scripts/spin5_t/stage.py) 及原生库清单。使用同一集群虚拟环境、block2 0.5.4 和原始检查点。缺少父代、分片摘要不符、资源余量不足或身份变化时停止，不自动冷启动。节点仅用 `example-node-384-2`，单任务 16 个物理核，设置 `--hint=nomultithread`，验证物理核绑定，BLAS 单线程。N=6、8、10 依次申请 12、20、48 GiB。两条通道及两种调度始终顺序执行。示例只预演打包，不提交。

~~~powershell
$sha = git rev-parse 691c35e
$tag = "trial6-" + $sha.Substring(0,12)
python -B "$entry/dispatch.py" $tag --N 6 --sha $sha
~~~

实际复跑另用独立目录和新标签。确认计算授权及余量后在打包命令追加 `--submit`，取得真实作业编号 `$job` 后立即执行 `python -B "$entry/dispatch.py" $tag --fetch $job` 留存 Slurm 终态。调度器不自动推进下一级。先对本次单独收据运行 `python -B "$entry/trial.py" --repo $receipt`，核对物理结果、方向、支撑和峰值后再升档。原归档不混入新作业。

## 独立的首轮容差和扇区试验

未指定参数仍使用原 22 与 12 试验。开发分组 `--group both` 对照 22a、22r、22k，`--group s1` 只对照 22a 和 22r，`--group s2` 只对照 22a 和 22k。22k 已在 N=8 否决，保留作研究记录。程序还会核对底层实际截断标记。**未改变生产的首轮容差、截断或末轮验证。**

在完整仓库根目录离线复核现有 [报告](../../../../../main/v0.4.0/results_cluster/jt_warm_policy/README.md)。

```powershell
$p = "v0.4.0/scripts/jt_onesite"
python -B -m unittest discover -s $p -q
python -I -S -B "$p/warm_report.py"
python -B "$p/trial.py" --repo v0.4.0/results_cluster/jt_warm_policy/w10a-44877.tar.gz
```

单作业命令在物理、扇区或峰值越界时退出非零。三尺寸报告则会保留预定的失败分支并核对没有继续扩大。只有符合门槛才将 material 标为真。

# 有限尺寸四态定标的复核入口

适用于 2026-12-23 的公开计算。模型、标度单位和通道约定见[定标设计](../../docs/N10耦合定标方案.md)。执行日程见[提交前的计划](PLAN.md)。原始工作目录保留在 research-cluster 的 `/work/example/dqcp_dmrg/v0.4.0` 下，波函数留在原处，归档只含观测值、日志、计时、输入清单和检查点摘要。

## 从归档复核

从 `dqcp_dmrg/v0.4.0` 目录调用。输出目录应当新建。计算表格时无需重建波函数。Python 环境要有 NumPy、SciPy，出图另需 Matplotlib 和中文字体。脚本会检查归档文件散列和作业号，拒绝缺失终态的统计。不要在原始输入子目录添加文件。

```powershell
python -B tests/test_calibration.py
$n6 = 'results_cluster/calibration_n6'
$n10 = 'results_cluster/calibration_n10'
python -B scripts/calibration/resources.py replay6 "$n6/raw"
python -B scripts/calibration/resources.py replay10 "$n10/dmrg" "$n10/reference" "$n10/qa6"
foreach ($n in @(6,10)) {
    $d = "results_cluster/calibration_n$n"
    python -B scripts/calibration/budget.py $d "replay$n"
    python -B scripts/calibration/scans.py $d "replay$n"
    python -B scripts/calibration/figures.py $d --out "replay$n/figures"
}
```

- [resources.py](resources.py) 按每个 Slurm 作业的提交、开始与结束时间统计。按进程的启动与退出时间合并驻留内存样本。采样在下一次刷新或进程退出前保持原值。两种 Linux 读数可能存在小差异。单进程峰值取子进程结束时的 ru_maxrss 与采样期间 VmHWM 的较大值，逐阶段保留两列原始读数。并发峰值另给同时存活进程各自峰值的合计，作为记录范围内的保守估计。机器上的文件缓存及其他作业不计入。
- [scans.py](scans.py) 沿用 [profile_scan.py](../../../v0.3.0/fsdmrg/profile_scan.py) 的计时字段，适配 Slurm 标准输出与每档记录。核对每扫是否完整经过全部相邻键。档间环境初始化也会打印 Tread 和 Twrite，只统计扫内定时。局部求解器的能量序列可能含选态惩罚，表中 measured_H 是每档结束重新测得的物理能量。不同计时器有包含关系，不把所有计时器相加。
- [budget.py](budget.py) 复核输入、重新计算插值根，之后才加载参考值。定义能量误差为 DMRG 减同点 ED。用 DMRG 的守恒流能隙作分母，标量差的三个分子贡献是两倍的 S 误差、负的 ED 标量维数乘 J 误差，以及 ED 标量维数减 2 后乘真空误差。该比值分解不作一阶截断。定标根的误差分析先只替换端点斜率，再替换端点能量，最后比较 ED 插值与 ED 直接复算点。分配顺序会影响各分量，和保持不变。

## 计算节点的执行顺序

1. **准备固定版本。** N=10 主目录为 `calibration-n10-01`。运行入口来自提交 6e4b2bf 的本目录、[J/T 求解器](../n10_jt/run.py)、[固定态响应](../coupling_n6/observe.py)。使用 `git -c core.autocrlf=false archive` 生成 Linux 包，按独立工作目录展开。复用已验证的 `p0-dev/a11` 中的 v0.3.0、v0.4.0 包与 `perf04-01/v4` 的批量环境、独立核验本地库。原生库、数值配置和脚本须与 inputs.sha256 一致。分析入口单独由 analysis.sha256 校验。每个目录使用新的输出名。不要把已有数据目录当成新的求解目录。
2. **预检和端点。** [cases.py](cases.py) 分别生成 pilot、lo、hi 的配置。pilot 对应 N=6、g=0.957361 的部署预检，单独的 N=6 定标请看下文。每点有 pair、current、stress 三条 [job.sbatch](job.sbatch) 路径。先通过三项预检，再跑两端。每个作业依次冷启动、独立进程核验、读取指定档位的检查点。双根由 [pair.py](pair.py) 求解，J 和 T 分别由单根程序求解。[measure.py](measure.py) 从保存的态复测 H 和对 g 的斜率。N=10 真空/S 为第 4、6 扫，J 和 T 为第 3、4、5 代。
3. **锁定候选。** [analysis.sbatch](analysis.sbatch) 参数依次为 N 和操作名。对三路分别运行 `overlap ROLE ends`，确认 [overlap.py](overlap.py) 没有发现根交换。用 `predict` 执行 [match.py](match.py)，检查异号、曲线单调性、区间内根数、与独立求根的一致性及跨档漂移。成功后按 `sha256sum proposal.json > root.sha256` 锁定结果。只用真空、J、T 匹配，S 留作预测。
4. **独立确认。** 先核对锁定摘要，再由 cases.py 生成 confirm 与 wider。前三路都换初态重新求解。wider 使用与 confirm 相同的新种子，仅改变双根保留上限。完成后运行 `overlap ROLE all` 三次与 `confirm` 一次。主表不择优切换到加宽解。
5. **参考体系。** 独立目录 `calibration-ed10-01` 使用 [ed.sbatch](ed.sbatch) 和 [reference.jl](reference.jl)。基于已有 Tcc v0.2.7 的角动量分块和低能窗口，保留第二个标量单态，检查标签和残差。先做 N=6 pilot，再由 `10 tune` 自行复算 ED 区间、ED 候选和两个 DMRG 端点。另用 `10 same G` 在导出的同一 Float64 耦合复算。最后用 `compare SAME_TOML TUNE_TOML HISTORICAL_CSV` 调用 [compare.py](compare.py)。ED 与 DMRG 分开执行，设计时已知公开的耦合量级。
6. **保留凭据。** 每条命令行、节点和分配信息见各目录的 submissions 及 logs 下的 start、final 文件。[timed.py](timed.py) 记录每个子进程的真实参数、退出码、物理核数、CPU 时间、最高 RSS 和时间序列。Slurm 作业离开队列后应及时保存终态，不能把作业从队列消失当作成功。

N=6 独立定标目录为 `calibration-n6-01`。用 [small.sh](small.sh) 分别创建 lo、hi 与 confirm。两端的同一通道串行，限制同时使用的核数。独立小尺寸对照由 [ed6.py](ed6.py) 完成。N=10 分析入口更新后，另用 `calibration-qa6-01` 对已存的 N=6 波函数做回归核验，后者资源单列。

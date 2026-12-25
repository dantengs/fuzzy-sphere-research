# 小规模试验的复算路径

从 dqcp_dmrg 目录按下列结构取代码。每次在独立空目录解包，另建 logs。每个实验的原始版本在 results_cluster/physics_jt/实验名/revision.txt，源散列在同目录的 inputs.sha256。Git 归档时关闭 Windows 的自动换行转换以保持 LF。若只重建指定版本，应以对应 inputs.sha256 的路径列表为准，避免用当前文件覆盖历史脚本。

```sh
git -c core.autocrlf=false archive --format=tar --output=/path/to/new/code.tar REVISION \
    v0.3.0/fsdmrg v0.3.0/configs/blind_N6.json \
    v0.4.0/scripts/n10_jt/run.py v0.4.0/scripts/small_convergence/sample.py \
    v0.4.0/scripts/physics_jt
```

- 仅对计数 rank 和按秩上限调整日程的 cap 试验额外导出 v0.3.0/tests/multiplet_bounds.py。仅 N=10 截断检查再导出 v0.3.0/configs/blind_N10.json。此处只取数值日程。
- 只有独立审核与投影测试另导出 v0.4.0/results_cluster/small_convergence/reference.csv，独立审核 N=10 还要 v0.4.0/results_cluster/n10_jt/levels.csv。所有 ED 对照数据只用于核验。旧试验的归档不在脚本目录中。
- 进入集群工作目录，核对对应版本输入清单。新实验在解包后可用 `find v0.3.0 v0.4.0 -type f -print0 | sort -z | xargs -0 sha256sum > inputs.sha256` 生成清单。使用与原作业一致的 block2 0.5.4、Python 3.9.25、SciPy 1.13.1、NumPy 2.0.2。每个冷启动使用全新输出目录。每个作业只调度单个进程，同作业内各路径顺序执行。
- 初次实测选择 epyc7j13-256-1，M 为多重态数。使用 1、2、4、8 物理核时，Slurm 分别计费 2、4、8、16 个逻辑处理器。使用 `--hint=nomultithread`，每个 MKL 调用单线程。核验使用求解完成后启动的新进程。运行前核实节点、环境、可用内存与输出位置。主目录中的原结果禁止覆盖。

### 每类命令

以下是独立作业的运行方式，作业之间的先后关系和精度要求在 [PLAN](PLAN.md)、[SWEEPS](SWEEPS.md)、[TRANSFER](TRANSFER.md)、[RANK](RANK.md)、[ANGULAR](ANGULAR.md) 与 [MOMENTS](MOMENTS.md) 中。不要一次性提交未验证的大尺寸。用 `base=v0.4.0/scripts/physics_jt` 设定解包路径。

| 实验 | 计算节点命令 |
|---|---|
| 占据数基底选态 | `sbatch -c1 --mem=6G "$base/job.sbatch"` |
| N=6 单对照，按序给出同批所有路径 | `sbatch -c2 --mem=6G "$base/job.sbatch" matched-0-T-base matched-0-T-soft` |
| N=6 升档试验 | `sbatch -c2 --mem=6G "$base/job.sbatch" matched-0-J-base matched-0-J-short matched-0-T-base matched-0-T-soft matched-0-T-short matched-0-T-both` |
| N=7 升档试验 | 同上，matched 改为 N7，`-c4 --mem=10G`。两次反序实验均把序号 0 改为 1 后逆序排列 |
| 计数与按秩升档 | `sbatch "$base/rank.sbatch"`，通过后可 `sbatch -c4 --mem=10G "$base/job.sbatch" cap7-0-J-short cap7-0-T-both` |
| N=6 轨道惩罚对照 | `sbatch -c2 --mem=6G "$base/job.sbatch" matched-0-J-short matched-0-J-angular matched-0-T-both matched-0-T-angular` |
| N=7 轨道惩罚对照 | 同上，matched 改为 cap7，`-c4 --mem=10G`。需要额外导出 rank 使用的计数组件。两组反序都同时变更种子与顺序 |
| N=8 迁移 | `sbatch -c8 --mem=16G "$base/job.sbatch" N8-0-T-short N8-0-T-both` |
| N=10 单档截断诊断 | `sbatch -c8 --mem=16G "$base/job.sbatch" N10-0-T-soft N10-0-T-base` |
| 已有 N=6 升档样本的投影与中心移动检查 | `sbatch "$base/project.sbatch"` 或 `sbatch "$base/project.sbatch" center`，需要相邻 sweeps01 下的核对清单和完整检查点 |
| 事后评分 | `sbatch "$base/audit.sbatch" cold01 sweeps01` 等，可在末尾按需给出其余样本目录名，需要相邻 floor03 下的 N=6 第 2 个耦合检验记录 |

命令中的输出会写到当前集群工作目录，自动生成固定名字的文件时禁止重用目录。用脚本运行结果中的输入与原始日志核对实际版本。每次提交在 logs 下保留 scontrol 的开始和完成记录，作业状态保留期有限，应在作业结束后立即取得。扩展到另一尺寸前先检查退出状态、日志中 PHYSICS_DONE 或审核成功标记、核验条件以及事后 ED 对照。原始检查点在集群对应的 checkpoints 子目录，归档仅包括重建实验所需的源版本、参数、清单、日志和结果。

### 独立复核

从 v0.4.0 目录运行 `python -B scripts/physics_jt/check_archive.py`。它只读取本地原始记录、源版本和 Git 对象，不做科学计算。每个子目录使用 receipts.sha256 逐文件核对，输入清单则通过精确提交的 git archive 在内存中复原并检查。floor01 按最初的 CRLF 归档方式重现，它因脚本的换行格式没有通过 sbatch，后续均用 LF。

[审核器](report.py)以输入清单散列、身份记录、末代检查点标志、进程退出状态、能量、残差、预定档位与噪声为依据。按[旧的逐档分析](../../../../../main/v0.3.0/fsdmrg/profile_scan.py)与[中心键计时](../../../../../main/v0.3.0/tests/local_eigs_report.py)中 open_profile 的日志格式，逐扫检查站点数和方向。链长为 2N，中心三键按左端点的零基编号为 N−2、N−1、N。逐键 Tdav 仅精确到 0.01 秒，逐扫 Teig 精确到 0.001 秒，计时差异按两者的累计舍入范围检查。

- observations.csv 为每个末态独立复测的物理量、计时与进程峰值。summary.csv 按策略取算术均值和最大误差、峰值。
- stages.csv 为每档末测的 H 与量子数。cumulative_s 累加到该档为止的扫描和测量时间，不含进程启动、检查点写入、事后 QR 或 Fock 核验。rss_kib 是到本档测量时为止的进程历史峰值。
- jt_errors.csv 按同一批、耦合、种子组、期次和 M 配对，固定真空与 S 为 ED 仅诊断 J、T 截断误差。cumulative_s 取两态累计时间之和，rss_kib 取两态最大值。只有末态才有整程时间和独立 QR 残差。
- [投影脚本](project.py)从版本 3efa850 起同时输出 moments-J.csv 与 moments-T.csv。center 模式验证同中心的矩阵、无截断 Fock 展开与独立 QR 对角元，保留旧实现复现的偏差。

### 复查已有多档数据

附加检查用 [scan.py](scan.py) 读取历史的三个点，每点有两个种子组，均测量真空、J 和 T。每个种子组共有 17 条三态记录。对旧资料只作只读检查，不用这些状态继续求解。若审核运行目录含 coupling_n6/proposals.json，则 audit.sbatch 会接着生成 trajectory.csv 和 support.csv。可由相应 inputs.sha256 确认精确来源。需要额外导出以下历史文件。

- v0.4.0/scripts/small_convergence/assess.py
- v0.4.0/results_cluster/small_convergence 下的 reference.csv、check/gaps.csv，以及 run03 下所有 18 个 N6、7、8 小尺寸独立目录中的 result.json 和 checked.json
- v0.4.0/results_cluster/coupling_n6 下的 proposals.json、left/stress/checked.json 和 right/stress/checked.json

trajectory.csv 的 cold4 使用第一档前 4 扫，increase4 使用升档后的前 4 扫，extra4 使用本档第二组 4 扫，extra2 表示末档的附加 2 扫。F_error 始终是 DMRG 与同点 ED 的有符号定标组合差。sum_change 是从上条记录起三态能量变化的加权绝对值之和。support.csv 中 g 的端点来自验收过的历史斜率，lambda 和 eta 来自本次实测，同一批次内部按相同种子、M、阶段、扇区和扫描数配对。[使用条件](SUPPORT.md)尤其适用于实际保留维度可能不同的情形。

windows.csv 同时保留底噪以上和底噪以下的全部 42 个相邻档位。windows_summary.csv 沿用旧的 $10^{-13}$ 丢弃权重底噪，汇总超过底噪的 36 个窗口。比率记录三态能量变化之比以及单位扫描时间内的变化之比，详见[同档和跨档对照](../../results_cluster/physics_jt/SCAN.md)。

旧目录 audit01 至 audit07 中，stages.csv 若含 strict_state、strict_energy，这两个字段是整条路径的末态状态，每档重复。不能把它们当作前几档的精度证明。新版审核表将非末档的这两列留空。每档的 H 与同点 ED 的差以 diff 为准。

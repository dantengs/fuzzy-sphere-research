# N=5、g=1 的 FuzzifiED 单核计时

物理参考继续使用 43179。此处只补充 EPYC 9755 上的实测成本。封存能谱留在 ResearchCluster，本地证据只含调度、资源、残差、校验和及程序化比对状态。

## 实测口径

2026-12-22，`example-node-384-2`，AMD EPYC 9755。Julia 1.11.7、FuzzifiED 2.0.1、ILP64 OpenBLAS 均按原脚本单线程运行。申请一个物理核和 4 GiB，Slurm 分配两个同核逻辑 CPU，编号 0 和 256。预检 43372 仅加载依赖、检查计时器，用时 17 秒。正式作业 43373 耗时 53 秒，提交和开始时间在 Slurm 秒级记录中相同。两项均以 0 退出。

| 范围 | 墙钟秒 | CPU 秒 | 峰值常驻内存 KiB |
| --- | ---: | ---: | ---: |
| 冷启动独立进程，一次求解 | 25.481387 | 25.183277 | 602340 |
| 上一行内部建基、算符矩阵和谱求解 | 2.224109 | 未分记 | 未分记 |
| 第二进程，含预热、垃圾回收和热复算 | 27.034829 | 26.782710 | 634464 |
| 第二进程中预热后的单次内部求解 | 1.251719 | 未分记 | 634480，采样最大 |

CPU 秒为用户态与系统态用时之和。进程峰值采用 `getrusage`，热阶段按 10 毫秒间隔采样 `/proc/.../status` 的 VmRSS，共 123 次，两种系统计数口径分列。冷启动指新 Julia 进程，未清空操作系统文件缓存。每种模式只有一次计时观测。比较单次独立任务应取冷进程全程，热内部耗时适用于常驻进程的重复求解成本。

## 审计路径

- [计时方案](timing.json) 和 [计时锁](timing.lock) 绑定原始基准 [source.lock](../../../12-so5-matched/20261221-2127-fuzz/fuzz/source.lock)。[作业脚本](timing.sh) 调用未修改的 [batch.sh](../../../12-so5-matched/20261221-2127-fuzz/fuzz/batch.sh)，保留原先已通过的前置检查。
- [核对程序](verify.py) 读取旧、新封存文件，按离散对称性标签逐块排序后核对全部 2420 个本征值并检查摘要。绝对容差沿用原程序的 `EPS_E = 1e-9`。比对状态（原路径 `evidence/43373/match.json`） 已通过。新作业内部冷热两份输出逐字节一致。
- 证据清单（原路径 `evidence/evidence.sha256`） 包含 27 个已核验文件。原始 冷进程计时（原路径 `evidence/43373/cold.time.json`）、冷求解分项（原路径 `evidence/43373/cold.metrics`）、第二进程计时（原路径 `evidence/43373/warm.time.json`）、热求解分项（原路径 `evidence/43373/warm.metrics`） 和 Slurm 调度（原路径 `evidence/43373/scheduler.txt`） 均可直接复核。
- 远端计时根目录为 `/nfs/work/researcher/so5_n5_angle_20261222/fuzz_time`。旧物理基准根目录为 `/nfs/work/researcher/so5_n5_match_20261221/fuzz/r1/43179`。

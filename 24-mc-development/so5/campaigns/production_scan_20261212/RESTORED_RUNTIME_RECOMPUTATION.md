# 从 NAS 恢复运行时并从头复算一条链

2026-12-12，ResearchCluster。只读原始链及 NAS，所有恢复和重算输出使用新建的工作盘目录。没有删除或修改原链、checkpoint 或 NAS 备份。

## 原始链和归档

样本为本轮 pilot 的 N=8、g=1、Θ=13.76、高斯初态、第 0 链：热化 1600 扫，之后每两扫测量一次，共 360 次测量。归档为 `/scratch/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/validation/n8g1_theta13p76_chain0_v2`；其外部验证清单 SHA-256 为 `2da033e7d2bcb43de51c61e0df46b06b24adaafea2f43d005f512f6b58a1c5cb`。清单绑定原链输入、日志、终代和逐数组描述。最终原始随机状态、终场和 `_params` 在压缩包中只保留原数组摘要，而不作为续算状态保存。

NAS 备份为 `/archive/dqcp_pilot_runtime_20261212_3nsoqfnx`，备份清单 SHA-256 为 `256a806d0e00be78795bfad29c76a5ec54b96191ddb1be90368aa56382d984f0`。计算节点没有挂载 `/nfs/nas`；本次先由登录节点恢复 413 个文件到工作盘隔离目录，并逐文件核对摘要。

冻结清单原文 SHA-256 为 `6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280`，其中 BLAS 条目是绝对路径。验证器没有直接对原路径运行 `sha256sum -c`，而是只将这一条映射到恢复副本，逐行检查 408 项；冻结清单原文没有修改。恢复副本中的求解器 SHA 为 `bfc7c5f49397f8648b236089e660215ed09b44b549770131984440f8dbd330ec`，BLAS SHA 为 `06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b`。

## 两种实测

1. 作业 **25778** 在 epyc7j13-256-1 上用恢复的 decoder 和已归档接受位重建场。逐扫 RNG、全部 360 次测量场摘要和终场摘要均匹配，Slurm 状态 `COMPLETED`、`ExitCode=0:0`。结果副本 (`runtime_restore_25778_result.json`) SHA-256 为 `cb2d162340182eb5c2c803e03127c907bb3ab0129c934e918f7d116bdbdde766`。该测试核验恢复版 BLAS 文件及依赖路径，但字段 decoder 自身不调用 BLAS。
2. 作业 **25800** 从归档复制完全相同的 `input.bin`，使用恢复副本的求解器和 BLAS，在新目录从初始 PCG64 状态**重新采样**。先做 4 扫短测，接受位、逐扫 RNG、target/reweight 与步长均逐位相符；随后从头运行全部 2320 扫及 360 次测量。新生成的 **55/55 个逻辑数组**与归档中原始数组的 dtype、shape 和 SHA-256 全部一致，包括场、最终随机状态、参数、全部接受位及逐次观测。求解器没有读取原接受位。Slurm 状态 `COMPLETED`、`ExitCode=0:0`，运行 3 分 57 秒。

第二项的 结果副本 (`full_recompute_25800_result.json`) SHA-256 为 `cec6be82fa962e5c1ec018a143c61a9682786246639c5581ff8bbb70fd961df8`；作业日志 (`full_recompute_25800_job.log`) SHA-256 为 `e3c70f1ccc136a3d3a1ec0d772d32750ba8605c65611ecacc6a3eeacae456708`。上述结果与日志均已与集群原件逐文件比对 SHA。另有 四扫回执 (`full_recompute_25800_smoke.json`)、求解进程回执 (`full_recompute_25800_attempt.json`)及 Slurm 状态文本 (`full_recompute_25800_scontrol.txt`)；前两者与集群原件的 SHA 已核对。Slurm 状态文本为命令输出的本地文本副本。

[恢复验证器](../../../../01-so5-pqmc/20261212-production/campaigns/production_scan_20261212/runtime_restore_probe.py) 和 [从头重算脚本](../../../../01-so5-pqmc/20261212-production/campaigns/production_scan_20261212/full_recompute_probe.py) 均只在新目录写入；后者脚本 SHA-256 为 `abd93bc6d2884162be18b6e48b3868758a4c94a78d0431fdb41811f8c57bf6bd`，与集群副本一致。实际结果和新生成的全部 checkpoint 位于 `/scratch/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/full_recompute_probe_lKXxiyIg`；本次没有清理这些临时输出。

## 证据边界

- 计算使用原 epyc7j13-256-1 节点**现有系统库和 Python 环境**，并核对了此前记录的系统库摘要和 Python 可执行文件摘要。它不是从 NAS 自足恢复 Python 或操作系统的测试。
- 两项结果仅覆盖一条 N=8 链和该节点的具体数值环境，不能保证 N=24、其他参数或不同 CPU/编译器/动态库环境均逐位一致。旧链的重新采样复用了相同随机流，不能记为新增独立样本。
- 字段重放依赖存档接受位；完整重算则从头计算接受判定。两者均不能证明热化、投影或物理量已经收敛；只读归档仍不能用于断点续算。

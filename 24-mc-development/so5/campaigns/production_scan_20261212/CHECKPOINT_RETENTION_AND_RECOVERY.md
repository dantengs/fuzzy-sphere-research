# 已完成链的 checkpoint 保存与恢复：验证记录

本方案针对用户授权的本轮 pilot：链完成并经相应物理与数据验收后，可以删除该链的 checkpoint，但须保留足以复现的链身份和原始观测。**截至本记录，真实链没有切换、隔离或删除 checkpoint。** `test_inplace_faults.py` 的路径固定在 `archive_staging/fault_tests_20261213_v3`，只接受新建的虚拟目录，不能对真实链使用。

## 已验证

- `prepare_verified_archive.py` 针对指定真实完成链生成独立归档，不修改或删除原链；通过注册计划、源程序、完整终代、最终 attempt 与作业成功退出校验。`--top-k` 设为全部测量数，六类逐次观测、三块、标量、权重、随机流和接受轨迹与原始链逐数组比较。重放程序逐扫验证 RNG、逐次验证全部场 SHA，并核对终场 SHA。
- 计算节点作业 25633 对 N=8、g=1、Θ=13.76 的完整 360 测量链完成逐数组与重放测试。归档在 `/scratch/researcher/dqcp_pilot_20261212.vARv0M/archive_staging/validation/n8g1_theta13p76_chain0_v2`，其外部验证清单 SHA-256 为 `2da033e7d2bcb43de51c61e0df46b06b24adaafea2f43d005f512f6b58a1c5cb`。该版**尚未把 worker 的 ArrayJobId 与提交回执作业号绑定，不能作为完整身份验收或清理依据**；已另行修复并重测 v3。其中真实链的输入、日志与 checkpoint 均未删除。
- 修复后的 `prepare_verified_archive.py` 将 worker audit 的 `JobId=24039`、`ArrayJobId=24035`、`ArrayTaskId=0` 同最终 attempt 和 submission.job 交叉绑定。5 项单元测试覆盖伪造数组号、错误任务与重复回执；真实链复测作业 25734 已 `COMPLETED, ExitCode=0:0`，外部验证清单 SHA-256 为 `2b169e861958dc419fe249e2d7c59dd2d58f48dc602a2545f62627c972b032da`。v3 和 v2 的 `summary.npz` 及 `summary.json` 分别逐字节摘要一致。修复仅解决本项身份缺口，不代表物理收敛或运行环境封存已验收。
- 作业 25641 用实体副本核验 16 链完整组：15 条原始链加一条上述归档。`analysis.analyze` 与带 campaign pin 的 `load_group` 结果均与原始 16 链组逐项相同。证据为集群 `archive_staging/group_probe_n8_20261213_v1/result.json`。这不代表所有 N、g、软件版本的分析均已验证。
- `probe_nfs_lock_clients.py` 在 7j13-1 和 7j13-2 的 NFS 客户端之间分别测试 flock 与 lockf，持锁和竞争端锁住同一 inode，竞争被阻止。登录节点 `/nfs/work` 是 fuse.mergerfs，直接持 flock 与计算节点 NFS 的 flock **不互斥**。`probe_dual_lock_marker.py` 在独立 dummy 目录分别持有登录节点和计算节点锁后，模拟的两端竞争启动均被阻止；marker 安装后迟到的启动在 `frontend.config.prepare` 再次检查 marker 时被拒绝。登录节点及计算节点分别锁定是拟议方案的必要条件，单独一端上锁不够。
- `test_inplace_faults.py` 在独立虚拟目录测试 9 个进程中断点：journal 后、三个 marker 逐个安装后、checkpoint 改名后，以及恢复过程中改名和三个 marker 逐个移除后。每次在新进程下回滚并核对虚拟 checkpoint 原始哈希，全部通过。证据在集群 `archive_staging/fault_tests_20261213_v3`。测试代码可删除自己新建的 dummy marker，但拒绝真实链路径和软链接路径。
- 7j13-1 的 NFS 挂载不支持所测的 `renameat2(RENAME_EXCHANGE)`，返回 EINVAL。不能用原子交换两个目录的方案。

## 拟议的同目录切换与恢复原则

尚无经核准的真实链执行程序。实际启用前必须另行完成针对真实路径的安全审查，并显式限定一个链；不能将下面原则当成可直接执行的清理命令。

1. 对链的完整终代、物理验收回执、冻结 release、BLAS、输入、随机流、所有逐次观测、场重放与外部清单逐项核验。用户所说“确认无误”不能仅等同于程序退出成功；当前多个组物理收敛仍未通过。实时链、未获物理验收的链和有可能续跑的链均不处理。
2. 通过彼此独立的登录节点与计算节点锁域同时持有同一个 `launch.lock`，并核对锁身份；重新检查没有运行或待续算进程，禁止作业被重排或重新提交。锁/网络失联的处理仍需证明，在此之前不执行真实切换。
3. 在同一 chain 目录安装完整归档的三个 marker `summary.npz`、`summary.json`、`COMPLETE`，且以外部 journal 记录每个步骤和预期摘要。任一 marker 已存在时，启动器拒绝续算；marker 与 `checkpoints` 同时存在时，`archive.generation` 拒绝混合布局，分析暂时不可用而不是返回错误数据。
4. 三个文件及摘要核验后，在同一 chain 目录内将 `checkpoints` 原子重命名为唯一隔离名称，原始路径就不再含 `checkpoints`。原 chain 路径保留，不使用软链接；用完整组分析验证路径、统计、注册和作业审计。隔离目录此时仍完整存在，尚未删除。
5. 只有双锁仍有效、用户授权范围与物理验收回执明确、原 chain 路径的全部验证再次通过，才能另行执行仅限该链隔离 checkpoint 的清理。冻结源码、程序、动态库、输入、逐次观测、启动日志、campaign、调度审计、可外部固定的校验清单和重放证据应长期保留。归档 **不能续算**；重放成功也不保证未来不同编译器、硬件或运行库完全相同。

中断后的保守恢复是保留双锁并核对 journal、文件身份与摘要：若 `checkpoints` 尚在，去掉已核对的安装 marker 以恢复原始布局；若只有隔离 checkpoint，则先将隔离目录改回 `checkpoints`，再去掉已核对的 marker。发生身份不符、文件损坏、同时有两个 checkpoint 或锁状态不明时立刻停止，不删、不覆盖。上述恢复在 dummy 文件的九个断点上测试过，尚未针对网络分区、节点故障、缓存或所有文件系统异常取得普遍保证。

原 release 的清单只固定了程序、源码和显式 BLAS；作业的 `ldd` 路径本身不保存 glibc、libm、libstdc++、libquadmath 等依赖字节。现已将 release、BLAS 运行库、Python 环境和两台节点的主要系统依赖封存到 NAS 并读回校验，见 [环境快照审计](ENVIRONMENT_SNAPSHOT_AUDIT.md)。恢复到隔离目录的 decoder 已对一条链通过全测量场重放；该测试仍使用现有 Python 和系统库，且重放使用保存的接受位。作业 25800 使用恢复核心和 BLAS 在同一节点从头重算同一 N=8 链，2320 扫、360 次测量的 55 项原始逻辑数组 dtype、shape 与 SHA 全部一致，包括场、随机状态和逐次观测；它仍使用现有系统库。任何单链测试都不保证未来不同机器或其他 N、g 可逐位重现。


# xnode v0.0.2 验证回执

日期按会话 Asia/Shanghai：2026-10-15。本文件是工具输出的人工汇总，不是假称逐字保存的原始日志。

环境：Windows；Julia 1.10.12；本地 env 由现有 n11 production/env 复制，并增加 VectorInterface 直接依赖。实际 FuzzifiED 路径为 `zhou_v0.0.4/cpu_ab_20261005/allocations/candidate/FuzzifiED.jl`，KrylovKit 为 `review/lockedlanczos_repair_20261002/repair_work/KrylovKit.jl`，Tcc 源码版本 `0.2.7`。

## 已执行

- `test/runtests.jl`，4 threads：1,677 kernel/partition + 88 vector/solver 检查全部通过。
- `test/tcc_integration.jl 4`，2 threads：初轮 43/43，worst relative action error `1.390944778953474e-16`，D=2 的 eigensolve residual 0。
- `test/tcc_integration.jl 5`，2 threads：初轮 43/43；加入读回 shard 后重新创建并执行 action 的检查后，最终 44/44 通过。worst relative action error `2.4086131672312686e-16`，D=12 的 eigensolve residual `6.8005125224928305e-15`。
- `test/process_tests.jl`：真实两个 OS 进程，51/51 通过。row1 `[15,15]` residual `1.874145290484214e-14`、orthogonality `6.153727583788192e-15`；row2 `[18,12]` residual `1.6457697786877044e-14`、orthogonality `9.071613038839825e-15`。每种切法 593 次集合操作，测试使用 RemoteChannel，不是 MPI。两个 worker 均只加载自己的 shard；结束后已清理。
- `bin/prepare.jl example_N5.toml`：生成 `results/N5_s0_s1_L1_P2`。D=62、每 rank 31 元素；选择 row1。每 rank 74 个向量槽，numeric payload 23,984 bytes。此小块数据不具有 N12 内存/性能预测意义。
- `bin/check_syntax.jl`：所有 Julia 文件解析通过；这不替代未安装依赖的 MPI 动态验证。
- `sh -n bin/rank_entry.sh` 和 `sh -n bin/launch_allocated.sh`：语法检查通过（仅解析，没有执行启动脚本）。

运行命令见 README。本机初次多进程测试因沙箱禁止 localhost socket 返回 EACCES；对相同本机测试进行作用域限定的执行权限提升后，自动审批通过并完成验证。没有连接集群。

## 审查与修正

独立审查验证 row1/row2 的收缩顺序、普通 transpose、复制后无原始算符引用、双输入缓冲计费。根据审查补充：MPI 顶层 Abort；checkpoint N 与 SHA provenance；Slurm task/CPU 额度检查；结果状态标为已验证 eigenpairs，明确不认证谱完整性；shard 读回后的 action 测试。

## 未验收

未运行 MPI.jl 实际 MPI backend、Slurm launcher、跨节点 IB、NUMA/RSS/带宽基准或 N11/N12。没有交换宇称约化、C2 标签/完备性认证与生产 pipeline 接入。本机通过不能提升为生产验收通过。

# 模糊球 ED · 精确角动量与并行化

Exact-L 在给定总角动量 L 的子空间内求解。保留早期直接 Fock 空间、耦合基底、目标切片及跨节点试验。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-09-20 23:11 | [alpha_v0.0.1 · 计算核心与测试](20260920-2311-alpha_v0.0.1/) | [models/SO5DQCP/](20260920-2311-alpha_v0.0.1/models/SO5DQCP/) | 87 |  |
| 2026-09-21 00:11 | [alpha_0.1.0 · 计算核心与测试](20260921-0011-alpha_0.1.0/) | [models/SO5DQCP/](20260921-0011-alpha_0.1.0/models/SO5DQCP/) | 123 |  |
| 2026-09-21 06:48 | [alpha_0.2.0 · 计算核心与测试](20260921-0648-alpha_0.2.0/) | [models/SO5DQCP/](20260921-0648-alpha_0.2.0/models/SO5DQCP/) | 140 |  |
| 2026-09-21 12:09 | [alpha_0.2.0_forecast_fresh · 计算核心与测试](20260921-1209-alpha_0.2.0_forecast_fresh/) | [models/SO5DQCP/](20260921-1209-alpha_0.2.0_forecast_fresh/models/SO5DQCP/) | 163 |  |
| 2026-09-21 16:44 | [beta_v0.3.0 · 计算核心与测试](20260921-1644-beta_v0.3.0/) | [models/SO5DQCP/](20260921-1644-beta_v0.3.0/models/SO5DQCP/) | 229 |  |
| 2026-09-21 23:56 | [beta_v0.3.2 · 计算核心与测试](20260921-2356-beta_v0.3.2/) | [models/SO5DQCP/](20260921-2356-beta_v0.3.2/models/SO5DQCP/) | 248 |  |
| 2026-09-22 01:33 | [beta_v0.3.3 · 计算核心与测试](20260922-0133-beta_v0.3.3/) | [models/SO5DQCP/](20260922-0133-beta_v0.3.3/models/SO5DQCP/) | 278 |  |
| 2026-09-22 11:39 | [beta_v0.3.4 · 计算核心与测试](20260922-1139-beta_v0.3.4/) | [src/](20260922-1139-beta_v0.3.4/src/) | 9 |  |
| 2026-09-22 14:14 | [gamma_v0.0.1 · 计算核心与测试](20260922-1414-gamma_v0.0.1/) | [src/](20260922-1414-gamma_v0.0.1/src/) | 12 |  |
| 2026-09-23 17:56:00 | [直接 Fock 空间](20260923-175600-SO5Fock_v0.0.1/) | [research/so5_direct_fock/](20260923-175600-SO5Fock_v0.0.1/research/so5_direct_fock/) | 18 |  |
| 2026-10-14 | [跨节点分区与通信 xnode_v0.0.1](20261014-xnode_v0.0.1/) | [partition_plan.jl](20261014-xnode_v0.0.1/partition_plan.jl) | 3 |  |
| 2026-10-15 | [跨节点分区与通信 xnode_v0.0.2](20261015-xnode_v0.0.2/) | [bin/run_mpi.jl](20261015-xnode_v0.0.2/bin/run_mpi.jl) | 22 |  |

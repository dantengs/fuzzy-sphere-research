# 共用计算方法、GPU 与研究基础设施

> 已有可复用 CPU 核心、exact-L 压缩、线程调度、GPU full-H 与若干 RBM 研究。跨节点原型通过本地检查，但尚未完成 MPI/IB 生产验收。性能必须按具体模型、块、硬件、容差和计时范围比较。

## 重要实测与适用范围

| 工作 | 数字 | 支持什么 / 不支持什么 |
|---|---|---|
| 9/14 公共核心 N9 action | donor 547.34 ms→新 4 线程 134.17 ms；热串行分配 0 B | 单 action 优化，不是全 ED 固定 4.08 倍或零 RSS |
| 12 任务动态队列 | 10.653 s→4.015 s，约 2.65 倍 | 同等排除基底构造的批次调度，不是单块扩展 |
| N10 Job2855 matvec | 1/64/128/256 worker：4301.03/183.45/195.20/201.05 ms | 此块 64 最佳，约 23.45 倍；不含求谱，本轮只读 verifier 通过 |
| Tcc H+C₂ 构造 | N10 约 75.7–76.0 s→8.4–8.9 s；N11 168.81→17.24 s | 构建收益；N11 某 matvec 反而变慢，不能合成全流程倍数 |
| alpha020 N9 | 时间 2377→917 s，RSS 20.78→22.46 GB | 加速伴随内存回退，二者分别报告 |

原始与限定条件见工程审计（原路径 `audit/engineering_evidence.md`）、N10 回执（原路径 `receipt-2855.toml`）及[CPU 实施报告](../../../../25-ed-development/exact-l/docs/implementation-report.md)。

N10 benchmark 在双路 EPYC9755、256 物理核、BLAS1，N10 (1,1,L2)、D=1,934,848 上完成。其 README“未提交”被完整回执覆盖；输出误差为 0。更多核数并不必然更快，构建、action、BLAS、外层并发应分别选参数。

## GPU：六味 O5 原生 exact-L 已完成的内容

硬件为 RTX4070 12 GB、Ryzen9950X、本机约 61.6 GiB RAM。对象是普通六味 O5 的 `00p,L0`、FP64；不是所有扇区或 DQCP GPU 生产谱。

| N | 旧 M-scheme→native 维数 | 同 GPU 新旧 compute | CUDA pool used high：旧→新 |
|---|---|---|---|
| 6 | 4450→284 | 18.20→9.48 s | 37.79→0.819 MiB |
| 7 | 39751→1456 | 28.83→10.56 s | 794.79→6.038 MiB |
| 8 | 411905→10442 | 96.95→20.75 s | 5621.83→89.99 MiB |

N9 full-H 已实算：D=75,622，nnz=74,956,648；组装约 272.93 s、GPU solve 8.16 s、总 compute 287.06 s；CPU 峰值约 26.67 GiB，CUDA pool used约 1.216 GiB，最大 residual约 2.92×10⁻⁹。N9 原始 summary（原路径 `summary.json`）未提供独立 CPU 全谱误差，所以不能说 N9 已完成 CPU 全谱对照。

旧 README“只做 field”已被[9/14 full-H 报告](../../../../25-ed-development/gpu/docs/ai/o5-exact-l-full-benchmark-final.md)超过。上述收益主要是原生 exact-L 算法相对旧路径；native CPU eigensolve 在一些小 N 比 CUDA 快，不存在普遍 GPU 胜出证据。冷 JIT、Julia runtime 与计时边界尚须统一；N9 组装远慢于 GPU solve，优先优化组装和驻留更有直接依据。

## 跨节点：已实现但待生产验收

| 层次 | 进展 | 尚缺 |
|---|---|---|
| xnode v0.0.1 | 分片、通信和 Krylov 内存规划 | 预算不是 RSS 保证 |
| xnode v0.0.2 | owner-computes、DistVector、Allgatherv、row1/row2；本地双 OS 进程残差约 10⁻¹⁴ | 实际 MPI/Slurm/UCX/IB；跨节点 RSS、带宽、NUMA；N11/N12 |
| 当前局限 | 准备仍需完整算符，每 rank 保留完整输入缓冲 | 未实现 exchange 约化，不能沿用旧“两节点够 N12”的预算 |

本地双进程使用 Julia Distributed/RemoteChannel，并不是 MPI/IB 实验。[本地验证汇总](../../../../25-ed-development/exact-l/xnode_v0.0.2/results/validation_20261015.md)与实现说明（原路径 `README.md`）须一起阅读。

## RBM、warm-start 与学习成果

| 工作 | 已有价值 | 明确的限制 |
|---|---|---|
| N4 affine RBM | 441 点、rank5；online 有收益 | cold 端到端性能失败，仅 ground sector |
| N6 Job1308 RBM | 25-query workflow 41.862→15.799 s，约 2.65 倍；保护量与调参 cost 通过 | 机读总 gate 为 fail；raw eigenbasis、部分高态残差和标签未通过，不能替代谱/KK/OPE |
| warm-start | 若干 N6–8 solve 略改善 | 总流程收益有限、单次对照；N8 anchor64 不作为物理接受基线 |
| 文献与方法学习 | FuzzifiED 指南、DQCP 双语阅读器、三篇方法论文总结、source map 和复现脚本 | 是研究基础资产；论文性能和理论假设不算本项目实测 |

入口：[Job1308 结果](../../../../24-mc-development/learning/dqcp_reproduction/o5_run/rbm_n6_multisector_pilot_20260912/cluster_results/o5_rbm_n6_20260912T082250Z_v3/RESULTS.md)、[三篇方法总结](../../../../24-mc-development/learning/fuzzy_sphere_%E4%B8%89%E7%AF%87%E8%AE%BA%E6%96%87%E6%8A%80%E6%9C%AF%E6%94%B9%E8%BF%9B%E6%80%BB%E7%BB%93_20260914.md)、DQCP 中英阅读器（原路径 `paper.md`）。

## N13/N14 的容量评估

这是估计，没有提交或构造新 N 的基底。仅最低 v/S/T 的归一化 Δ 也需要 current J；沿用调参还需 stress。

| 项目 | N13 | N14 |
|---|---|---|
| current J 全块维数 | 512,217,028 | 4,890,818,213 |
| 最小 s0+s1 密集基底系数 | 374.12 GiB | 4169.33 GiB，约 4.07 TiB |
| 固定 g、L0+J 时间情景 | 14–43 h | 135–1263 h |
| 可行性边界 | 1.5 TiB 节点完整流程仍待预检 | 当前布局仅基底超节点容量；stress Int32 exchange map 超限 |

时间是基于 N12 的 q=1/1.5 情景，不含首次基底构造、排队和全部输出，不是误差区间或运行承诺。[详细计数、来源和限制](../../N13_N14_vst_resource_estimate_20261023/REPORT.md)可供后续预算使用。

## 后续工程顺序

先固定真实目标块与性能合同，再做同源、同 runtime、同计时的 CPU/GPU 对照；跨节点按同节点 MPI→小 N 跨节点→真实内存通信→大 N 的顺序验收。RBM 先解决 exact reference 的简并完备和高态残差。旧 v0.7“生产就绪”自评曾被反例推翻，后续版本必须按自己的证据接受，不能继承旧强断言。

返回总览（原路径 `index.html`） · 工程详尽 AI 文档（原路径 `models/engineering/AI_HANDOFF.md`）

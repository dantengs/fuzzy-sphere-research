# 模糊球精确对角化的原理、实现与失败记录

精确对角化（ED）在有限维希尔伯特空间中求哈密顿量的特征值与本征态。这里补充[最初复现](../17-ed-fuzzy-sphere/)、[固定角动量](../18-ed-exact-l/)、[两味 Ising](../19-ed-ising/)、[SO(3)lver](../20-ed-so3lver/) 和 [Tcc](../21-ed-tcc/) 的研究笔记、对照试验和分支差异。按模型查找请看下表，按文件查找可用[开发文档索引](DOCUMENTS.md)及[重复文件位置表](paths.csv)。

## 先确定模型和物理量

| 研究问题 | 推荐阅读顺序 |
| --- | --- |
| SO(5) 退禁闭量子临界点（DQCP）如何从球面单粒子轨道得到多体谱？ | [从模糊球到 exact-L 学习手册](exact-l/output/pdf/fuzzy_sphere_learning.tex)可用 XeLaTeX 编译两遍。[初学者计算流程](exact-l/docs/DQCP初学者计算流程.md)把波函数、费米符号和代码入口对应起来。 |
| 普通两味 Ising 如何核对并行实现？ | [N=18 的矩阵作用对照](trees/Tcc_manuscript_validation_20261106/Zhou_v0.0.1/ISING_CHANNEL_N18.md)和 [N=22 的偶扇区记录](trees/Zhou_v0.0.2/Zhou_v0.0.1/ISING_N22_EPYC256.md)。后者取赝势系数 V₀=4.75、V₁=1，场强 h=3.16，固定总角动量 L=0、Ising 偶及粒子空穴偶，对应[驱动程序](../20-ed-so3lver/20260923-195707-Zhou_v0.0.1/Zhou_v0.0.1/scripts/run_ising.jl)的特定条件。 |
| 四味 Ising 和手征 Ising 如何做独立小体系参照？ | [四味 ED](../03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/ed.py)和 [Gross–Neveu–Yukawa 模型 ED](../03-ising-sphere/20261210-gny/ising_sphere_v2/ed.py)各有一套自由度和相互作用。先检查能量零点、填充、扇区和量子数，再比较能隙。 |
| 如何联合处理旋转与内部对称性？ | [N=2 的推导](exact-l/beta_v0.3.0/research/N3_group_decomposition_20260921/N2简明推导.md)、[N=3 的 Wolfram 脚本、笔记本与推导](exact-l/beta_v0.3.0/research/N3_group_decomposition_20260921/)、[内部配对与 Young 基](exact-l/docs/SO5配对与Young基_解析数值验证_20260921.md)和[可行性审查](exact-l/review/exactl_so5_mathematical_shortcut/REPORT.md)。Young 图给出基矢的组织方式，配对项仍可耦合不同分支。 |
| 如何从态矢量求算符乘积展开（OPE）系数？ | [特殊共形生成元 K 的推导核对](early/SO5DQCP_branches/initial/dqcp_reproduction/dqcp_k_projection/DQCP_K_DERIVATION_AUDIT_20260902.md)、[约化前后的等价条件](exact-l/beta_v0.3.2/research/N10_group_theory_20260921/ope_review/SO5约化后OPE计算与旧版等价性.md)、[四阶张量插入](observables/t4_ope_fs_20261109/01_derivation_SEALED.md)及[点分裂小体系检验](observables/t4_pointsplit_20261109/03_pointsplit_results.md)。推导文件名里的 SEALED 只标记历史冻结顺序，旁边已经有结果。 |

## 怎样判断一次优化是否可靠

1. 先按[版本导读](exact-l/docs/version_guide/README.md)核对接口及[物理验收条件](exact-l/docs/version_guide/PHYSICS_AND_VALIDATION.md)。固定总角动量 L 和仅固定其 z 分量 Lz 产生不同的空间。部分早期按需加载实现只支持 L=0。
2. 读[锁定 Lanczos 的数值审查](exact-l/review/lockedlanczos_audit_20261001/REVIEW.md)和[修复试验的限制](exact-l/zhou_v0.0.4/solver/REPAIR_REPORT.md)。锁定已收敛的本征态后仍需检查活动子空间的正交性和原始算符残差。单个残差很小，也可能漏掉简并空间内的其他方向。
3. 对照[内存分解和并行方案调研](exact-l/review/exact_l_astra_research_20260920_193920/reports/)、[求解器对照](exact-l/review/arpack_solver_20260922/)及[实测性能证据](exact-l/docs/version_guide/PERFORMANCE_EVIDENCE.md)。比较计时前应固定系统大小、扇区、目标态数量、收敛条件、线程和硬件。图形处理器试验的[原型报告](gpu/docs/ai/)包含 O(5) 矢量模型，用于共享数值核心的对照，该模型与 SO(5) DQCP 的哈密顿量不同。

## 文件组织与复现边界

[早期分支](early/)、[共享物理核心](core/)、[固定角动量和求解器实验](exact-l/)、[不同工作树中的改动](trees/)、[可观测量与分类审计](observables/)和[图形处理器实验](gpu/)保留了当时的文件名与大部分相对层次。目录名是发现文件的快照位置，部分代码比目录日期早。

文件已按内容去重。[paths.csv](paths.csv) 中第一列是本节内的逻辑位置，第二列是从仓库根目录起算的现存版本。找不到旧文档提及的脚本时，在第一列搜索文件名。原来相同的内容只存一次，整理时可能统一了换行或替换了私有路径。历史脚本的相对导入可能需要按表补回文件。独立运行建议先从[已公开的 Tcc 版本](../21-ed-tcc/20261112-152324-public/README.md)开始。

本节未重跑数值实验，保留了当时提出后又被修正的判断。旧文档中的本机路径、任务号、外部环境、算例数据和散列值仅用于解释历史记录。集群和用户标识有占位替换，作业脚本可能提交任务或改写文件，运行前需检查。盲测流程、角色说明、对照谱及揭盲后分析共存，请勿直接当作新盲测的输入。

## 代码来源

感谢公开模型、算法及测试算例的作者。论文与作者见[全库致谢](../ACKNOWLEDGMENTS.md)。这里特别标出两处改编。

- [分块算符补丁](exact-l/tile_segment_n11/seg_operator_tile.patch)参考 Zheng Zhou 及合作者的 [FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl)，附 [MIT 许可](licenses/so3lver/LICENSE)。
- [诊断函数](exact-l/review/lockedlanczos_audit_20261001/instrumented_function.jl)沿用 Jutho Haegeman 等人的 [KrylovKit.jl](https://github.com/Jutho/KrylovKit.jl) 及 FuzzifiED 的历史分支，附 [MIT 许可](licenses/lockedlanczos_audit/LICENSE.md)。审查针对原报告中的固定版本，不能直接推广到其他版本。

另感谢 Virgil V. Baran 的 [FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl)、JuliaGPU 的 [CUDA.jl](https://github.com/JuliaGPU/CUDA.jl)、[Arpack.jl](https://github.com/JuliaLinearAlgebra/Arpack.jl) 和 [Tomli](https://github.com/hukkin/tomli) 作者与维护者。求解器对照中的 Python 协调脚本可能依赖旧版 Tomli，发布时省略了第三方依赖副本。

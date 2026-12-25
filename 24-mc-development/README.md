# 从小球对照到多扇区求谱

[返回总目录](../README.md) · [方法与时间线](../TIMELINE.md) · [论文和软件致谢](../ACKNOWLEDGMENTS.md)

这里补充 [01–15 的蒙特卡洛源码](../01-so5-pqmc/)与 [17 起的精确对角化源码](../17-ed-fuzzy-sphere/)背后的推导、验证报告、否决原因和早期实现。下文的 MC 指蒙特卡洛采样，PQMC 指用虚时间演化筛选低能态的投影量子蒙特卡洛，ED 指精确对角化。**报告包含已揭盲的数据和历史判断。** 归档只检查了下列两个小例子，未重新采样、拟合或核验实测结果。

## 先选模型和要检验的物理量

| 问题 | 源码 | 如何判断结果 |
|---|---|---|
| 两味 Ising，如何从投影能量得到能隙？ | [基态](../06-ising-ground/) · [随机级数与边界抽样](../07-ising-series/) · [偶标量](../08-ising-even/) | 先读[采样与热化复盘](ising/ising-independent-audit-20261221/INDEPENDENT_AUDIT_SUMMARY_ZH.md)，再看[单隙](ising/ising-onegap-20261221-boundary/N5_ONEGAP_ZH.md)和[两个能隙之比](ising/ising-vector-20261221/N5_SPECTRUM_ZH.md)。同一耦合点的中心值接近 ED，偏差的大小不能代替统计标准误。 |
| 两味 Ising，如何判断多根变分谱有没有漏态？ | [旋转群 SO(3) 分扇区的 Ritz 求谱](../04-so3-ritz/20261215-ising/experiments/) | 对照[第 3 轮](so3-ritz/experiments/so3_deep/ising3/RESULTS.md)、[第 5 轮](so3-ritz/experiments/so3_deep/ising5/RESULTS.md)与[第 6 轮](so3-ritz/experiments/so3_deep/ising6/RESULTS.md)。末轮主档 189 个可求序号中 108 个满足历史判据。精确求和后仍有偏差，需要检查试探空间。 |
| 四味普通 Ising，等时量如何做有限尺寸比较？ | [球面哈密顿量、ED 和采样](../03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/) | [取样、投影长度与横场扫描](ising/four-flavour/VALIDATION_FUZZY_ISING_3D.md)。与两味实现分开比较自由度、轨道数和能量单位。 |
| 单锥手征 Ising，Gross–Neveu–Yukawa（GNY）模型的时间步误差多大？ | [模型、传播和独立小体系 ED](../03-ising-sphere/20261210-gny/ising_sphere_v2/) · [共用的 dqcp_v2](../01-so5-pqmc/20261211-v2/) | [等时观测量、相位与大球外推](gny/VALIDATION_ARXIV_2611_37075.md)。运行测试时将这两个阶段的目录加入 Python 模块搜索路径，分别包含 ising_sphere_v2 和 dqcp_v2。 |
| SO(5) 退禁闭量子临界点（DQCP），投影结果和 ED 应该怎样比较？ | [早期原型](../01-so5-pqmc/20261130-prototype/) · [独立求解器](../02-so5-standalone/) | [同一投影长度的对照](so5/so5_sphere_qmc/RESULTS.md)、[耦合定标技术说明](so5/PQMC_Coupling_Calibration_Principles.pdf)和[不同尺寸的历史谱](so5/SPECTRUM_COMPARISON_BY_N.md)。先固定粒子数、扇区、试探态与投影长度，再区分离散时间误差和基态极限。 |
| SO(5) 单态和张量能隙如何提取？ | [相同时间窗对照](../12-so5-matched/) · [估计量](../13-so5-estimators/) · [算符基](../14-so5-operators/) · [双副本](../15-so5-angle/) | [单态负值](so5/dqcp_standalone/docs/singlet_results.md) · [高影响链](so5/dqcp_data/pp1_singlet_audit_20261213/REPORT.md) · [同场信噪比与成本](so5/dqcp_standalone/docs/physical_results.md) · [循环移位效果不足](so5/campaigns/so5_n5_match_20261221/routeB/SUMMARY.md)。 |

## 两个能直接复算的反例和设计检查

[从格点味物理到球面能隙的分析思路](so5/dqcp_data/lqcd_methods_20261213/README.md)说明了为什么总投影长度和重抽样的有效维数值得分别检查。在**仓库根目录**用装有 NumPy 和 SciPy 的 Python 运行。第二条命令把对应阶段的分析代码加入本次进程的搜索路径。

~~~sh
python -B 24-mc-development/so5/dqcp_data/lqcd_methods_20261213/boundary_example.py
python -B -c "import sys,runpy; sys.path.insert(0,'02-so5-standalone/20261213-1224-lqcd'); runpy.run_path('24-mc-development/so5/dqcp_data/lqcd_methods_20261213/rank_check.py',run_name='__main__')"
~~~

1. [有限投影的不可识别性](so5/dqcp_data/lqcd_methods_20261213/boundary_example.py)。两个人工构造的最低能隙分别为 2 和 1，单位为初始总投影长度的倒数。在初始总长度下，48 对关联矩阵的最大逐元差小于 10⁻¹³。总长度翻倍后，48 对矩阵中每一对的最大逐元差都大于 0.1。
2. [协方差矩阵的秩](so5/dqcp_data/lqcd_methods_20261213/rank_check.py)。从 128 条训练链中有放回抽 128 次，平均只有约 81.10 个不同标签。160 维样本协方差必然奇异。脚本用组合计数、枚举和固定种子的重抽样分别检查这一限制。

## 物理预研究和分支位置

- [模糊球调研](learning/fuzzy_sphere_技术调研报告.md)、[FuzzifiED 使用指南](learning/FuzzifiED_使用指南.md)与 [Ising 示例](learning/fuzzified_ising_quickstart.jl)介绍早期基底和软件接口。[三篇论文的改进建议](learning/fuzzy_sphere_三篇论文技术改进总结_20260914.md)和 [SO(5) ED 开发复盘](learning/dqcp_reproduction/docs/SO5_DQCP_COMPUTATION_AND_CODE_DEVELOPMENT_NOTES_20260906.md)连接算符识别、截断和求解器。
- 感谢 Virgil V. Baran 的[约化基工作](https://arxiv.org/abs/2609.11675v1)和 [FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl)。[迁移评估](learning/outputs/arxiv_2609_11675_impact_study/impact_assessment.md)区分仿射哈密顿量的约化和精确总角动量基底的重建。
- 感谢 Yin-Chen He 的[场平滑工作](https://arxiv.org/abs/2612.37773v1)。这里提供[原创导读](learning/outputs/arxiv_2612_37773/paper.md)和[公式推导](learning/outputs/arxiv_2612_37773/field_smearing.tex)。在该目录用 XeLaTeX 编译两次可生成笔记。对既有模型的迁移建议仍待数值验证。
- [技术学习工作树](learning/worktrees/)按分支区分 SO(5) 的下一尺寸资源估计和 O(5) 矢量模型的优化。后者包括[密度矩阵重整化群原型](learning/worktrees/scale-worktree/dqcp_reproduction/o5_run/o5_dmrg_n11_prototype.jl)，对应不同模型。
- [SO(3) 方案演化](so3-ritz/experiments/HISTORY.md)、[SO(5) 早期审查](so5/dqcp_v2/)与[统计诊断](so5/dqcp_data/)保留了中间版本。文中出现的通过、冻结、终止等状态只描述当时的阶段。

这里按内容去重。[SO(5)](so5/packages/)、[Ising](ising/packages/)与[早期 ED](learning/packages/)的 packages 子目录使用原包名作为目录名，保存曾在部署包中出现的独有文件版本。工作树和包成员均可能依赖其他阶段的源码或输入。原报告中的部分操作路径已匿名化，缺失的表格、图片、检查点和运行记录仅保留名称。提交、清理、覆盖输出等脚本应先读源码并确认目标。整个目录不适合作为新盲测的隔离输入。

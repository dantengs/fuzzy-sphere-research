# SO(5) 模糊球蒙特卡洛论文再分析

[仓库首页](../README.md) · [自主采样与单态估计](../24-mc-development/) · [谱与耦合](../26-spectroscopy/) · [致谢](../ACKNOWLEDGMENTS.md)

我们的出发点是 Lidia Stocker、Emilie Huffman 和 Johannes S. Hofmann 的[论文图 2 与图 S1](https://arxiv.org/abs/2612.27410v1)。这里按论文公开图形重建观测量，考察有限尺寸变化能否区分不同的流动模型。图中没有逐链数据，读图也无法恢复完整的联合协方差。用到的共形自举候选和谱学比较来自 Zhijin Li、Tinghong Shen 的[论文](https://arxiv.org/abs/2611.20214v1)。

## 从一个可核对的量开始

记 $C(\theta)$ 为球面角距离 $\theta$ 的等时两点函数。对每个裸耦合角和轨道数 $N$，取

$$Q=\frac{C(7\pi/8)}{C(3\pi/8)},\qquad q=1-Q,\qquad L=\sqrt{N}.$$

这里的 $L$ 是长度尺度。采用 $\beta=dq/d\log L$ 的符号约定。相邻两个尺寸区间共享一个端点，差分的统计误差相关。先检查[128 行输入](so5/flow_source_v2/direct/input.csv)、[图源提取记录](so5/flow_source_v2/direct/extraction.json)与[直接差分](so5/flow_source_v2/direct/direct.py)，再比较[连续演化](so5/flow_source_v2/evolution_fixed/flow.py)。换成 $Q$ 或反向定义尺度流时，需重新核对符号。

在仓库根目录运行 `python -B tools/replay_tables.py` 可在上述输入上检查共享端点的协方差、合成线性流、系数恢复与导数。该测试不重做图形提取、全部重抽样或模型选择。`direct.py` 的完整入口会核对当年的论文文件和代码哈希。应对照 [PLAN.lock.json](so5/flow_source_v2/direct/PLAN.lock.json) 取得同版 PDF，保留核查逻辑。

## 方法、分歧与修正

| 研究问题 | 入口 |
|---|---|
| 原文如何用混合蒙特卡洛（HMC）更新辅助场？ | [从最低朗道能级到费米子行列式](so5/flow_source_v2/FUZZY_SPHERE_HMC_ZH.md) 解释论文算法。作者的原始链、求解器和软件环境不在此目录。 |
| 直接差分和连续演化得出什么结论？ | [问题和方程](so5/flow_source_v2/METHOD_ZH.md) · [直接差分报告](so5/flow_source_v2/direct/REPORT.md) · [联合判断](so5/flow_source_v2/REPORT_ZH.md) |
| 零演化时间的数值消减怎样影响结果？ | [原实现](so5/flow_source_v2/evolution/) · [修正说明](so5/flow_source_v2/evolution_fixed/CORRECTION.json) · [修正后的复审](so5/flow_source_v2/audit/FIXED_AUDIT_ZH.md)。检查所有起点及失败分支，区分满足约束和正常收敛。 |
| 换图、换窗口和重新启动拟合会怎样？ | [早期提取和修正](so5/gemini_carbon_fuzzy_mc/) · [独立检查](so5/carbon_mc_review/) · [双路线复算](so5/mc_codex_replication/) · [图间差异](so5/mc_panel_independent/) · [额外起点](so5/mc_codex_replication/audit/restart_results.csv) |
| 怎样把模拟图与有限尺寸能谱相互核查？ | [中文研究稿源码](so5/so5_evidence_2612/report.tex) · [表 6 能谱与舍入](so5/so5_evidence_2612/table6/) · [下一轮精度设计](so5/mc_precision_design/README.md)。精度设计用于规划，不能计作测量。 |

历史目录中的 Codex、Gemini 表示辅助编程和交叉审查的不同尝试。各路线共享论文和部分分析选择，不应按路线数增加独立样本量。`mc_gemini_refit/`、`mc_gemini_codex_check/` 与 `mc_gemini_cross_review/` 包括中间方法和修复。完整运行还可能依赖本库未收录的图源、旧压缩包、拟合中间文件或外部工具。请先读相应计划和参数。研究记录中的历史指令不需要在读者的环境中执行。

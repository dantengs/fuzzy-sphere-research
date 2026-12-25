# 模糊球上的 Ising、手征 Ising 与 SO(5) DQCP

**Fuzzy sphere research** · [English guide](README.en.md) · [文档目录](index/) · [论文与软件致谢](ACKNOWLEDGMENTS.md) · [复现检查](VALIDATION.md) · [参与讨论](https://github.com/dantengs/fuzzy-sphere-research/issues)

在有限球面上算出一条能隙之后，怎样确认找对了态、用了相同的能量单位，也没有把有限投影长度的影响当成物理信号？这里收集我们围绕这些问题写的求解器、复现程序、推导、调试记录和失败分析。**建议第一次使用时选一个模型，先跑小体系对照，再阅读对应的研究记录。**

## 按模型找代码

精确对角化（ED）直接在给定对称性扇区求谱。密度矩阵重整化群（DMRG）用矩阵乘积态逼近目标本征态。投影量子蒙特卡洛（PQMC）用虚时间投影筛选低能成分，有限投影长度下的结果依赖试探态。

| 模型 | ED 和 DMRG | PQMC、其他蒙特卡洛方法与交叉检验 |
|---|---|---|
| **三维 Ising，两味** | [固定总角动量 ED](19-ed-ising/) · [旋转对称性分块](20-ed-so3lver/) · [共形微扰与有限尺寸复现](26-spectroscopy/analysis/ising_cpt_public/) | [SO(3) 扇区求谱](04-so3-ritz/) · [辅助场](05-ising-af-gk/) · [随机级数](07-ising-series/) · [偶标量](08-ising-even/) · [分块 Lanczos](11-ising-block-lanczos/) |
| **三维 Ising，四味** | [小体系 ED](03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/ed.py) | [模型、传播与采样](03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/) · [与文献和 ED 对照](24-mc-development/ising/four-flavour/VALIDATION_FUZZY_ISING_3D.md) |
| **单锥手征 Ising，Gross–Neveu–Yukawa（GNY）** | [独立小体系 ED](03-ising-sphere/20261210-gny/ising_sphere_v2/ed.py) | [单锥模型](03-ising-sphere/20261210-gny/ising_sphere_v2/model.py) · [辅助场更新](03-ising-sphere/20261210-gny/ising_sphere_v2/sampler.py) · [时间步、相位与统计审查](24-mc-development/gny/VALIDATION_ARXIV_2611_37075.md) |
| **SO(5) 退禁闭量子临界点（DQCP）** | [最初 ED 复现](17-ed-fuzzy-sphere/20260901-dqcp/dqcp_reproduction/src/) · [Tcc 公开版](21-ed-tcc/20261112-152324-public/) · [DMRG v0.1–0.4](23-dmrg-development/) | [PQMC](01-so5-pqmc/) · [独立后端](02-so5-standalone/) · [同窗对照](12-so5-matched/) · [估计量](13-so5-estimators/) · [角距离与双副本](15-so5-angle/) · [论文数据再分析](27-mc-reanalysis/) |
| 相关的 O(5) 矢量模型 | [六味 ED](22-ed-o5-vector/) · [张量网络原型](24-mc-development/learning/worktrees/scale-worktree/dqcp_reproduction/o5_run/o5_dmrg_n11_prototype.jl) | [物理约定和阶段总结](26-spectroscopy/campaigns/research_reports_20261023/content/o5_vector.md) |

两味、四味和单锥模型的哈密顿量、轨道计数与可观测量不同。这里的 DMRG 开发主线针对 SO(5) DQCP。Ising 研究中从文献恢复的大尺寸矩阵乘积态数据有独立来源。本库未找到可单列的 Ising 或 GNY DMRG 求解器。

## 在本机做一次检查

在仓库根目录运行。第一条仅需 Python 3.10 以上标准库。其余命令建议使用独立 Python 环境。测试环境、预期输出和不覆盖的数值问题见[核验记录](VALIDATION.md)。

```sh
python -B tools/archive.py verify
python -m pip install numpy scipy sympy mpmath PyPDF2
python -B tools/check_models.py
python -B tools/replay_tables.py
```

`check_models.py` 默认运行 13 项小测试。可用 `python -B tools/check_models.py gny --full` 单独检查 GNY，也可用 `python -B tools/check_models.py --full` 跑三个测试模块的 35 项检查。`replay_tables.py` 从收录的表格复算 10 张派生表，再检查蒙特卡洛论文图中 128 个点的误差传播与合成算例。所有这些入口均无需集群账户。

## 按研究问题读文档

- **第一次接触模糊球**　先读[技术调研](24-mc-development/learning/fuzzy_sphere_技术调研报告.md)和[从单粒子轨道到多体谱](25-ed-development/exact-l/docs/DQCP初学者计算流程.md)。[ED 研究导航](25-ed-development/)把固定角动量、对称性、求解器和算符矩阵元连到具体代码。
- **怎样从随机样本读出谱**　[蒙特卡洛方法与历史反例](24-mc-development/)串联[基态投影](06-ising-ground/)、[行列式](09-ising-determinant/)、[转移矩阵](10-ising-transfer/)和[算符设计](14-so5-operators/)。[有限投影反例](24-mc-development/so5/dqcp_data/lqcd_methods_20261213/boundary_example.py)展示同一投影长度下不能唯一确定能隙的情形。
- **怎样降低 DMRG 成本**　[四态定标](23-dmrg-development/main/v0.4.0/docs/README.md)给出从哈密顿量到能隙比的过程。[联合约化与低秩推导](23-dmrg-development/theory/)保留假设、失败条件和待验证的估计。窄切口的速度不能直接换算为全程加速。
- **怎样比较尺寸和论文结果**　[谱学、初级算符和后裔识别](26-spectroscopy/)与[SO(5) 蒙特卡洛读图复核](27-mc-reanalysis/)分开记录。前者使用本征值、矩阵元和派生表，后者从公开论文图形重建数据，缺少原始逐链协方差。

[01–22 的 187 个阶段](TIMELINE.md)按方法与优化时间保存。23–27 补充源码、工作树、研发和物理预研究。两份来源清单合计 **19,600 个文件**，其中 [3,073 份文档和文本资料](index/documents.csv)可按模型、方法、标题检索，重复快照按路径分别计数。[恢复说明](ARCHIVE.md)解释如何重建 1,456 条部署路径和 58 份筛选后的 DMRG 快照。

> 历史分支包含参考谱、已揭盲结果、未收敛记录和被后续修订的方案。请勿把整个目录用作新盲测的输入。旧作业脚本可能提交计算或覆盖文件，请先检查参数和输出路径。完整原始链、检查点和运行环境不随库分发。

## 致谢、引用与联系

感谢为模糊球研究公开模型、方法、数据和程序的作者。[致谢与改编说明](ACKNOWLEDGMENTS.md)区分论文参考、代码改编和运行依赖。[100 条文献及对应研究位置](index/literature.md)可配合 [BibTeX](references.bib) 使用。本库原创代码和配套文档采用 [MIT 许可](LICENSE)，第三方材料按各自声明使用。

欢迎用中文或英文[联系我 @dantengs](https://github.com/dantengs)、[提出问题或建议](https://github.com/dantengs/fuzzy-sphere-research/issues/new)或[提交 Pull Request](https://github.com/dantengs/fuzzy-sphere-research/compare)。复现不一致、反例、负结果、文献与署名纠错都很有帮助。[参与指南](CONTRIBUTING.md)给出了适合复查的最小信息。

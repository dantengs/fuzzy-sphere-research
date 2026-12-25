# 从能级到物理量

[仓库首页](../README.md) · [ED 实现](../25-ed-development/) · [DMRG 主线](../23-dmrg-development/) · [复算表格](../tools/replay_tables.py)

这个目录回答三个问题。有限尺寸的本征态是什么？怎样给能隙定标？换了拟合窗口、态标签或输入约定，结论是否仍然成立？建议先读 [2026 年 10 月的阶段综述](campaigns/research_reports_20261023/content/overview.md) 和[五个方向的详细记录](campaigns/research_reports_20261023/AI_HANDOFF.md)，再查后续分支。旧报告只反映当时的可用证据。

## 两个可以直接复算的例子

在根目录装好 NumPy、SciPy 和 PyPDF2，执行 `python -B tools/replay_tables.py`。脚本只向新临时目录写入，回读后比较表头、行列、标签与数值。它不会拉取论文或运行求解器。

| 问题 | 已有输入与要运行的代码 | 能核对到哪一步 |
|---|---|---|
| 两味 Ising 的有限尺寸能谱怎样受横场修正？ | [共形微扰分析](analysis/ising_cpt_public/README.md) · [从论文图提取坐标](analysis/ising_cpt_public/extract.py) · [重算耦合及曲线](analysis/ising_cpt_public/cpt.py) | 用已提取的能谱、图 10 和 11 数据及算符乘积展开（OPE）数据复算 5 张表。原文图中部分大尺寸点来自矩阵乘积态。这里没有对应的本地 Ising 密度矩阵重整化群求解器。 |
| SO(5) 的同一组态在固定和逐尺寸变化的耦合下有什么区别？ | [基态观测表](analysis/so5_corr_1224/ED.csv) · [交点](analysis/so5_corr_1224/compare.py) · [定标表](analysis/cpt_1224/matched.csv) · [固定耦合分析](analysis/so5_corr_1224/dimensions/analyze.py) | 从 211 行基态观测量和谱表复算交点与四张维数表。插值、持出检验和外推分别记录。不能从这一步反推原本征态残差。 |

若想从 Ising 论文图重新读数，请在独立副本的 [ising_cpt_public](analysis/ising_cpt_public/) 中查看 [fetch_inputs.py](analysis/ising_cpt_public/fetch_inputs.py) 和 [sources.json](analysis/ising_cpt_public/sources.json)。只有输入与记录的哈希一致时才继续。原作者论文源码、图文件和 Mathematica 的外部数字表不随本库分发。`assess.py` 与 `validate.py` 会重写表格，运行前请保留原副本。

## SO(5) 的读数约定

[有限尺寸检验](analysis/cpt_1224/theory.md)中，$N$ 表示轨道数，$g=V/U$ 为配对项相对密度项的强度。用物理能量写出 $D_i=E_i-E_0$，用守恒流 $J$ 定标后得到无量纲比值

$$Y_i(N,g)=2D_i/D_J,\qquad F(N,g)=Y_T-3.$$

应力张量 $T$ 与内部对称无迹张量 $t$ 对应不同的量子数。某些历史表的 `Delta_T` 记录小写 $t$，`Delta_stress` 才对应大写 $T$。求 $F=0$ 得到逐尺寸调谐条件，沿这条路径得到的 $Y_T=3$ 不能再充当独立的符合证据。对照[逐尺寸耦合探索](analysis/ed_g_1223/)、[固定耦合比较](analysis/ed_fixed_g_1224/)、[维数变化](analysis/so5_corr_1224/dimensions/)和[迁移 Ising 微扰方法的检验](analysis/so5_corr_1224/dimensions/ising_transfer/)。

## 历史流程与反例

| 研究步骤 | 入口 | 核查重点 |
|---|---|---|
| 原始谱和跃迁矩阵 | [Tcc 生产方法](analysis/METHODS_production_Tcc_v027_20261027.md) · [独立审查](campaigns/DQCP_audit_Nle12_20261101/REPORT.md) · [重审脚本](campaigns/DQCP_audit_Nle12_20261101/scripts/) | 选定角动量、内部表示及离散对称性，核对本征矢规范和同一态的多份拷贝。 |
| 初级算符与后裔 | [早期约定](analysis/blind_pd_pipeline/docs/CONVENTION_v3.md) · [阈值理由](analysis/THRESHOLDS_rationale_blindpd_20261102.md) · [双阈值对照](campaigns/N12_blind_dual_gate_20261025/REPORT.md) · [v0.5.1 修订](analysis/blind_pd_pipeline_v0.5.1_20261102/docs/CHANGES_v0.5.1.md) · [v0.6.0](pure/blind_pd_pipeline_v0.6.0_pureblind/) | 比较父态候选和后裔空间投影。先看每个版本的约定、冻结顺序与缺态检查。[历史分析](pure/RESULT.md)已含答案。 |
| OPE 与归一化 | [矩阵元审查](campaigns/N12_phiphiJ_blind_20261106/) · [转换核查](conventions/ope_conversion_audit_20261108/) · [归一化](conventions/normalization_conventions_20261108/) · [响应推导](analysis/so5_corr_1224/dimensions/bootstrap_overlap_1224/OPE.md) | 对比不同插入方式时记录相位、群论系数及空间张量规范。 |
| 论文图表与不完整数据 | [复现清单](campaigns/paper2306_all_figures_20261023/README_全部图表与数据缺口.md) · [缺失项](campaigns/paper2306_all_figures_20261023/MISSING_DATA.md) · [历史外推复审](campaigns/Nle11_systematic_extrapolation_20261023/REVIEW.md) | 区分从论文恢复的点、本地直接求解和模型预测。 |
| 扩大体系 | [N=13、14 的维数与资源](campaigns/N13_N14_vst_resource_estimate_20261023/REPORT.md) · [ED 与自举的约束](analysis/so5_corr_1224/dimensions/bootstrap_overlap_1224/) | 资源估计依赖实现和扇区。自举候选、有限尺寸插值、连续极限外推需要分别报告。 |

`bridge/` 保存旧部署中未重复的源文件和补丁。`campaigns/` 保存研究批次及当时的核验方案。`conventions/` 是谱学与共形自举对照的代码和推导。它们可能需要旧目录结构、外部输入或未收录的中间结果。历史交接中的作业、文件操作和账户说明不适用于当前机器。

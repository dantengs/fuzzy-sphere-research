# 公开模糊球数据与固定试探空间的比较

本比较由用户指出差异后提出，比较的是已公开的确定性研究。它不参与主计算、原始参考或[额外截断检验](../boundary/design.md)的输入。只读论文数据仓库指定的模糊球能量与定标表。禁止读历史蒙卡、bootstrap 拟合数据或用比较后的数值调参。此前已读取原论文关于方向的定性描述、模型和定标约定、表头、尺寸和耦合字段，尚未读出指定表的能量或维数。

## 数据与对照

- [Li 与 Shen 的论文](https://arxiv.org/pdf/2611.20214#page=24)图 6(b) 对固定 g 的每个 N 使用自己的守恒流能隙。原始数值采用[公开归档](https://github.com/dantengs/dqcp-vst-mixing-data/tree/23c48b178b922accdf74025448b09fde3d67c31f)中 fuzzy_sphere/raw/scans/fixed_g_singlet_energies.csv。核对 comparison/fixed_coupling_singlet.csv 的每个值，另核对 comparison/singlet_tuned.csv。代码依据[单侧配对定义](https://github.com/dantengs/fuzzysphere-dqcp/blob/afd8620fa28f09472714c0b8b0c2ffccc13ca61f/src/model.jl#L28-L64)。资料按作者 CC BY 4.0 使用，表格来自所引版本的数值归档，本站手算和差值属本次核查。文中数值档案 DOI 为 [10.5281/zenodo.24073249](https://doi.org/10.5281/zenodo.24073249)，这里直接固定 Git 版本。
- N 从 5 至 12。先逐个复算全部 20 个固定耦合及完整调谐序列，g=1 为本次唯一同点对照。调谐的 g*(N) 单列，不将其或其它耦合的能级与 g=1 混用。若原始表与展示表的维数差超过 1e−7 须显式标记。文中 S 只指已搜索的内部与空间单态、宇称和交换均偶扇区最低非真空态，未穷尽未搜索的扇区。
- 两边均以各自的 E0、ES、EJ 定义 s = ES − E0、j = EJ − E0 和 2s/j。输出每个绝对能量的差、两条能隙差和维数差。用恒等式 Δvar − Δref = 2(svar − sref)/jvar − Δref (jvar − jref)/jvar 分开报告两个来源。绝对能量的比较依赖相同的零点和单位，另核对小球判别常量偏移、单位和耦合问题。保留原始低态标记，不使用不带 T 的固定耦合能量表伪造 T 定标。受限空间取首套求和、第八层、阈值 1e−8。公开能量和定标值不能进入任何求解器。
- [Zhou 等原论文](https://arxiv.org/pdf/2306.16435)采用的维数定标、配对矩阵与耦合符号需另查。单独核查其报告的尺寸趋势和使用的算符。若固定 g 原始数值没有足够精度，只给定性对比，不以曲线数字取代原始测量。

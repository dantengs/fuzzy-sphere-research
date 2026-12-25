# 致谢、代码来源与论文

感谢周正（Zheng Zhou）、FuzzifiED 的贡献者、Virgil V. Baran 以及下列论文和开源软件的作者。他们公开的模型、数值方法、示例和实现，使模糊球上不同求解器的比较成为可能。引用本库中的具体方法时，请同时引用对应的原始工作。

[返回目录](README.md) · [100 条文献的 BibTeX](references.bib) · [原始版本和文件校验值](index/files.csv)

## 直接使用、改编或随库保存的代码

| 来源 | 具体使用方式 | 归档证据与许可 |
|---|---|---|
| Zheng Zhou 与 [FuzzifiED.jl 贡献者](https://github.com/FuzzifiED/FuzzifiED.jl) | 用于构造模糊球基底、相互作用、量子数和独立 ED。早期 SO(5) 复现沿用 1.3.0 示例。后续 Ising 与 Tcc 使用 [2.0.1 对应的版本](https://github.com/FuzzifiED/FuzzifiED.jl/tree/877d1403f97a7044645af48df5caa8cd0e211a8a)。 | [原始 SO(5) 示例](20-ed-so3lver/20260923-0000-upstream/FuzzifiED.jl/examples/so3lver/so5_dqcp_spectrum.jl) · [原始 Ising 示例](20-ed-so3lver/20260923-0000-upstream/FuzzifiED.jl/examples/ising_full_spectrum.jl) · [MIT](20-ed-so3lver/20260923-0000-upstream/FuzzifiED.jl/LICENSE) · [软件论文](https://arxiv.org/abs/2503.00100) |
| [dantengs/fuzzysphere-dqcp](https://github.com/dantengs/fuzzysphere-dqcp/tree/afd8620fa28f09472714c0b8b0c2ffccc13ca61f) | Tcc 的 2+2 分段构造遵循 FuzzifiED 的 SO(5) 示例。模型密度项、配对项符号和计数是本库 PQMC 与 ED 一致性审查的依据。Tcc 替换了 FuzzifiED 2.0.1 的一个文件。 | [模型](21-ed-tcc/20261112-152324-public/src/model.jl) · [补丁及上游许可](21-ed-tcc/20261112-152324-public/deps/FuzzifiED-2.0.1/) · [Tcc MIT](21-ed-tcc/20261112-152324-public/LICENSE) · [原贡献说明](21-ed-tcc/20261112-152324-public/AUTHORS.md) |
| Virgil V. Baran 的 [FuzzySphereLDiag.jl](https://github.com/virgilb91/FuzzySphereLDiag.jl) | Exact-L 的 J 耦合基底与通道划分。两版 Ising 都调用此包，第二版并行扇区构造还改编了 JScheme 的实现。本地对照记录指向提交 `b40b0a8`。 | [上游源码](19-ed-ising/20260922-baran/FuzzySphereLDiag/src/) · [ParallelSector.jl](19-ed-ising/20260923-1113-ising_v0.0.2/ising_v0.0.2/src/ParallelSector.jl) · [MIT](19-ed-ising/20260922-baran/FuzzySphereLDiag/LICENSE) · [论文](https://arxiv.org/abs/2609.11675) |
| Jutho Haegeman 与 [KrylovKit.jl 贡献者](https://github.com/Jutho/KrylovKit.jl) | Zhou v0.0.4 的锁定 Lanczos 修复基于本地记录的 FuzzifiED/KrylovKit 分支 `677d610`。该旧分支仅按本地记录标识。常规 KrylovKit 也用于 Tcc 和早期 DMRG。 | [修订源码及补丁](20-ed-so3lver/20261006-014811-zhou_v0.0.4/Zhou_v0.0.4/solver/) · [MIT](20-ed-so3lver/20261006-014811-zhou_v0.0.4/notices/KrylovKit/LICENSE.md) |
| [NumPy](https://github.com/numpy/numpy)、[Numba](https://github.com/numba/numba)、Melissa O’Neill 的 PCG 及相关贡献者 | 独立后端的正态随机数表经 Numba 0.68.1 移植自 NumPy，位布局与 NumPy 对齐。Ising 独立 C++ 版还链接 NumPy 的随机数库与 OpenSSL。 | [上游常数表](https://github.com/numpy/numpy/blob/caccd283941b0bade7b71056138ded5379b1625f/numpy/random/src/distributions/ziggurat_constants.h) · [后端原始声明](02-so5-standalone/20261213-1402-singlet/backend/RNG_LICENSES.md) · [Ising 授权文件](07-ising-series/20261221-1116-standalone/coordination/licenses/) |

原 Tcc 仓库在 [AUTHORS.md](https://github.com/dantengs/fuzzysphere-dqcp/blob/afd8620fa28f09472714c0b8b0c2ffccc13ca61f/AUTHORS.md) 中将开发工作归于 ChatGPT（含 Codex）与 Claude Code，并列出了各自负责的模块。该说明适用于对应的 Tcc 版本。此次归档由 Codex 协助完成。目录中的 Zhou、zw、alpha、beta 和 Tcc 等名称沿用本地研发记录，不能据此推断论文作者编写了本地分支。

## 模型和物理约定

| 本库中的工作 | 论文与作者 | 使用范围 |
|---|---|---|
| [两味 Ising](08-ising-even/) | Wei Zhu、Chao Han、Emilie Huffman、Johannes S. Hofmann、Yin-Chen He，[模糊球正则化与态算符对应](https://arxiv.org/abs/2210.13482v3) | 物理模型和对称性。具体赝势、场强和能量零点见[本地约定](07-ising-series/20261221-0157-vector/coordination/ONEGAP_CONTRACT.md)。 |
| [四味 Ising](03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/model.py) | Johannes S. Hofmann、Florian Goth、Wei Zhu、Yin-Chen He、Emilie Huffman，[球面三维 Ising 蒙特卡洛](https://doi.org/10.21468/SciPostPhysCore.7.2.028)，SciPost Phys. Core **7**, 028 (2024) | 四味模型与多极矩。更正旧验证说明中的作者与刊号，另见[预印本](https://arxiv.org/abs/2310.19880)。 |
| [单锥手征 Ising GNY](03-ising-sphere/20261210-gny/ising_sphere_v2/model.py) | Yuan Da Liao、Zi Yang Meng，[单锥球面量子蒙特卡洛](https://arxiv.org/abs/2611.37075v1) | 球面 Dirac 模型、逐层提议与 QR 正交分解稳定化。根据论文实现，未发现直接导入作者模拟程序的记录。 |
| [SO(5) DQCP 的 ED](17-ed-fuzzy-sphere/) | Zheng Zhou、Liangdong Hu、W. Zhu、Yin-Chen He，[模糊球上的 SO(5) 退禁闭相变](https://arxiv.org/abs/2306.16435)。Zheng Zhou、Yin-Chen He，[SO(3) 旋转对称性分辨的 ED](https://arxiv.org/abs/2609.35960) | 模型、耦合调谐与谱分类，以及后续 SO(3)lver 算法。 |
| [SO(5) 蒙特卡洛](01-so5-pqmc/) | Yuan Da Liao、Bin-Bin Chen、Junchen Rong、Fakher F. Assaad、Lukas Janssen、Zi Yang Meng，[SO(5) 非线性 σ 模型的数值研究](https://arxiv.org/abs/2605.03700v2) | 有限温行列式蒙特卡洛的通道分解和对称性参考。本项目使用基态投影时需另行检查系综和投影收敛。 |
| [单态和电流的提取](15-so5-angle/) | Zhijin Li、Tinghong Shen，[SO(5) 谱学与共形自举](https://arxiv.org/abs/2611.20214)。Liangdong Hu、Yin-Chen He、W. Zhu，[模糊球上的算符乘积展开系数](https://arxiv.org/abs/2303.08844) | 扇区、算符构造、角距离与归一化的物理依据。Lidia Stocker、Emilie Huffman、Johannes S. Hofmann 的[研究](https://arxiv.org/abs/2612.27410)用于解释研究背景。 |
| [O(5) 矢量模型](22-ed-o5-vector/) | Wenhan Guo、Zheng Zhou、Tzu-Chieh Wei、Yin-Chen He，[模糊球上的 O(N) 模型](https://arxiv.org/abs/2512.02234) | O(5) 推广。早期参考标度维数见 Martin Hasenbusch [O(N) 研究](https://arxiv.org/abs/2112.03783)与 Claudio Bonati、Ivan Soler Calero [O(5) 多临界性研究](https://arxiv.org/abs/2505.03446)。 |

## 数值方法与对照文献

- **共形生成元与后裔判别。** Giulia Fardelli、A. Liam Fitzpatrick、Emanuel Katz 的[红外生成元构造](https://arxiv.org/abs/2409.02998)和[算符乘积系数改进](https://arxiv.org/abs/2602.04958)，Ruihua Fan 的[生成元构造说明](https://arxiv.org/abs/2409.08257)，以及 Rolando Ramirez Camasca、Xiang Li、Ting-Chun Lin、John McGreevy 的[共形代数重建](https://arxiv.org/abs/2611.03817)。具体用途见 [Tcc 原说明](21-ed-tcc/20261112-152324-public/README.md#acknowledgements)。
- **扇区投影和非正交基。** Hao Shi、Shiwei Zhang 的[对称性投影](https://arxiv.org/abs/1307.2147)，Abhishek Karna、Hansen S. Wu、Shailesh Chandrasekharan、Ribhu K. Kaul 的[投影密度矩阵抽样](https://arxiv.org/abs/2511.19209)，Hugh G. A. Burton 的[非正交 Wick 收缩](https://arxiv.org/abs/2101.10944)。表示论与径向量子化参考 Anton Nazarov、Olga Postnova、Travis Scrimshaw 的[斜 Howe 对偶](https://arxiv.org/abs/2111.12426)和 David Simmons-Duffin 的[讲义](https://arxiv.org/abs/1602.07982)。
- **谱提取与误差。** Benoit Blossier 等的[广义本征值方法](https://arxiv.org/abs/0902.1265)，Matthias Fischer 等的[时间移位及矩阵束方法](https://arxiv.org/abs/2004.10472)，Daniel C. Hackett、Michael L. Wagman 的[分块 Lanczos 方法](https://arxiv.org/abs/2412.04444)。双副本估计参考 Martin Hasenbusch 对[经典模型连通关联的降噪思想](https://arxiv.org/abs/1512.02491)，重尾诊断参考 Hao Shi、Shiwei Zhang 的[费米子量子蒙特卡洛方差研究](https://arxiv.org/abs/1511.04084)。
- **配对代数与算法参考。** Y. Lei、Y. Lu、Y. M. Zhao 的[配对矩阵表示](https://arxiv.org/abs/2011.05077)和 Rok Žitko 的 [SNEG](https://github.com/rokzitko/sneg) 支持早期符号推导。Emilie Huffman、Zheng Zhou、Yin-Chen He、Johannes S. Hofmann 的[球面研究](https://arxiv.org/abs/2602.11255)以及 [ALF](https://github.com/ALF-QMC/ALF) 的格林函数稳定化与力计算用于方法对照。引用依据见[早期源码核查](01-so5-pqmc/20261212-production/so5_sphere_qmc/SOURCES.md)，没有找到本地求解器直接链接 ALF 的证据。
- **张量网络。** Arjun Dey、Loic Herviou、Christopher Mudry、Slava Rychkov、Andreas Martin Läuchli 的[模糊球 ED 与矩阵乘积态工作](https://arxiv.org/abs/2604.18705)和[相关微扰论笔记本](https://github.com/Slava-Rychkov/conformal-perturbation-theory-for-fuzzy-sphere)提供方法参考。Jin-Xiang Hao、Zheng Zhu、Yang Qi 的[多目标 DMRG](https://arxiv.org/abs/2601.18648)用于后续路线讨论，未计为本地 v0.2.0 已实现功能。

## 其他直接依赖

[DMRG](16-dmrg/) 的 Julia 版本使用 [ITensors.jl](https://github.com/ITensor/ITensors.jl) 与 [ITensorMPS.jl](https://github.com/ITensor/ITensorMPS.jl)，引用 Matthew Fishman、Steven R. White、E. Miles Stoudenmire 的 [ITensor 论文](https://doi.org/10.21468/SciPostPhysCodeb.4)。Python 版本使用 [block2 / pyblock2](https://github.com/block-hczhai/block2-preview)，引用 Huanchen Zhai 等的 [Block2 论文](https://doi.org/10.1063/5.0180424)。各版本许可证见项目原文及 [block2 发布信息](https://pypi.org/project/block2/0.5.4/)。

数值与构建依赖随版本变化，包括 [Julia](https://github.com/JuliaLang/julia)、[Arpack.jl](https://github.com/JuliaLinearAlgebra/Arpack.jl)、[CPython](https://github.com/python/cpython)、[SciPy](https://github.com/scipy/scipy)、[SymPy](https://github.com/sympy/sympy)、[mpmath](https://github.com/mpmath/mpmath)、[PyTorch](https://github.com/pytorch/pytorch)、[OpenBLAS](https://github.com/OpenMathLib/OpenBLAS)、[OpenSSL](https://github.com/openssl/openssl)、[Matplotlib](https://github.com/matplotlib/matplotlib) 和 [CUDA.jl](https://github.com/JuliaGPU/CUDA.jl)。请按对应阶段的项目文件、构建脚本和锁定版本使用。第三方代码保留各自许可和著作权说明。


## 后续开发、研究笔记与数据来源

完整作者表、题名和可定位的本地引用见[文献索引](index/literature.md)。这里列出后续研究中尤其有用的几条联系。

- **DMRG 与对称性。** 感谢 Bin-Bin Chen、Xu Zhang、Yuxuan Wang、Kai Sun 和 Zi Yang Meng 的[球面相图研究](https://arxiv.org/abs/2307.05307)，以及 Bin-Bin Chen、Xu Zhang 和 Zi Yang Meng 的[涌现共形对称性工作](https://arxiv.org/abs/2405.04470)。Andreas Weichselbaum 的 [QSpace](https://arxiv.org/abs/2405.06632) 是非阿贝尔张量表示的研究参考。[v0.3.0 的独立 ED 对照](23-dmrg-development/main/v0.3.0/scripts/reference.jl)改编 FuzzifiED 示例，文件头保留原作者 MIT 声明。相关开源讨论也感谢 [mankai-chow/fuzzy_sphere_dmrg](https://github.com/mankai-chow/fuzzy_sphere_dmrg) 的作者。
- **Ising 能谱与共形微扰。** Andreas M. Läuchli、Loïc Herviou、Patrick H. Wilhelm、Slava Rychkov 的[论文](https://arxiv.org/abs/2504.00842)提供图 8、10、11 的对照。Bing-Xin Lao、Slava Rychkov 的[解析工作](https://arxiv.org/abs/2307.02540)提供后裔因子。David Simmons-Duffin 的[Ising 数据](https://arxiv.org/abs/1612.08471)以及 Fardelli、Fitzpatrick、Katz 的[附带数据](https://arxiv.org/abs/2602.04958)用于 OPE 对照。提取方法和近似程度见[本地说明](26-spectroscopy/analysis/ising_cpt_public/README.md)。感谢 Yin-Chen He 的[场平滑与球面截断研究](https://arxiv.org/abs/2612.37773v1)，本库提供[原创推导和导读](24-mc-development/learning/outputs/arxiv_2612_37773/paper.md)。
- **MC 统计与交叉审查。** 感谢 Olivier Ledoit、Michael Wolf 的[协方差收缩估计](https://arxiv.org/abs/1207.5322)和 William Detmold、Michael G. Endres 的[信噪比研究](https://arxiv.org/abs/1409.5667)。[格点关联函数方法笔记](24-mc-development/so5/dqcp_data/lqcd_methods_20261213/README.md)逐项注明文献与向本问题迁移时的限制。尤其感谢 Lidia Stocker、Emilie Huffman、Johannes S. Hofmann 的[论文](https://arxiv.org/abs/2612.27410v1)及 Zhijin Li、Tinghong Shen 的[论文](https://arxiv.org/abs/2611.20214v1)。[独立重分析](27-mc-reanalysis/)从公开图表重建数据，读图误差、模型选择和解读由本库负责。
- **软件与本地改编。** [分块算符补丁](25-ed-development/exact-l/tile_segment_n11/seg_operator_tile.patch)与[诊断函数](25-ed-development/exact-l/review/lockedlanczos_audit_20261001/instrumented_function.jl)分别沿用 FuzzifiED 和 KrylovKit 的实现，[所附原始许可](25-ed-development/licenses/)随代码保留。感谢 [Tomli](https://github.com/hukkin/tomli)、[pybind11](https://github.com/pybind/pybind11)、[PyPDF2 / pypdf](https://github.com/py-pdf/pypdf)、[PyMuPDF](https://github.com/pymupdf/PyMuPDF) 和 [SciencePlots](https://github.com/garrettj403/SciencePlots) 作者与贡献者。部分旧脚本依赖这些软件，使用时请遵循相应版本许可。
- **研究与整理过程。** 历史开发曾使用 ChatGPT、Codex、Claude Code、Gemini 和其他辅助工具。原有署名和方法记录按分支保留，本次整理由 Codex 协助。工具之间的一致不算独立实验重复。感谢 [Gitleaks](https://github.com/gitleaks/gitleaks) 贡献者提供发布检查工具。欢迎指出引用遗漏、对照偏差和需要修正的实现。

## 开源和引用

本库原创代码和配套文档采用根目录的 [MIT 许可](LICENSE)。第三方源码、补丁中保留的上游部分、软件随附材料及外部数据各自适用原许可和署名要求。根许可不替代这些声明，也不为原论文、作者图件或外部数据另行授权。本文列出的作者没有为本地改编、再分析或结论背书。

使用本库时，请引用对应的模型论文、实际用到的算法与软件论文，并注明 [dantengs/fuzzy-sphere-research](https://github.com/dantengs/fuzzy-sphere-research) 的提交号、路径和本地修改。文献提及范围包括预研究和背景参考，不代表实现已采用论文的全部算法。

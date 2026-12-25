# 概念图、解析 RG 图和群论表

本目录交付 Figure 1 全部概念面板、Figure 2 全部解析面板及 Table IV。它们均为独立绘制/计算，不含论文经验数据、描点结果或我们的 ED 数据。其他数值图表的资料需求见 `SOURCE_MAP.md` 和 `paper_inventory.json`。

## 实际交付

| 内容 | 主文件 stem | 状态 | 数据文件 |
|---|---|---|---|
| Figure 1a,1b i-iii | `Figure01_conceptual` | 完整概念重绘 | `Figure01_parameters.json` |
| Figure 2a-d | `Figure02_analytical` | 完整 leading-order 解析重绘 | `Figure02_parameters.json`, `Figure02_curves.csv`, `Figure02_flow_arrows.csv` |
| Table IV | `TableIV_group_theory_EqA2` | 完整独立群论重建，采用 Eq.(A2) 的明确 X1/X2 定义，附原表约定对照 | `TableIV_group_theory.csv`, `TableIV_all_weights.csv`, `TableIV_derivation_and_comparison.json` |

每个 stem 均有 PDF、SVG、300-DPI PNG。Figure 1/2 为 7.1-inch 宽；Table IV 为 7.6-inch 宽。字体为 STIXGeneral/STIX，PDF 嵌入 TrueType 字体，SVG 留可编辑文字。输出尺寸、包版本和 SHA-256 在 `theory_manifest.json`；PDF 页面尺寸与字体检测在 `pdf_metadata_QA.json`。

## Figure 1

球面中心通量为 $4\pi s$，LLL 有 $N_{\rm orb}=2s+1$ 个轨道。虚线是几何纬线示意。右侧示意全局味数参数 $N$ 改变时，排斥 CFT 固定点 B 与吸引 CFT 固定点 C 合并为 D，再成为复共轭固定点 $Z_\pm$。空心 A 为对称破缺的非 CFT 固定点；实心点为 CFT 固定点。各点的示意坐标不带数值意义。

替代文本：左侧是含中心磁单极的球面和 LLL 标记；右侧三条 RG 流分别展示两个真实 CFT 固定点、合并点、复共轭点及其附近缓慢流动区。

## Figure 2

令 $t=\log(R/R_0)$，$\alpha=1$ 仅固定耦合坐标的尺度。Pseudo-criticality 的 $y=.2$、真实固定点模型的 $x=.5$ 来自原文示例；初始条件是本次明示选取的解析参数，不从图像反推。

$$q(t)=\tan[\arctan q_0-.2t],\quad q=\lambda/y,$$
$$\tilde q(t)=\frac{q_0+\tanh(.5t)}{1+q_0\tanh(.5t)},\quad \tilde q=\lambda/x,$$
$$\Delta_S=3+2\alpha\lambda.$$

这两式直接满足原文 Eq.(13),(17) 的 beta functions，避免 Eq.(18),(19) 之后 $R_c$ 排版中的不一致。采用 $R/R_0\in[.2,5]$，各501个对数等距点；pseudo $q_0=(-1,-.5,0,.5,1)$，real $q_0=(-1.1,-.55,0,.55,1.1)$。上方箭头精确标出 $R/R_0=.5,2$ 时的位置和方向。颜色表示初值；这里没有按 $N_{\rm orb}$ 编码的数据。

独立中心差分验证的最大 beta-function 绝对残差小于 $6.8\times10^{-11}$；初始条件误差小于 $1.2\times10^{-16}$；真实固定点 $q=\pm1$ 稳定性恒等式误差为0。所有绘制值有限，pseudo 曲线均随 $\log R$ 严格下降。误差只用于验证解析公式的实现，不是物理误差棒。

替代文本：上排对比复平面和实轴固定点的流向；下排的 singlet 维数在 pseudo 模型中一致下降，在真实固定点模型中按初始位置分别接近吸引点或离开排斥点。

## Table IV：独立计算与原表约定问题

从 Sp(2) fundamental 的 Cartan 权重 $(1,0),(0,1),(-1,0),(0,-1)$ 构造 $V=\wedge^2_0\mathbf4$，得到 SO(5) 向量。以此计算各 representation character：

| irrep | character 构造 |
|---|---|
| 1,5,10 | $1,V,\wedge^2V$ |
| 14,30,55 | $\mathrm{Sym}^2V-1,\mathrm{Sym}^3V-V,\mathrm{Sym}^4V-\mathrm{Sym}^2V$ |
| 35 | $V\otimes\wedge^2V-\wedge^2V-V$ |
| 35′ | $\mathrm{Sym}^2(\wedge^2V)-\mathrm{Sym}^2V-V$ |

对每个 monomial basis 跟踪权重与 X1、X2 的 signed-permutation action，精确求零权重空间中 $1,X_1,X_2,X_1X_2$ 的迹。联合 eigenspace multiplicity 由四元投影算符得到。Young row lengths $(l_1,l_2)$ 给出

$$\dim=\frac{(2l_1+3)(2l_2+1)(l_1-l_2+1)(l_1+l_2+2)}6,$$
$$C_2=\frac{l_1(l_1+3)+l_2(l_2+1)}2.$$

全部8个 irrep 的维数、Cartan multiplicities 与原表一致。按 Eq.(A2) 构造的联合 X1/X2 multiplicities，在全局交换 X1、X2 后与原表所有行吻合。具体核对：对 zero-weight vector bilinear $\gamma=\mathrm{diag}(1,-1,1,-1)$，$J^\dagger\gamma J=+\gamma$，而 flavor swap 给 $-\gamma$。因此 Eq.(A2) 下为 $(X_1,X_2)=(+,-)$，原表列于 $(-,+)$。输出表采用 Eq.(A2) 的明确作用定义，JSON 保存逐行对照；此处只陈述约定对应关系，不推断作者的标注意图。

替代文本：群论表列出8种 SO(5)/Sp(2) irreps 的 Young diagrams、Casimir、9个 Cartan sector 的 multiplicities，以及零权重空间的4个 X1/X2 联合 eigenspaces；空白为0，CSV 明列0。

## 复现与 QA

使用系统 Python 执行 `recreate_theory.py`；需要 NumPy、Matplotlib、scienceplots、Pillow，读取上级 `paper_style.py`。源 PDF 核对与文字提取脚本为 `verify_paper_source.py`，使用含 pypdf 的 bundled Python。

已检查各 PNG 和从实际 PDF 重渲染的预览：字体、面板标记、图例/模型标签、表格列和 Young diagrams 清晰，未发现裁切。PNG alpha 均为完全不透明；PDF 均为单页并嵌入 STIX 字体。本分支不需要额外数值数据；它不能补足 Fig.3-9 和 Tables I-III/V-VI 的经验数据缺项。未提交新集群任务，未改动原始文件。

方法来源：[原论文 v3](https://arxiv.org/pdf/2306.16435v3)。可视化审核采用 scientific-visualization skill 的证据/变换/输出分层及导出核对流程；软件方法引用已写入 manifest：Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026), *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*, [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065)，当前记录 v2 于2026-10-23核对。

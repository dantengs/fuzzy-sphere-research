# arXiv:2306.16435v3 图表来源核对

论文：Z. Zhou, L. Hu, W. Zhu, Y.-C. He, *The SO(5) Deconfined Phase Transition under the Fuzzy Sphere Microscope: Approximate Conformal Symmetry, Pseudo-Criticality, and Operator Spectrum*。以 [arXiv 明确版本 v3](https://arxiv.org/pdf/2306.16435v3) 为准，版本日期 2024-01-28；期刊记录 Phys. Rev. X **14**, 021044 (2024)。核对时间 2026-10-23。

本机原 PDF 与本目录新下载的 v3 PDF 字节完全相同：SHA-256 `76e1516018ea597f24b85264c1d2be481eba0b918e3bf88f8bf9fe7abe7d048b`；1,415,262 bytes；19 页；每页 612 × 792 pt（US Letter）。当前 arXiv HTML 摘要写 23 primaries/76 descendants，v3 PDF 摘要仍写 19/82；PDF 正文第8页和 Table VI 实际 P/D 标签逐行计数均为 23/76。此项属于原文内部版本遗留。

共 9 幅图、6 张表。按字母主面板计 29 个图面板；再拆分 Figure 1b 的三种 RG 情形则为 31 个。以下是需求清单，不表示我们的数值数据已覆盖；覆盖由各数据分支单独审核。

| 原编号 | PDF页 | 原图内容 | 重绘需要的本工作量/解析定义 |
|---|---:|---|---|
| Fig.1a | 3 | 球面最低 Landau level 与中心磁单极 | 纯几何示意：通量 4πs，Norb=2s+1；Eq.(6),(9)。无需 ED 数据。 |
| Fig.1b i-iii | 3 | 真实固定点合并并移入复平面的 RG 情形 | 纯概念图；A 对称破缺、B 排斥 CFT、C 吸引 CFT，合并 D，复固定点 Z±；N 为味数推广参数，与 Norb 不同。 |
| Fig.2a,b | 5 | 复/实固定点的一维 RG 流 | Eq.(13),(17)：β=−α(λ²+y²) 或 −α(λ²−x²)。原图示例 αy=.2, αx=.5；箭头由 R/R0=.5 到2。 |
| Fig.2c,d | 5 | 最低 singlet 的解析尺寸漂移 | Eq.(15)-(19)，ΔS=3+2αλ；多组 λ0 为明确选择的模型初值；对数 R/R0。无需 ED 数据。 |
| Fig.3a,b,c | 7 | 秩序参数和提取的 Δφ | Eq.(22)：m_i=Norb⁻¹Σc†γ_i c；a:〈m²〉Norb^.5；b:〈φ|m|0〉Norb^.25；c: 跨 N 拟合〈m²〉∝N^−Δφ 与振幅∝N^−Δφ/2。原范围 N=5-10，g=V/U约0-2。必须有同一归一化的 ground-state 二阶矩/转移矩阵元。 |
| Fig.4a,b,c | 8 | φ、Jμ、SO(5) rank-2 scalar T 的 conformal towers | 每 N 在 stress tensor Δ𝒯=3 条件下取 g；Δ=2(E−E0)/(EJ−E0)；需 spin/parity/irrep 和 primary/descendant 身份，参考整数间隔只作解析辅助。 |
| Fig.5a,b,c,d | 8 | stress、curl J、φ 的一/二阶导数与原态之差 | 跨 g,N 的同一谱；a Δ𝒯，b Δε∂J，c Δ∂φ−Δφ，d Δ∂∂φ−Δφ；统一 J=2 定标；理论参考3,3,1,2。 |
| Fig.6a,b | 9 | 最低 parity-even singlet S 对 g、N 的漂移 | 同一 g,N 的 E0,EJ,ES，J=2 定标；b 对数 N。原图 b 取 g=.3,.7,1,1.5,3,10。 |
| Fig.7a,b,c,d | 10 | φ、scalar T、6π/8π monopole 对 g 的漂移 | 各 g,N 的 φ(0,−,5)、T(0,+,14)、M6π(0,−,30)、M8π(0,+,55) 身份和能隙，J=2 定标。原范围 N5-10，g约.5-2。 |
| Fig.8a,b,c,d | 10 | Fig.7 数据对 running λ 的 collapse | 必须重拟合我们的 Fig.7 数据：Eq.(23),(24) λ=C1(1+C2g)/(1+C3g)−.5αy²lnN，ΔΦ=ΔΦ0+fΦΦSλ。共享 running λ；固定 affine freedom；原图零点以 N10 stress=3 定义。记录拟合范围、权重、残差、参数及退化，不能移植论文拟合值。 |
| Fig.9a | 11 | dimensionless vector two-point function | Eq.(29) 的同一 vector density ground-state 二点函数，除以角平均 0↔φ 转移振幅的模平方；N5-9，θ12约0-2π；解析参考[2sin(θ/2)]^−2Δφ。Caption/III F未明确给g，不能擅自认作.9或stress-tuned，必须明确记录本工作实际g。无相关函数时不可用谱或纯理论曲线替代本工作曲线。 |
| Fig.9b | 11 | antipodal/integral Δφ 及外推 | 从9a同一归一化 CV(π) 和球面积分，Eq.(30),(31)；原图共用1/√N横轴，antipodal领先误差1/√N、integral领先误差1/N，拟合时分别说明。原图g同样未在caption/III F明确。 |
| Fig.9c | 11 | 四个 φφX OPE 系数的1/N外推 | 相同规范和归一化的 fφφTscalar、fφφJ、fφφS、fφφ𝒯，单位二点函数 convention；Eq.(32), App.C；图和表III共享我们自己的外推。Caption/III F未明确给g，本工作应报告其实际耦合/路径。 |
| Table I | 9 | ΔS(g,N) 网格 | 与 Fig.6 同源；原 g=.3,.7,.9,1,1.5,3,10；N5-10，J=2。 |
| Table II | 9 | 低 lying primaries 的量子数和尺寸谱 | 同 Fig.4，每 N 的 stress=3 调参点和被验证的 primary 身份；原 N6-10。不得把原始生产态自动当 primary。 |
| Table III | 12 | 四个外推 OPE 系数和线性拟合误差 | 与 Fig.9c 同源；需本工作各 N、拟合窗口与误差定义。 |
| Table IV | 15 | 群论对照表 | 理论量：SO(5)/Sp(2) irrep 1,5,10,14,30,35,35′,55 的 Young diagrams、C2、Cartan 权重及(0,0,X1,X2) multiplicities。无需 ED 数值；不是 collapse 的拟合参数表。 |
| Table V a-f | 15 | 六种 conformal 结构的谱网格 | 与 Fig.5 同源并加 ∂J、∂Tscalar；N6-10，7个g；J=2。注意版面中 b,c 的 spin 标签互换，按导数阶数/真实身份核对。 |
| Table VI | 16 | 完整低 lying spectrum 和 multiplet 标签 | 原 N10、g=.9437、ℓ≤3、Δ<5.5；需要本工作在相应 tuned coupling 的全 sector coverage、L²/C2/parity、multiplet 身份与未识别行。 |

## 不能照抄的原文内部问题

- Fig.3b 的轴面文字印成 Norb^1/2，caption 和尺度论证均为 Norb^1/4；重绘采用后者。
- Fig.4b 的主算符 J 标签印为(0,+,10)，实际应为(1,+,10)；Fig.4c 的 scalar T 标签印为(0,+,5)，正文与 Table II 要求(0,+,14)。Fig.4 caption 最后的全谱引用印为 Table V，完整 multiplet 表实际为 Table VI。
- Fig.7/8 c,d bracket 印成 spin 1，正文和 Table II 对 monopole 均为 spin 0；本工作按态身份标 spin 0。
- Table V 的 b,c bracket 把一阶/二阶导数 spin 2/1 对调；公式与 Fig.5 为一阶 spin 1、二阶 spin 2。
- Eq.(31) 写积分等于2^−2Δ/(Δ−1)，但对0<Δ<1正定球面积分直接计算为2^−2Δ/(1−Δ)。由积分正定性可核对，不能照抄负号。
- Δφ 与 η 的正文印刷公式不符其数值；d=3标准关系是 η=2Δφ−1。
- Eq.(18),(19) 之后 Rc 的排版含 x/y、符号不一致。理论重绘直接使用满足初始条件的 Eq.(15),(17) 的实数形式，并以微分方程残差验证。
- Table IV 约定对应关系：按 Eq.(A2) 构造的 multiplicities，在全局交换 X1、X2 后与原表全部8个 irrep 吻合。对 zero-weight vector bilinear γ=diag(1,−1,1,−1)，J†γJ=+γ、swap†γswap=−γ，所以按 Eq.(A2) 属于(+,−)，原表列于(−,+)。本工作表IV遵循明确写出的 Eq.(A2) 作用定义，并保存两种约定的逐行对照；不推断作者的标注意图。

## 本分支输出原则

Fig.1 为 source-grounded conceptual redraw；Fig.2 为 leading-order analytical RG illustration。它们不是本工作 ED 数据，也不用于填补任何经验面板。表IV若输出则为独立群论计算。所有其他数值面板都必须来自本机/Clusterseu已有数据并记录来源。源图像仅用于核对，未嵌入重绘。

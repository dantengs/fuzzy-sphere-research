# 球面 QMC 源码与数据核查

核查日期为 2026-11-30。以下 GitHub 源文件用提交哈希固定，arXiv 用论文版本固定。

## 两篇 Liao 论文可复现到哪一步

| 论文 | 已核实的材料 | 框架的对应做法 |
| --- | --- | --- |
| Liao、Meng，单锥球面投影 QMC，arXiv:2611.37075v1 | 附录 A.3–A.7 给出时间片、左右 Slater 子空间的 QR 稳定化、重叠矩阵求解、整层 Langevin 提议和中点估计。逐项检查 arXiv 源包的 12 个文件，内容为 TeX、参考文献、提交元数据和 PDF 图。论文与源包均未给出模拟程序仓库地址。 | 按正向与反向提议密度做 Metropolis 校正。投影测试应在相同试探态和投影长度下与 ED 比较，并分别改变时间步和投影长度。[论文附录](https://arxiv.org/html/2611.37075v1#A1.SS4) · [v1 源包](https://arxiv.org/src/2611.37075v1) |
| Liao 等，SO(5) 最低朗道能级连续场 QMC，arXiv:2605.03700v2 | 论文的 Code availability 一节说明模拟代码可向通讯作者索取。arXiv 源包的 14 个文件包含论文、文献样式、提交元数据与 PDF 图。作者主页该条目链接到 arXiv。 | 以四个味通道的 Fierz 分解和半填充对称性构造权重。原文使用有限温度 DQMC；与投影结果比较时需匹配系综或验证基态收敛。[v2 论文与代码声明](https://arxiv.org/html/2605.03700v2) · [v2 源包](https://arxiv.org/src/2605.03700v2) · [作者主页](https://quantummc.xyz/yuanda-liao/) |

## 已阅读的关联开源实现

Huffman、Zhou、He、Hofmann 在同类球面 Sp(N) 研究中明确写明使用 ALF 和 WIGXJPF。在 ALF 公开主分支提交 `224d0aa180e31ec8852c684845406e8182c46d0a` 中，`Langevin_HMC_Forces` 逐时间片传播格林函数，到稳定化节点就读取保存的左因子、推进右因子、重新计算格林函数和行列式相位，并比较传播偏差。`CGR` 从左右分解重建格林函数并分开处理大、小尺度。这是长投影和低温实现可直接对照的数值策略。ALF 的通用 Langevin/HMC 更新与 Liao 的逐层 MALA 使用不同的提议机制。所查 Fortran 文件采用 GPL-3.0-or-later，并在文件头列出第 7 节附加条款。[论文致谢](https://arxiv.org/html/2602.11255v1) · [ALF 力与稳定化](https://github.com/ALF-QMC/ALF/blob/224d0aa180e31ec8852c684845406e8182c46d0a/Prog/Langevin_HMC_mod.F90#L122-L158) · [ALF 格林函数重建](https://github.com/ALF-QMC/ALF/blob/224d0aa180e31ec8852c684845406e8182c46d0a/Prog/cgr1_mod.F90#L34-L56)

上述 Sp(N) 论文的正式 Zenodo 压缩包中有绘图笔记本 `Plotting_from_csv.ipynb` 和各图 CSV。四味 Sp(2) 对应的图 3c 数据在 `fig3c_sp2.csv`，适合将来在匹配作者归一化和参数后核对关联函数。该压缩包提供的是数据与绘图程序。[作者数据和绘图代码，v1](https://zenodo.org/records/21478264)

## 与项目 ED 对齐的实际源码

公开 Tcc 主分支提交为 `afd8620fa28f09472714c0b8b0c2ffccc13ca61f`。`build_terms` 取四味、两个二味分段和单个相对角动量零赝势。段内配对矩阵为单向的 `[0 1; 0 0]`，段间分别加入配对转移和其共轭。`set_g!` 保留密度系数并将配对系数乘以 `-g`。这确定了小球对照采用的吸引作用符号和配对计数。[Tcc 模型源码](https://github.com/dantengs/fuzzysphere-dqcp/blob/afd8620fa28f09472714c0b8b0c2ffccc13ca61f/src/model.jl#L27-L63)

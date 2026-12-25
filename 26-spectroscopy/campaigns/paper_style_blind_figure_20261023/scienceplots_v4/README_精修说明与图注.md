# SciencePlots 与 scientific-visualization 精修版

三家族谱图；颜色和点形共同表示 N=5–10，灰线表示整数层数参照，叉号表示弱父归属（原路径 `spectrum_families_polished.png`）

已安装 scientific-visualization 1.4 和 SciencePlots 2.2.2。前者按 Codex 约定从下一轮起自动可用；本轮已直接读取安装文件并使用它的实际绘图工具。SciencePlots 安装在本次使用的 Python 3.14 环境，未改动其他 Python 环境。

## 实际使用了哪些工具

- SciencePlots 的 `science` + `no-latex` 局部样式上下文：作为衬线排版、内向主次刻度和基础线宽设置，再按用户偏好明确覆盖字体、颜色和固定画布尺寸。
- scientific-visualization 的 `palette_audit.audit_palette`：检查六色、深色轮廓和灰度近似。
- 同 skill 的 `figure_export.export_figure`：原子导出 PDF/SVG/PNG/RGB TIFF，保留固定物理尺寸、可编辑字体与来源清单。
- 同 skill 的 `image_metadata.py`：检查 PDF 尺寸、嵌入字体，以及 TIFF 的 RGB、有效 DPI 和不透明性。

没有用新样式重新分析数据。`source_data.csv` 与第一版逐字节一致；120 条记录含 18 个父态与 102 个后裔，辅助图复用其中 24 个一级后裔。

## 按用户指定的方向打磨

1. **叙事与图例**：保留 φ、J、内部 T 横排谱图作为主图；N 使用圆、正三角、方、倒三角、菱形、星形，图例保持两列 5/6/7 与 8/9/10 的顺序。J 的实空心宇称编码保留。偏差单独放在辅助图。
2. **配色**：在原来的蓝、青绿、绿、金、橙、红六色关系上微调明度和饱和度；给标记增加同色系深轮廓，使较浅颜色及空心点在白底上保持边界。颜色不是唯一识别线索，点形和图例共同编码尺寸。
3. **字体**：统一为 STIXGeneral 正文及 STIX 数学字体，避免数学和数字风格不协调。PDF 的三个字体资源全部嵌入，SVG 保留文本，编辑 SVG 时仍需相应字体可用。
4. **点形大小**：根据 Matplotlib 中实际标记路径的面积调整各尺寸符号，目标填充路径面积为 8.2 pt²；不是给所有形状机械地设同一个直径。圆约 3.23 pt、三角约 4.05 pt、方/菱形约 2.86 pt、星约 5.41 pt。此规则平衡符号视觉重量，不编码物理量或置信度。
5. **版面比例**：画布从 178×64 mm 改为 178×69 mm，三幅实际绘图区更接近方形。微增尺寸间的横向错位，减少相近能级的符号重叠；错位不改变自旋或能量。边框和灰色短线变细，保持数据为主体。

## 核验与阅读边界

PDF 为单页 178×69 mm；三个字体资源均嵌入，文本可选择。TIFF 为 LZW 压缩、不带 alpha 的 RGB；采用原生 601 dpi 渲染以避免整数像素取整后在 178 mm 下略低于 600 dpi，未上采样补像素。

配色审计对填充中的金色给出白底对比度需复查，深色轮廓全部达到所设 3:1 筛查线。灰度审计仍有若干近似明度对，因此保留六种形状并实际检查了灰度渲染。该结果不等同于完整色觉无障碍认证。最终 PDF、辅助图和灰度预览均完成视觉检查，文字未越界，图例未遮挡数据。

本图仍为通用物理期刊工作稿，未指定最终投稿期刊和阶段，不声称已获 PRL/PRX/JHEP 官方技术验收。

## 主图图注

**低能共形家族的有限尺寸谱。** (a) φ、(b) SO(5) 对称流 Jμ、(c) 内部 SO(5) 张量 T 的父 primary 及冻结分类中已归属的后裔，显示层数 n≤3、自旋 ℓ≤3；父算符的 (ℓ,P,rep.) 标于面板顶部。颜色和点形共同表示 N_orb=5–10；同一自旋处的横向错位仅为区分尺寸。灰色短线为 Δ_parent(N_orb=10)+n，提供统一视觉参照。J 列的实心和空心表示偶、奇宇称。彩色叉号表示最佳父家族权重低于 0.9 或副本分类冲突，共 7 个。缺失标记不表示相应物理态不存在。数据来自冻结 v0.3.3 的 18 个父态与 102 个后裔记录，无随机重复或统计误差条。T 指内部 14 维表示的标量算符，不是时空应力张量；ΔJ=2 是谱归一化条件，stress 的 Δ≈3 是选耦合的调优条件，不作为独立共形证据。态身份及 n 来自冻结分析，没有按论文标签或整数接近程度回填；历史流程属于程序性盲分析。

## 输出与复现

- `spectrum_families_polished.pdf` / `.svg` / `.png` / `.tiff`：主图。
- `first_descendant_defects_polished.pdf` / `.svg` / `.png` / `.tiff`：一级后裔偏差辅助图；使用同 N 父态，零线是整数参照，连线仅引导视线。
- `source_data.csv`：原有逐点数据；`QA.json`：软件版本、配色、点形尺寸和核验记录。
- 两个 `.export.json`：scientific-visualization 生成的导出来源清单。
- `palette_audit.json`、`metadata_pdf.json`、`metadata_tiff.json`：实际工具检查结果。
- 上一级 `make_scienceplots_polished.py`：脚本，默认从个人技能目录加载已安装的 scientific-visualization；可用 `--skill-dir` 指定其他安装位置。

复现：在上一级目录运行 `python make_scienceplots_polished.py`。依赖 numpy、matplotlib、SciencePlots 和已安装 skill；准确版本记录在 QA 中。安装 skill 与原始软件文件未被本任务修改。

## 软件与方法引用

本轮实际使用了以下资源，已在此软件说明中记录引用；引用尚未写入用户的研究论文。

- [SciencePlots](https://github.com/garrettj403/SciencePlots)，使用版本 2.2.2。
- [Scientific Visualization skill](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-visualization/SKILL.md)，使用版本 1.4。
- Kassis, T., Agarwal, V., He, Y., Patel, D. & Brueckner, A. M. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). [doi:10.48550/arXiv.2609.00065](https://doi.org/10.48550/arXiv.2609.00065)。作者与年份已核对 arXiv 当前记录（v2），引用使用不附版本后缀的 DOI。

# SO(5) 模糊球数据能否判定红外固定点？

19 页中文报告（原路径 `report.pdf`） · [主文档](report.tex) · [指定候选的逐角回代](reproduction/projection.csv) · [独立能谱拟合](table6/README.md)

本包针对 [Stocker、Huffman 与 Hofmann 图 2](https://arxiv.org/pdf/2612.27410v1#page=3) 及 [Li 与 Shen 表 6](https://arxiv.org/html/2611.20214v1#S4.T6)。先读第 1 页结论，再看第 11 页逐角反例、第 13 页留出检验和第 15 页能谱外推。正文与原有研究稿件相互独立。用作内部研究复核，历史材料中包含论文图源与原文快照。

## 在解压后的副本中复核

Python 3.14、NumPy 2.4.6、SciPy 1.18.1、Matplotlib 3.10.9 和 TeX Live 2026 为已验证环境。复核均无需网络。不使用 Python 的 -O 参数，以便保留校验断言。

```text
python -B verify.py
python -B diagnostics.py
python -B table6/fit_table6.py
python -B table6/rounding.py
python -B graphics.py
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error report.tex
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error report.tex
```

- 前两条命令核查已存输入、重算式（5）与式（6）、矩阵指数回代、模拟分差的尾频率、两族的高角回代和留出误差。首条末行的 100 行包含 96 个主设定和 4 个补充设定。它不会从头重新进行所有分支优化。
- 表 6 两条命令以原表为输入，复算 15 个等权拟合，对固定幂的 12 个线性问题穷举舍入区间顶点。自由幂重拟合为非线性问题，未把相同上界套用于它。
- 绘图优先使用 Microsoft YaHei，也可用 Noto Sans CJK SC 或 SimHei。只需改文字时直接用已附矢量图和 XeLaTeX 即可。TeX 正文使用 Fandol 中文字体。小型源码包可单独编译，主文件为 report.tex。
- 运行脚本会更新派生 CSV、图和 PDF。归档的 SHA256SUMS 清单对应初始解压内容。输入表取自发表图示的均值与半宽，缺少原始分箱。所有条件模拟均为人为生成的检验样本。

## 数据索引

下列数据位于 reproduction 子目录。

| 文件 | 数据身份和用途 |
|---|---|
| input.csv | 8 层 × 16 角。字段为轨道数、裸角除以 π、原图 Q、误差半宽。求流速用 q=1−Q |
| panel_a.csv、panel_b.csv、panel_fit.csv | 独立读取的原图点、差分与黑方块 |
| eq5.csv、eq6.csv | 从 input.csv 重算的两套估计量，含图元偏差或对数等权对照 |
| models.csv、all_fits_index.csv | 前者为不输入外部自举值的差分记录，后者为早期探索索引。不输入自举值的连续流记录见 flow_source_v2.zip 中的 evolution_fixed |
| fits.json、restart.json、extra.json | 固定候选的连续流、重启与增加起点后的结果。相同键以最后一份覆盖前面结果 |
| continuous_used.csv | 90 个保存解的回代评分，含 R、C 及两端夹根的 B 分支 |
| projection.csv | 第 9 至 16 角的式（6）回代、横坐标、两种权重及留出标准化偏差 |
| calibration.csv、calibration.json、checked_profile.csv | 新版四起点模拟和修正指数轮廓 |
| anchor.json、ordered.json、fits.csv、smooth.csv | 额外形状、角序、固定候选差分和少参数局部模型 |
| sources.json | 输入的上游相对路径、字节数和 SHA-256。较早的源路径仅用于溯源，不要求访问上游工作区 |

## 完整搜索与复核记录

在另一个目录解压下列历史归档。前两项保留相邻目录，按各自 REPORT_ZH.md、方案及审查文件操作。旧运行记录保留原样。新增的解析检查和第 10 节回代以本包根目录脚本为准。

1. flow_source_v2.zip 包含原始 PDF 副本、三路独立取数、方案、差分与连续流两路搜索和高精度审查。修复后结果见 evolution_fixed 和 audit/FIXED_AUDIT_ZH.md。
2. fixed_v3.zip 包含 ode、step、local、audit。校准采用 ode/calibration.json 与 audit/ADDENDUM_ZH.md 的新分支。原始搜索会独占创建日志，请使用干净副本。旧版分差和新版分差不可合并。
3. reanalysis_2612_27410.zip 为较早的光滑角度模型，维数精度、角窗与曲率限制同最终比较不同。
4. independent_impl_v0.1.zip 为独立的小系统参考程序。validation.json 为已有测试记录，没有作者的生产代码或重算的大尺寸样本。

历史搜索的记录、可复核汇总和新生成的诊断基于同源数据，不宜合并为多个统计独立实验。


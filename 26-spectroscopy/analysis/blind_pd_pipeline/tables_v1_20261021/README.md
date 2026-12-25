# SO(5) 完整谱与 OPE 表（2026-10-21）

只读消费冻结结果，不改变代码 v0.1.0、判定、轨迹或拟合。

- `output/pdf/SO5_complete_spectrum_N5-N10.pdf`：N10 首列，随后 N9–N5 的全部 2119 个原始能级；再附 162 条 primary 轨迹。
- `output/pdf/SO5_complete_OPE_coefficients.pdf`：论文约定四通道摘要、全部 1086 条 λiso 曲线，以及外线 primary 字典。
- `output/SO5_spectrum_and_OPE.html`：可离线检索的同内容表格。
- `output/csv/`：完整精度的可编辑数据。新增展示字段不会替换原数值。
- `output/TABLES_AUDIT.json`：输入校验、完整性计数、页面与溢出检查、输出 SHA256。

样式参考：https://arxiv.org/pdf/2306.16435 ，v3 的 Table VI，PDF 第 16 页。采用表示实线分组、家族短虚线分组及 ℓ/P/rep./Δ/P-D 列。
其原表窗口是 N10、ℓ≤3、Δ<5.5。本表扩大为已分析窗口 Δ≤6.25、ℓ≤4；同原表窗口另存 `spectrum_N10_TableVI_window.csv`。

统计：N5–10 能级数分别为 292、382、391、369、349、336。primary 投影模式（含恒等算符）数分别为 86、97、93、96、94、94。
模式数不等于原始能级中 P 标签数。轨迹表保留 Δ≤6.5 的守护带轨迹点，>6.25 的点标 *；不计入上述窗口内模式数。
`primary_modes_in_window.csv` 仅含正式窗口内的 560 个模式；`primary_modes_all_N.csv` 保留原源文件的 2182 个守护模式条目，其中许多在 Δ>6.25，仅供追溯。
完整 N6–10 OPE 拟合 639 条，部分主窗口拟合 276 条，不足点数 171 条；exact 能量匹配 379 条，approx 707 条；93 条负模长截距仅作诊断。

谱标记：P primary，D 已挂父后裔，D? 父未定，M 混合，? 不可判。混合与父未定态不强行挂父。
小写 c 块拷贝分类分歧；a 轨迹歧义；k 阈值不稳定；w 守护带；p 部分主窗口；i 不足点数；r 表示未唯一确定。
OPE E/~ 仅指外线能量匹配容差，不代表向量精确相同；s 为带符号唯一不变量，其余为模长；! 为负模长外推诊断。
OPE 的 k/w 只检查该曲线使用的 N；轨迹 a 标记沿用整条冻结轨迹的歧义。

外推括号误差 = err_main，二次模型差 δmodel 单列，不纳入主误差。没有重新计算统计或作新 CFT 断言。
机器表保留 λiso、λ3j、主拟合 SE、换窗差、二次模型差、匹配质量、相位和 namespace。
表示 C2=15{84|154} 与 C2=20{231|91} 保留原歧义。

冻结源：`results/blind_v1_20261021/`；四通道对照：`results/blind_v1_20261021_unblind_r4/tableIII_comparison.csv`。
冻结 MANIFEST SHA256：933f25d16973715e7dd62870453cdeb0a2a108a753b24ba3de5e632cafb507c5

运行：用包含 pandas、reportlab、pypdf 的 Python 执行 `make_tables.py`。Windows Times 字体用于可打印 PDF。

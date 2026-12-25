修正版交付说明（修正v1 / corrected_v3）

数据范围为N5–10。
主拟合使用N6–10。
本次没有提交新集群任务。
未覆盖原输入与旧交付包。

| 项目 | 结果 |
| --- | --- |
| 历史受影响记录 | 97条，逐项有去向 |
| 本版fullQ重处理 | 96条，511个逐N点 |
| 有限窗外推估计 | 72条 |
| 仅诊断的外推 | 15条 |
| 拟合点数不足 | 9条，保留逐N值 |
| 本版范围外 | 1条仅有N11数据 |
| 整数首选OPE曲线 | 605条 |
| half局部首选曲线 | 635条，单独命名空间 |
| 共有原始谱轨迹 | 359条 |
| 严格数值稳定子集 | 15条 |
| KK投影候选轨迹 | 118条 |

107条历史对角T分量已核对。
其中30条使用负的CG因子。
有符号CG证书随包保存。
未知符号不伪装为认证值。
未解重数不填零。
奇自旋T保留两种诊断值。
其全局物理发布仍关闭。

谱序与KK模式序分别命名。
S_even_raw_rank3不命名为S′。
S_minus_raw_rank1保持负宇称名。
其他带撇旧别名注明适用范围。
不以别名证明新的primary。

原文存在性与标签转移分开。
原文91条目仍保留来源。
其表示未决，P/D不转移。
18条共有候选保留有限窗证据。
其中7条对应原文空白P/D。
本次没有新增CFT认证标签。
大K²也不直接判作descendant。

| 误差字段 | 定义 |
| --- | --- |
| err_main | 残差SE与线性换窗差的平方和开方 |
| model_diff | 相同主窗口N的二次与sqrt模型截距差之最大值 |
| route_diff | 不同插入在共同主窗口N下的拟合差 |
| reverse_consistency_diff | 同一插入的反向一致性差，另列CSV |
| sigma_Delta | KK态能量展宽，独立保留 |

无独立路线比较时保持空值。
模型差和路线差不混入主误差。
未定相位时先逐N取模。
负的幅值外推截距不取绝对值。
它只作为拟合诊断保留。
上述差值不构成完整置信区间。

工作簿提供10张阅读表。
half局部完整结果保留在CSV。
CSV保留完整精度与来源字段。
推荐先看以下文件：

- results/current/tables/spectrum_common_N5_10.csv
- results/current/tables/projected_KK_spectrum.csv
- results/current/tables/ope_integer_final.csv
- results/current/tables/ope_half_local_final.csv
- results/current/ope/routes.csv
- results/current/historical_97/channel_reprocessing.csv
- results/current/historical_97/point_reprocessing.csv
- results/current/tables/unresolved_or_missing_channels.csv

缺项表还含规范和身份未解。
其19208行不是补算任务数。
不声称已覆盖所有CFT三点系数。

数据来源标记为Tcc v0.2.7。
源提交为232da369。
输入摘要与处理代码摘要分开。
更新路径后可执行run.ps1。
重跑必须使用新的输出目录。
数值复算只依赖NumPy与pandas。
工作簿需bundled artifact-tool环境。
ZIP包含冻结输入与复用脚本。
验收凭证见FINAL_QA_RECEIPT.json。

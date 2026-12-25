# N5–10 修正版谱与OPE外推

本版采用fullQ原始矩阵。
完整保存Q的系数均被保留。
原始谱与KK投影谱分别拟合。
它们仍是有限窗估计。
本次没有连续CFT P/D认证。

## 结果位置

- `results/current/tables/spectrum_final.csv`：全部原始谱轨迹。
- `results/current/tables/spectrum_common_N5_10.csv`：共有原始谱。
- `results/current/tables/projected_KK_spectrum.csv`：独立投影谱。
- `results/current/tables/ope_final.csv`：分命名空间的首选曲线。
- `results/current/ope/routes.csv`：全部插入路线。
- `results/current/ope/per_N_rows.csv`：逐N原始量及约化结果。
- `results/current/historical_97/`：97条历史曲线的逐项去向。
- `results/current/tables/unresolved_or_missing_channels.csv`：缺失及未解项。
- `results/current/verification.json`：独立数值验收。

CSV是完整机器可读数据。
工作簿是结果快照。
复杂科学计算由Python完成。

## 误差与规范

主拟合为N6–10的线性1/N。
线性参考窗为N5–9与N7–10。
`err_main=hypot(SE,sys_window)`。
它不是完整物理置信区间。

`model_diff`与主误差分列。
它使用同一主窗口的二次和sqrt。
`route_diff`也单独保留。
它仅比较共同尺寸。
相位未定时，先逐N取模再拟合。
不对负截距取绝对值。
无可比较路线时保留空值。

σΔ是能量展宽。
它不并入拟合误差。
3j、ISO及trace误差均各自换算。
不同规范的误差不得混用。

对角T使用有符号CG证书。
证书有明确的张量相位定义。
未解重数不填零。
Odd-T保留minus和plus诊断。
它的全局物理发布仍关闭。

## 身份与命名

文献存在性与标签转移分开。
原文91条目不会被误列为新增。
原文P/D标签仅条件转移。
本次认证状态明确为未认证。
低K支持不等于新的CFT证明。

raw能序与KK模式序号不同。
带撇旧别名仅指KK候选序号。
负宇称S_minus不再冒充S′。
本项目普通导数支保持报告P。

历史97条中有1条仅含N11。
它在本版明确列为范围外。
其余96条使用fullQ重新约化。
点数不足的曲线不制造截距。
旧数值只作同窗口比较。

## 更新与复算

使用Python 3.11或以上。
依赖numpy及pandas。
主分析不需要SciPy或Julia。
有符号CG静态证书随包保存。
NumPy基底读取不允许pickle。

Windows入口会优先使用bundled Python。
也可显式指定Python路径。

```powershell
.\run.ps1 -Out .\results\new_run -Archive .\delivery\new_run.zip
```

只生成CSV时：

```powershell
.\run.ps1 -Out .\results\new_run -NoWorkbook
```

跨平台数值入口：

```bash
python run_analysis.py --config config.json --out results/new_run
```

`--workbook`需要Node与artifact-tool。
它使用bundled依赖或明确的环境路径。
不会安装全局依赖。
程序拒绝覆盖非空输出目录。
必需测试与数值门失败会退出。

更新同尺寸数据时修改config输入路径。
新KK窗可能改变候选身份。
此时历史对应需重新审查。
不能仅凭旧模式序号确认同一算符。
新增尺寸也须同步修改拟合配置。
本版验收范围始终是N5–10。

## 来源与验收

生产输入来自Tcc v0.2.7。
提交为`232da369`。
本版处理代码另有逐文件摘要。
源数据与旧交付包未被覆盖。
本轮没有修改集群任务。

原论文来源：
https://arxiv.org/abs/2306.16435

技术规范见 `SPEC_CORRECTION_v1.md`。
修正证明及独立复核位于 `review/`。
输入绑定位于 `inputs/`及输入摘要。
可移植ZIP附带逐文件SHA256清单。

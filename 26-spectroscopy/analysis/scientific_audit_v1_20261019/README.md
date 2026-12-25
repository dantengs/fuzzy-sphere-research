# 科学审计伴随包 v1

先读 `REPORT.md`。
逐项裁决见 `CLAIM_BY_CLAIM.md`。
机器可读裁决见 `claims.csv`。
全部原答复位于 `evidence/`。

本包保留独立审计证据。
它不替代原项目数据。
物理未知项不会因复算而消失。
原始结果与运行任务未被修改。

## 已用环境

主线使用Python 3.12.14。
其numpy为2.3.5，pandas为3.0.1。
OPE几何使用Python 3.14.6。
其numpy为2.4.6，scipy为1.18.1。
完整复算需numpy、pandas及scipy。
环境差异已明确记录。
源码导出器使用Julia 1.11.7。
现有小矩阵复算不需要Julia。

## 本地复算

RUN 将ZIP解压到新的目录。
RUN 在解压目录执行以下命令。
复算只写入解压目录。
此入口不会访问SSH。

```powershell
python .\tools\replay_audits.py --mode test
$auditDataPython = 'C:\Users\researcher\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
python .\tools\replay_audits.py --mode all --source-project 'E:\CodeXFiles\fuzzy sphere计算优化' --data-python $auditDataPython --science-python 'C:\Users\researcher\AppData\Local\Programs\Python\Python314\python.exe'
```

`source-project`明确指定只读输入。
两个Python路径可分别配置。
完整入口先验证两套依赖。
3.14环境目前没有pandas。
因此本机须使用所列双环境。
它应包含原始Git历史及数据目录。
原始数据路径如下：

- `analysis/Nle10_stable_release_20261019`
- `analysis/xy_ope_final_20261017`
- `analysis/xy_missing_submit_20261017`
- `analysis/xy_ope_20261016`
- `analysis/so5_spectrum_N12_extrapolation_20261012`
- `outputs/`中的原N≤10数据包

首次复算会解压primitive小矩阵。
它没有加载大型物理本征矢。
输入摘要保存在各审计receipt中。
`AUDIT_SHA256.json`锁定交付文件。

## 内容

- `results/`：版本、拟合及带限制的表。
- `kk/`：独立primitive重建及候选更正。
- `ope/`：几何、Fock、符号及旧表影响。
- `reviewer/`：独立科学反例及文献核对。
- `tools/`：主审计、复算和打包工具。
- `tests/`：先行测试回执。

较大的中间CSV可重新生成。
紧凑包不保存这些重复输出。
primitive二进制归档则完整保留。

## 解释边界

`err_main`不是完整物理误差。
跨N序号不等于同一算符。
低K候选不等于连续CFT primary。
原表空白态不是新发现谱态。
同规范矩阵响应不等于普适OPE。
历史受影响记录不可整体作废。
它们需要逐条重新约化及审查。

审计方案见 `SPEC_v1.md`。
最终验收见 `delivery_validation.json`。
解压复算见 `replay_validation.json`。

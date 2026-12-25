# 复算说明

原会话目录仅收到自己本轮的脚本、调度器和输出副本。工作包内 A、B 分开存放原始数据、旧脚本、本次修订及输出。会话中可能有原机器绝对路径，离线时请使用本包中的同名文件。压缩包不含依赖库和运行缓存。

- receipts 内的 prior_review 是各自上轮写出的审查意见。A1_request 中含 B 的原始审查全文，B1_request 中含 A 的原始审查全文。数字 1 表示本次收到意见后的首次请求，数字 2 是返回执行结果后的最终独立回答。
- 脚本 fit_v2.py 来自各自的 Gemini 回复，和代码块逐行核验。A 直接从两个矢量 PDF 取数，使用 A3.txt 核对变化。B 使用自己的 B2.txt 取数表，extract.py 可从原图重新生成其标准输出。
- 两份 parallel_v2.py 是 Codex 适配的执行调度器。预排阶段跳过优化，仅确定随机数状态。各任务用原函数计算，按原程序顺序复核参数、随机状态和输出。预排阶段的占位值不进入报告。两个原脚本均以 20261220 为随机种子。A 以 22 个函数调用执行 100 项模型拟合，B 以 198 个调用执行 198 项。A 另有十行两阶段流函数结果。
- solver_status.json 记录求解状态。A 共 840 次优化调用中 17 次达到函数评估上限。B 共 2306 次中 62 次达到上限，集中在联合拟合的初值搜索。所有入选目标值均有匹配的成功终止记录。数值停止不保证全局最优。A 的记录通过最接近输出卡方的候选回配，如有相同卡方的解，不保证参数唯一。
- model_results.csv 中 nominal_p 根据实际目标函数值和名义自由度计算。测量相关性、参数边界、惩罚项和窗口选择都可能影响常规卡方解释。angle_check.csv 是两个会话交卷后另外做的模型敏感性检查，200 个初值结果全部保留。没有用该输出变更任何 Gemini 原答。

## 执行

本次使用 Windows、Python 3.14.6，NumPy 2.4.6、SciPy 1.18.1 和 PyMuPDF 2.3。建议先解压到新目录，以保留现有输出。可直接先执行核验，再按需重新运行两个调度器。PowerShell 命令如下。

~~~powershell
$env:PYTHONUTF8 = '1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:NUMEXPR_NUM_THREADS = '1'
python -B verify_outputs.py
Push-Location A
python -B parallel_v2.py
Pop-Location
Push-Location B
python -B parallel_v2.py
Pop-Location
python -B verify_outputs.py
python -B angle_check.py
~~~

也可在各自子目录独立运行 python -B fit_v2.py，直接读取其标准输出。verify_receipts.py 可单独核验会话、原文转发和初始输入。verify_outputs.py 还核对了代码、两方 640 个读图点、全部入选目标值和程序结束状态。prepare.py 只用于本机首次从上一轮原始文件建立工作目录，无需再执行。SHA256SUMS.txt 记录打包时的文件摘要，不含清单本身及压缩包。


# 复算和文件说明

在解压出的工作副本上运行，保留原结果供比对。平台为 Windows，Python 3.14.6。代跑环境中 numpy 2.4.6、scipy 1.18.1、pandas 3.1.0、PyMuPDF 2.3、pdfplumber 0.11.10。PyMuPDF 提供 fitz 模块。运行时将 OPENBLAS_NUM_THREADS、OMP_NUM_THREADS、MKL_NUM_THREADS、NUMEXPR_NUM_THREADS 各设为 1。环境变化会影响末位和非线性优化。以下采用 PowerShell 7 的 UTF-8 输出。

## 来源

[MC 原文 v1](https://arxiv.org/pdf/2612.27410v1) 与 [相应源文件](https://arxiv.org/src/2612.27410v1) 中的 fig2.pdf、figs1.pdf 和 main.tex 位于 A 与 B，B 另含 [自举原文 v1](https://arxiv.org/pdf/2611.20214v1)。这些目录中的原文副本只用于本项目核验。最初资料清单与 SHA-256 见 originals.json（原路径 `audit/originals.json`）。A 和 B 没有互相接收分析结果。B 的分析明确使用自举约束。会话标识和真实提示词见 PROMPTS.md（原路径 `PROMPTS.md`）。原会话继续使用先前的工作目录。归档中的 main 是本次用到的文件副本。

## 脚本

先从解压目录启动。不要并行写同一份结果。A 和 B 各自的分析可在不同进程中独立运行。A/extract.py 保留首次图框识别失败现场，extract_v2.py 已按 A 自己的后续回复替换三个函数。

~~~powershell
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:NUMEXPR_NUM_THREADS = '1'
Push-Location A
python -B extract_v2.py | Set-Content -Encoding utf8 A3.txt
python -B fit.py | Set-Content -Encoding utf8 A4.txt
Pop-Location
Push-Location B
python -B extract.py | Set-Content -Encoding utf8 B2.txt
python -B parallel.py
python -B ../audit/check_starts.py
Pop-Location
Push-Location main
python -B parallel_panel_checkpoint.py
python -B parallel_ablation_checkpoint.py
python -B verify_numerics.py
Pop-Location
python -B audit/verify_vectors.py
python -B cross_check.py
python -B audit/check_A.py
python -B make_record.py
~~~

- A3.txt 按五位小数输出，B2.txt 按六位输出。两者的拟合各自读取自己的表。A4.txt 与 B3.txt 是各自收到的完整输出。
- B/fit.py 可直接串行运行，标准输出对应 B3.txt。B/parallel.py 是 Codex 的调度器，按 Gemini 原程序的顺序预先记录伪随机数状态。规划过程中不做优化，实际计算在工作进程中用未改动的 Gemini 函数执行，逐次检查随机数结束状态、输入及输出顺序。执行日志见 B3_jobs.log。B/fit_jobs 作为本机缓存，不放入压缩包。
- 原会话两项主要程序为 fig2a_vs_figs1_parallel_audit.py 和 ablation_2pts_and_free_omega_gls.py。对应 parallel 脚本仅用于缓存和控制进程数。verify_numerics.py 是 Codex 对 Gemini 协方差抽样稳定性的复核，原会话已收到此输出。main/phase2_results.json 为前次输入，仅读取其中式 (18) 候选参数。两张图的共同观测量可直接从 CSV 与独立提取对照，无需重新生成既有工作目录。
- audit/verify_vectors.py 逐点匹配折线、原始颜色及误差棒，验证独立附图与论文内嵌图，对应 vector_check.csv、panel_pairs.csv、panel_summary.json。cross_check.py 另对照 A、B 的原始输出及原会话输入。表中 row 0 代表图 2(a)，row 1–4 为图 S1 自上而下的四行，角序号为 1–16，原程序的 k 或 theta_idx 为 0–15。
- audit/check_A.py 是 Codex 对 A 的颜色匹配容差的单独复核。audit/check_starts.py 是 Codex 复现 B 原始起点和补充交叉起点的检查，须从 B 目录运行。其输出在 audit，保留了原始与补充两版。两项均未传给盲检会话。补充起点可改善局部最优，不能保证全局收敛。
- 复算脚本和源表已随包交付，依赖库、缓存与模型登录信息未打包。原始 Gemini 答复可能带原工作电脑的文件链接，离线请使用压缩包里的同名文件。SHA256SUMS.txt 记录打包前文件摘要，不包含清单自身和压缩包。


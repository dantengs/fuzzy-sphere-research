# beta_v0.3.2 冻结前 N10 DQCP 完整链就绪性核查

2026-09-21，仅审查本地源码/文件；未修改计算代码、未提交作业、未检查远端文件或当前作业状态。

## 结论

现有四扇区 exact-L 生产流程可以表达 N10 完整端到端任务，也已提供不等待 stress 的初始态数预测。但当前 saved SO5 solver **不是**此完整流程的替代入口：它需要提前存在的目标表示 Hd/Hp，固定求八态、比较六态；本地未找到 N10 对应投影/Hd/Hp payload 或验证报告，只有理论维数与旧生产提交记录。不能将 N8 三表示热缓存成功写成 N10 已有约化缓存或已完成端到端接入。

`experiments/dqcp_sector_pipeline.jl` 在 beta_v0.3.0 与 alpha_0.2.0_forecast_fresh 的 SHA256 完全一致：`41de85f0344fbf5239a368679552d33ee31131b8f9bc32ddb06aea661e763c73`。冻结版本号不会自动改变其算法。

## 四个必要扇区

来源：`experiments/dqcp_sector_pipeline.jl:10`、`experiments/raw_coordinates.jl:33–51`。N 为轨道数，Ne=2N。

| 名称 | L | q1,q2 | C | X1,X2,X | N10初始预测态数 |
|---|---:|---|---:|---|---:|
| scalar | 0 | 0,0 | + | +,+,+ | 12 |
| descendant | 1 | 0,0 | − | +,+,+ | 48 |
| stress | 2 | 0,0 | + | +,+,+ | 12 |
| vector | 0 | 1,1 | − | 不选,不选,− | 12 |

这些是现有 compact 扇区，包含多个 SO5 表示；C2 在求出的能量简并子空间中进一步分类。scalar 标定至少需要两个 C2=0 态；stress 使用最低 C2=0 态；OPE 的 vector primary 使用 C2=2。N8 L2 的 vector 表示缓存并不是表中 L0/q11/vector 扇区缓存。

预算来源 `experiments/dqcp_initial_budget.toml:5–9`，由 N8/N9 实测保留态数和guard外推：scalar 8/8、stress 3/3、descendant 34/33、vector 7/7；历史实际求态数分别12、12、48、12。它们是工作量预测，不是N10最终态数或物理完备性结论。

## 不等待 stress 与最终能窗

`dqcp_sector_pipeline.jl:116–142` 的 `*_initial` 独立执行并存cache/anchor，无须等stress；`*_prefetch` 可继续追加预算。不要误用 `phase=:full` 的固定12态初始化来声称已采用descendant48态预测。

已有 `research/n10_handoff_20260921/remote_dqcp_predict_window.jl:13–29` 仅需scalar anchor和旧N历史：用最近两个N的stress gap上包络乘 `(1+margin)` 估计能窗；旧submission记录margin=0.1。该脚本需与 `experiments/dqcp_sector_pipeline.jl` 同目录部署（其include使用同目录），不能直接在research目录原样启动。它只生成provisional结果，不发布最终sector完成标记。

最终必须用真实N10 stress标定：

`alpha=3/(E_stress−E0)`，`DeltaS=alpha*(E_S−E0)`，`Delta_target=max(5.5,DeltaS+3.5)`。

- scalar/stress/vector：`Ecut=E0+4.5/alpha`；scalar另扩到5.0。
- descendant：到`Delta_target`，另扩到`Delta_target+1`。
- `cached_window`（`experiments/n8_pipeline.jl:8–22`）要求窗外至少2个guard，边界简并容差5e-7；不足则求态数翻倍，默认上限160，无法闭合应报错，不能把预测当完成。

最终labelled H残差门槛2e-7、C2残差2e-5，见`dqcp_sector_pipeline.jl:156–170`；初始迭代求谱tol=1e-8/atol=1e-7。

## 端到端分析仍需什么

`dqcp_sector_pipeline.jl:213–353` 必须等四扇区正式COMPLETE，读取scalar/descendant/vector坐标和算符，完成物理generator、K lowering及K†K投影、真空/S匹配、vector插入、OPE比值、源/目标窗扩展稳定性，以及参数复用/holdout检查。最终产物是`summary.toml`、`projection.jls`和`ANALYSIS_COMPLETE`。

OPE实际定义为绝对微观比值`abs(<phi|O|S>/<phi|O|vac>)`，不是连续极限或带符号CFT OPE。只得到stress能量或若干小块谱不能标记完整DQCP完成。

若改用SO5小基底求谱，除每扇区Hd/Hp之外，还必须提供跨扇区generator/vector插入的双侧约化或可验证lift，并保留统一坐标规范。现有analysis直接依赖原compact坐标，不能直接吞入只有小空间V的saved solver输出。

## N10 约化缓存证据边界

`research/so5_exactl_reduction_20260921/solve_saved_irrep.jl:10–30` 仅反序列化payload.Hd/Hp、读取baseline coupling/rank、求8态并比较前6；不产生投影、不生成N10算符、不做真实能窗/跨扇区分析。已见本地payload来自N4/N6/N8；N10的`dimensions_N10.*`是字符计数，`n10_handoff/submission.json`是历史提交计划，均不构成N10目标表示缓存。

远端是否存在新N10缓存须另行核查N、L、q、C/X、SO5标签、源代码版本、完整秩、Hd/Hp独立检查及投影规范，不能只凭文件名认定可复用。本次未做远端核查。

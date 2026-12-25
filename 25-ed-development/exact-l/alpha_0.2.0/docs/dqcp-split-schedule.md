# DQCP 初始谱、能窗续算、后处理分段调度

旧 DAG 的 scalar/descendant 在初始谱完成后仍持有独占节点，等待 stress 能量以确定物理能窗。N10 scalar 实测等待超过两小时且 CPU 约0。此问题属于占机等待；不等于 eigensolver 卡死。

`cluster/submit_dqcp_dag.py` 的新提交顺序：

1. `basis`：生成公共基底。
2. `scalar_initial`、`stress_initial`、`descendant_initial`、`vector_initial`：各自准备算符、求初始谱、检查完整H/C2残差，保存后正常退出，立即释放节点。
3. 四个初始任务全部 `afterok` 后启动各自的 `*_window`：重新准备算符，复用保存的U与原始SpectrumCache数值状态，按相同能标、简并与guard规则求能窗。没有等待锚点的轮询。
4. 四个能窗任务全部 `afterok` 后启动 `analysis`：统一执行KK/OPE及其余物理分析。

各阶段仍独占节点；N10仍申请EPYC9755全部256物理核与全部可调度内存，V0=-0.9437。输出目录必须是新目录，不覆盖旧结果。监控根据submission.json自动识别新的10个作业。

保存的 `*_initial_cache.jls` 是原始求解器StateSet（数值数组和info），不是整个算符图或锁。续算不再执行initial求解；如果能窗需要更多状态，继续按原算法扩窗。`*_coordinates.jls` 中的U原样复用，避免跨进程基底规范改变。

代价：每个扇区续算要重建一次算符，多一次数值状态写入/读取。准备耗时单独记入stage_summary。收益是等待期间不占节点，可让其他初始扇区使用资源。不能在实测前声称总耗时一定降低。

分段后的完整残差和保存计时分别位于telemetry/<sector>_initial及telemetry/<sector>_window；最终sector完成标志保留在telemetry/<sector>/COMPLETE供analysis读取。旧full入口保留兼容。

正在运行的97ce744 N10任务不会因本地脚本更新而改变，未终止、未热替换，也未重复提交N10。新调度属于独立候选版本，须以验证结果和独立部署目录区分原测算。

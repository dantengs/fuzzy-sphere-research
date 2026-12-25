# Exact-L 之后的 SO(5) singlet 约化原型

本原型遵循用户更新后的路线：复用既有 Exact-L 与离散字符 compact 基底，再求 SO(5) singlet 核，最后保存小空间 Hd/Hp。它不是从独立 Young 标签直接联合建基，也不是 N10 可扩展分解的实现。

`basis.jl` 不调用旧保存的基底或算符文件。每次从 `SO5DQCP.build_sector`、`compact_isometry(C=X1=X2=X=+1)` 和 `so5_casimir` 重新构造。

- C2 按列作用装配，只存 compact 平方矩阵；不生成 raw 单位阵或 raw×compact 等距矩阵。
- 在检查原始 C2 矩阵非厄米误差后，才作 `eigen!(Hermitian(...))`；按绝对本征值 `1e-8` 取核，另检查原空间 C2 作用残差及正谱间隙，不把期望态数作为停止条件。
- W 仅为 compact×singlet。Hd/Hp 分开以 compact 小批次收缩；原空间只保留算符自身的工作向量和一个泄漏检查向量，不生成 raw×singlet 大矩阵。
- 每个分量分别检查离散字符空间外泄漏、singlet 内部补空间泄漏及非厄米误差。报告的 `full_ambient_leakage_frobenius` 合并前两项，不能仅凭小矩阵厄米性宣称封闭。
- 独立回归重新建立 adapter，先求完整 compact H 的谱，在能量简并块中整理 C2，再分类 singlet；按完整排序谱比较，不用最近邻能量匹配。

实际本地 N4/N6 的 `V0=-0.8904` 回归已通过：

| N | Exact-L | compact | singlet | C2 原空间最大列残差 | Hd 原空间泄漏 | Hp 原空间泄漏 | 全谱最大差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | 68 | 9 | 4 | 1.06e-14 | 6.34e-14 | 2.94e-14 | 2.13e-14 |
| 6 | 2331 | 188 | 43 | 1.99e-14 | 5.16e-12 | 1.21e-12 | 3.13e-13 |

这里泄漏使用全部列的 Frobenius 范数。相位约定、原始 Hd/Hp 系数与旧包完全一致。

默认拒绝 N8 完整 C2 分解；只有显式 `allow_n8_dense=true` 才能启用，必须由主流程先完成成本门槛审查。N>8 硬拒绝，无绕过参数。N8 compact=8189 时单个 Float64 方阵约 536 MB；本征分解工作区及本征向量会额外占内存。这里的数组字节记录不是进程峰值预测。用户要求约化成本不能超过原目标求谱成本，故不能把这一完整分解原型自动推广到只需求少量低能态的 N8，更不能推广到 N10。

尚未运行 N8，未解决历史 N8 的 991/987 差异；没有 CPU 利用率/峰值内存/总耗时优于原低能求解的结论。报告中的本地阶段计时含同进程编译与缓存影响，不能作集群性能比较。

复跑 `julia --compiled-modules=no --threads=4 research/so5_exactl_reduction_20260921/run_small.jl 4 6`。每个输出目录包含 `reduced.jls`（W/Hd/Hp/report）与 `report.toml`。热作用模块可仅加载 Hd/Hp，不必加载 W 或原始包对象。

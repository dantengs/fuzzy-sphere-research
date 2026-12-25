# 可复用 SO(5) singlet 求谱适配器

本次将已有小 N 约化原型整理成显式启用的可复用接口，实际调用当前 SO5DQCP 的 exact-L 基与生产相互作用因子。生产默认和旧研究入口未修改。本目录不实现 N8 半填充直接递推建基，代码明确限制 N≤6，避免把小型稠密核误用于大 N。

## 实际改进

1. `build_singlet(N; L=2,C=1)` 从现有 exact-L/q00/离散正字符空间提取共同简单根零空间，得到 SO5 singlet。与旧原型不同，根算符仅作用于 compact 基的列，不构造 raw×raw 单位阵和完整根矩阵。
2. 使用生产 R13/R24 因子直接收缩得到 Hdensity 与 Hpair；分开保存两个矩阵。
3. `save_operator`/`load_operator` 缓存中只包含量子数和两个约化矩阵，不保存大空间嵌入。`solve_reduced(op,V0)` 在此缓存上求 H=Hdensity+V0 Hpair 的完整小块谱，支持不同耦合复用。
4. 独立新 Julia 进程的 `solve` 模式仅加载缓存，不调用建基、根核或源 H 装配。两组结果文件记录了实际独立运行。

这是实际求谱接入而非仅理论维数计数，但构造阶段仍经过 exact-L 中间空间，不应称为用户最终要求的一步到位递推。

## 本地实测

Julia 1.11.7，4 个 Julia 线程、4 个 BLAS 线程，`--compiled-modules=no`。初始默认启动因用户目录的预编译锁无写权限而停止；改用上述选项后无需扩大权限。

| N | exact-L q00 | 原 compact stress | singlet H | 16项验证最大误差 | 构造秒 | 独立验证秒 |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 68 | 9 | 4 | 7.70e-14 | 4.680 | 1.013 |
| 6 | 2331 | 188 | 43 | 3.48e-12 | 6.405 | 6.269 |

求谱矩阵相对 compact 维数分别减少 55.56% 与 77.13%。N6 两个算符及元数据的 Julia `summarysize` 为 29,728 字节；未缓存的嵌入另需 801,912 字节。避开的单个 raw 单位阵分别为 36,992 和 43,468,488 字节；这是确定的数组大小，**不是进程峰值内存的实测降幅**。新根输入列数分别为 9/188，而旧原型为 68/2331。

101 个耦合点的缓存全谱扫描记录为 N4 0.0284 秒、N6 0.0421 秒。单次求谱已热身，但扫描表达式仍可能包含首次编译；不能由这些数字推算 N8 加速比。构造与验证时间也包含 JIT。没有测进程 RSS，没有对旧入口进行相同环境端到端配对基准，因此不声称实测总体加速。

物理检查：正交性、简单根湮灭、独立 Casimir singlet 投影一致性、Casimir 残差；Hd/Hp 分别与源算符作用一致且无泄漏；V0=-0.9437、-0.8904、0、0.31 四个点的全部 singlet 能量和源空间 H 回代残差。统一绝对容差 2e-8，实际数值见 `local_N*/validation_N*.toml`。

额外文件级独立复核：两个新进程重载后的 V0=-0.8904 谱与构造进程记录逐项完全相同；N6 在 V0=-0.9437 的全部 43 个能量与历史集群原型最大差 4.30e-13。记录见 `independent_cache_and_historical_check.json`。

## 运行

在 beta_v0.3.0 根目录，以下 `julia` 指 Julia 1.11.7：

```text
julia --compiled-modules=no --threads=4 research/so5_solver_adapter_20260921/run.jl build-verify 6 research/so5_solver_adapter_20260921/local_N6
julia --compiled-modules=no --threads=4 research/so5_solver_adapter_20260921/run.jl solve research/so5_solver_adapter_20260921/local_N6/operator_N6.jls -0.9437 -0.8904 0.0 0.31
```

缓存是本地 Julia Serialization 数据，只加载可信的自生成文件；依赖本适配器 schema=1 类型定义，跨 Julia/类型版本需重新生成。输出验证文件含缓存 SHA256。

## 尚未完成

- N8 直接生成完整 991 维目标空间及 991/987 诊断；本适配器故意不支持 N8。
- 无大空间展开的高阶配对/CFP 正交递推和 H 递推接入。
- 任意非 singlet SO5 表示的实际求谱与完整 KK/OPE。
- 大 N 性能、峰值内存和生产默认替换验收。

下一步可保留 `ReducedOperator` 的双算符/多耦合接口，用直接递推生成的 Hd/Hp 替换 `build_singlet` 的稠密核构造部分。已有 N4/N6 结果成为其可复用物理回归参照。

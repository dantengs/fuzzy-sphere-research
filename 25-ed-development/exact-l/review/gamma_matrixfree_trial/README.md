# 不显式装配的 ARPACK 小规模接入测试

2026-09-22。用户授权“先试一下”后实施；独立候选目录，不修改冻结代码、不提交集群任务。

## 结论

接入成功。callback_arpack.jl 使用本地 FuzzifiED 1.3.0 的 FuzzifiED_jll 所加载的同一个 Arpack_jll 动态库，复用仓库已有 Arpack Julia 封装的反向通信循环。只替换矩阵向量乘法入口；没有重写 ARPACK，也没有调用旧 GetEigensystem 的稀疏数组接口来完成 callback 求解。

这证明本地库级复用，不证明与 2026-09 集群历史二进制逐字节相同。适配器当前仅实现实对称、普通本征问题 mode 1，不含 shift-invert 或复数入口。

## 实际运行结果

- 64 维解析 Laplacian，最低四态，同初始向量、tol=1e-11、ncv=24：callback 与原版 GetEigensystem(OpMat) 最大能量差 4.44e-16；解析能量误差 3.37e-16；用独立原版稀疏乘法计算的最大残差 6.30e-14；子空间重叠最小奇异值 0.9999999999999984。callback 共 200 次 Hv，10 次更新迭代。仅对照路径保存稀疏矩阵，callback 路径不保存矩阵。见 interface_result.toml。
- 真实现有 DQCP 因子作用：N=4，L=0，g=-0.8904，局部 SO4 singlet 坐标维数 12，未选择 C/X。最低三态能量为 4.740913647855285、6.134169192031991、8.226342879869003；求解后新计算的目标坐标残差最大 1.0814e-14，正交误差 3.9139e-16。12 次 Hv。见 physical_result.toml。
- 物理算符每次 Hv 使用 9 个分组、196 个收缩任务；不存全局 H，不展开回原空间。唯一因子数值载荷 1280 bytes，scratch 数值载荷 208 bytes，action 对象 summarysize 21168 bytes。这些不是进程峰值或完整建基/求解内存。

## 严格边界

N4 测试借用冻结版本的 LocalFactorAction，包含多个 SO5 表示，不能称为独立单 R 后端。准备阶段仍借用既有 exact-L source 和局部基构造，仅迭代 action 不保留原 sector。不以此代替用户指定的最终 (L,R) 路线。

物理残差使用同一物理 action 的新计算，不是独立原空间物理验收；此轮不重复开发/验收群论。三个 Ritz 态通过残差不构成全部低谱和简并度完备性的证明。没有 KK、OPE 或 N8/N10 性能结果。N4 准备约 1.98 秒、求解约 0.29 秒均含编译，不作新旧速度比较。

## 复现

从仓库根运行，使用既有依赖，无下载或依赖版本变更：

```powershell
$env:JULIA_DEPOT_PATH = Join-Path (Get-Location) '.julia-depot'
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --project=review/gamma001_feasibility review/gamma_matrixfree_trial/probe.jl
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --project=review/gamma001_feasibility review/gamma_matrixfree_trial/physical_probe.jl
```

下一步的实际缺口是单一 (L,R) 独立坐标上的分块 Hv；求解器 callback 接口不再是阻碍。此次没有把更大空间求解筛选包装成最终实现。

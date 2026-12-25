# gamma_v0.0.1 — 单一表示的 matrix-free 开发版本

**开发已暂停（2026-09-22，用户明确要求）。** 保留当前代码和小 N 验证结果，不再推进 SO5 细分、gamma 扩展或相关新计算。后续转为独立研究最早 Exact-L 的内存优化，以及原始 DQCP 的 N10/N11 历史计算证据。

路线：指定 (L,R) → 独立目标坐标与约化矩阵元 → 分块 Hv → 原 FuzzifiED 使用的 ARPACK 库。当前完成小 N 数值后端；完整 KK/OPE 应用层尚未完成，不是 N10 生产版本。

## 运行入口

```julia
include("gamma_v0.0.1/src/channel.jl")
using .GammaChannel
result = solve_channel(4, 2, (0,0); Ne=8, g=-0.9437, nev=3)
result.states.values
result.states.residuals
```

R 明确使用 SO5 正交行长，不是 Sp4 权坐标；L 为普通整数角动量。g、nev 必须由调用者指定，不从 bootstrap 自动产生能窗或求态数。不隐含选择 C/X。原始能量态不能直接称为已识别的 primary。

当前支持 N=2/4，以及 R=(0,0) singlet、(1,0) vector、(1,1) adjoint。超出范围明确报错，禁止回退到大空间求解筛选。T=(2,0)及更高表示尚未实现。

## 实际计算流程

1. 从固定 SO5 表示的最小粒子数种子开始，递推加入 SO5 不变粒子对。每一层保留所需角动量多重度和约化 E/D 矩阵元。
2. 逐候选计算与已选独立耦合态的交叠，用压缩三角 Cholesky 因子确定独立坐标；不保存完整候选 Gram、其逆或完整 W。不变对递推保持单一 R，不需要每次 Hv 再投影。
3. 最后粒子层只构造目标 L 及密度算符必需的角动量中间块。不同 J 是算符因子分解的内部中间态，不是额外求解的谱 channel。
4. 公开入口使用 retain_history=false，每个后续层完成后释放前层 D/E 和已用完的三角因子。BlockHamiltonian 只持有目标相关 E/D 因子、耦合常数和复用 scratch；返回前释放坐标构造上下文的引用。迭代不装配 H，也不返回原始 Fock/exact-L 空间。
5. 调用已小测通过的 ARPACK callback，保留目标坐标中的求解残差。不是旧 GetEigensystem(OpMat,...) 原接口不加改动，而是复用它所加载的同一个 ARPACK 动态库。

三角因子仍需每块 r(r+1)/2 个数，RME 也可能稠密。本实现不把这部分称为零成本、线性存储或已解决大 N 扩展性。算符工作区是单次串行调用所有；不要并发共享一个 action 实例。准备阶段中间层为递推所需，不代表只产生最终一个L的全部准备数据。

## 测试与证据

- 最终集成复测（原路径 `results/all.toml`）：开启建基历史释放后，六个 N2/N4 channel 全部通过，最大目标坐标残差 2.70e-12；这是当前调用路径的结果。下面分组文件保留首次集成记录。
- singlet 集成结果（原路径 `results/singlet.toml`）：N2 L0、N4 L0/L2。
- vector 集成结果（原路径 `results/vector.toml`）：N4 L0/L1。
- adjoint 集成结果（原路径 `results/adjoint.toml`）：N4 L1。
- [测试入口](test_channels.jl)：目标维数与独立整数 character 核对、ARPACK 残差，无完整 H/W 装配。
- [坐标递推检查](test/coordinates.jl)：半填充所有L维数和必要RME恒等式。
- 种子独立 CAR 检查（原路径 `test/vector_seed_results.toml`）：非平凡两粒子种子检查，不能单独代替多体递推验收。
- N4 多体单态原始 CAR 检查（原路径 `../review/gamma001_feasibility/raw_car_results.toml`）：vector L0、adjoint L1 各最低一态；原始 H 残差分别约 2.30e-13、2.37e-13，并检查 SO5/轨道最高权。测试只展开一个向量，不生成完整 W/H，不参与生产 Hv。
- [独立数学审查](../../25-ed-development/exact-l/review/gamma001_feasibility/matrixfree_coordinate_review.md)。
- [原版库接入小测](../../25-ed-development/exact-l/review/gamma_matrixfree_trial/README.md)。

从仓库根使用既有环境运行：

```powershell
$env:JULIA_DEPOT_PATH = Join-Path (Get-Location) '.julia-depot'
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --project=review/gamma001_feasibility gamma_v0.0.1/test_channels.jl singlet
```

将最后参数替换为 vector 或 adjoint 可运行对应小测。所有准备/求解耗时包含本地编译影响，不能与旧集群任务作性能比较。未提交集群任务，未修改冻结 beta/alpha 代码或原生产结果。普通单向量 ARPACK 的低残差不证明简并谱完备。

按需物理请求约定（原路径 `REQUEST_DESIGN.md`）仍是上层 KK/OPE 的设计依据；本文更新了其中原先稀疏 OpMat 路线的实现状态。

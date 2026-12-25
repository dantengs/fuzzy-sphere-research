# gamma_v0.0.1 前置门槛核查

2026-09-22，独立重新核查。结论：原版数值接口可用；满足本次限制的目标坐标和 H 构造仍缺失，gamma 重构未完成。

## 已实测：原版矩阵接口

本地 FuzzifiED 1.3.0 / FuzzifiED_jll 1.2.4+0 已安装。`src/core/opmat.jl` 与 `review/legacy_jobs_94_96_68_120/source/FuzzifiED_opmat.jl` 的 SHA256 均为 `d6588444da12bc6af10c8e39e64ad98a8772e30584f5a7fda08c14b0e21b3076`。这是源码文件相同的证据，不是未知历史 Git commit 的替代品，也不证明 Windows 与旧集群二进制相同。

归档源码 25 行提供字段构造器，可直接传入 `dimd/dimf/sym_q/nel/colptr/rowid/elval`；129–137 行把数组传入编译库的实数 `diagonalisation_re` / `diagonalisation_init_re`。不必为新坐标伪造原 Fock Basis。

`opmat_interface_probe.jl` 实际构造 16 维解析三对角 Laplacian，只存 31 个下三角元素，用上述字段构造器调用原 FuzzifiED GetEigensystem，残差也由其编译 matvec 计算。没有构造完整稠密矩阵。

- 最低两本征值：0.03405380063219665、0.1350555411912886。
- 与解析值最大误差：2.220446049250313e−16。
- 残差：1.508713912210786e−15、2.3819604214564755e−15。
- 结果：`PASS_INTERFACE_ONLY`，见 `opmat_interface_probe.toml`。

这不是 SO5 模型，不是性能对照，也不提供目标矩阵稀疏性的证据。首次 probe 的全 1 初始向量只覆盖反射偶子空间，得到第 1、3 个本征值；已改成固定种子的随机向量。这个现象也说明不能把小残差当作低谱完整性。脚本中的报告变量曾遮蔽 `error` 函数，一并修正。

复现（PowerShell，工作目录为本仓库根）：

```powershell
$env:JULIA_DEPOT_PATH = Join-Path (Get-Location) '.julia-depot'
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --project=review/gamma001_feasibility review/gamma001_feasibility/opmat_interface_probe.jl
```

独立 probe Project 直接列出 FuzzifiED，Manifest 从根目录复制以复用既有版本；其中未使用的旧模型条目不参与此测试。未执行依赖解析或下载。运行需允许 Julia 读取现有本地依赖。

## 缺失：真正的单 (L,R) 坐标与矩阵元生成

|当前源码|实际能力|不能直接采用的原因|
|---|---|---|
|beta_v0.3.3/research/so5_local_exactl_20260921/basis.jl:208；action.jl|exact-L、局部两 SU2 spin-zero 的 SO4 singlet 因子作用|源仍含多个 SO5 表示；无单 R 坐标|
|beta_v0.3.3/research/N10_group_theory_20260921/singlet_projector_test.jl:129|有限 Casimir 多项式投影作用|报告明确无独立目标基、无 H；P 的 action 不是目标坐标|
|beta_v0.3.3/research/so5_joint_direct_20260921/basis.jl:130–146|真实小 N singlet CAR/约化递推|完整 dense G、eigen、W；D/E 也是 dense，违反本次限制|
|beta_v0.3.3/research/so5_joint_direct_20260921/action.jl:128–134|小目标 dense_components|逐列构造完整 Hd/Hp，违反本次限制|
|beta_v0.3.3/research/so5_solver_adapter_20260921/adapter.jl:50–76|N≤6 dense oracle|保存 Umat/W/B 及 dense H，不能变为新生产实现|

另一名全新科学复审智能体独立读查以上路径，结论一致。不能说现有工作“完全没有单 R 构造”；准确说法是没有同时满足本次全部约束、可直接复用的后端。

对称分解 H_space = direct_sum_(L,R) M_(L,R) tensor V_L tensor V_R 只迫使 H 在表示因子上为恒等，不保证 multiplicity 空间内 H_(L,R) 稀疏。现有 W 基的稠密结果不能排除别的结构基；也不能反过来假定更好的结构基必然稀疏。

## 继续所需的具体新工作（未执行）

最短候选是正交 fermionic CFP／耦合路径坐标，显式带 (n,L,R,alpha)，以递归局部变换消解反对称关系；再用约化二体矩阵元和选择定则直接累计唯一三角条目。它必须支持真实所需的中间表示及非平凡 R；现有纯 singlet pair 递推不能直接充当 vector 后端。

这项研发需要先实测连接数、实际非零数及正交化填充，不能靠阈值删小数伪造稀疏性。只有它提供完整独立坐标及实际 H 条目后，才有物理矩阵可送入已验证的 OpMat。若结果接近稠密，必须回报未达到所需路线，不能把 CSC 容器当作稀疏性验收。

本轮没有扩大到这一新的数学后端，也没有退回完整 W、大空间求解筛选、惩罚项或投影 Krylov。未计算 SO5 能谱、KK、OPE 或 N8/N10 性能，未改旧版本，未提交生产任务。

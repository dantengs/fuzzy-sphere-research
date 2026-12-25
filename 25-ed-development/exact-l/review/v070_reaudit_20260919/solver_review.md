# v0.7.0 求解器复审：小矩阵动态证据

日期：2026-09-19。范围仅为 `kimi-ds-gemini/packages/FuzzySphereCore/src/solvers.jl` 中 `solve_nullspace_projected`、`project_nullspace_subspace` 和相邻 QR 代码；未修改生产代码，未运行大 N。

审查身份：HEAD `9d3e84c27042a5982ca36b969ed6f870e26cd0f6` 加当前工作区修改。审查时 solvers.jl SHA256 为 `16B5D00314F11526E6E5866A0573BFFD697AE0BB21574838B15A50D1E047E402`。Julia 1.11.7，Julia/BLAS 均 1 线程。

已阅读根目录交接方案和 v0.7.0 最终交付报告。后者“全 Casimir 残差认证”“当整个空间目标维数确实不足才返回不足”“彻底捕获简并”“READY FOR PRODUCTION”不能由当前实现和测试支持。

## 动态复现摘要

所有矩阵均为 80 或 120 维；全部 H、C 为实 Hermitian 且彼此对易。脚本调用的是生产函数；独立参考直接作用完整矩阵或使用对角阵的解析谱。脚本及原始日志：

- `solver_counterexamples.jl`
- `solver_counterexamples.log`

| 用例 | 实际返回 | 独立正确参考 | 判定 |
|---|---|---|---|
| n=80，H=0，C=diag(0,2,4,…)，目标2，种子 (e1+e3)/√2，block=1 | converged；报告 C 残差 4.44e-16 | 完整 C 残差 **2**，tol_null=1e-8；真实目标 e2 被遗漏 | 错表示假收敛 |
| n=80，H=0，前四组 C 特征值均为(0,4)，第9项为2，余为4；默认 block=4，四个组内等权混合种子，nev=3 | converged，返回3态，null_dim=4；报告 C 残差均4.44e-16 | 完整 C 残差均 **2**；真实目标维数仅 **1** | 默认块宽也会错误凑满目标数量 |
| n=80，H=0，C=diag(0,20,…)，目标0，种子 √.999 e1+√.001 e2，block=1 | converged；报告 C 残差 .02≤.05 | 完整 C 残差 **.6324555320>.05** | 半正定零目标也受近似阈值影响 |
| n=80，H=I，C=0，nev=6，默认 block=4，无指定种子 | target_space_insufficient；只返回4态，null_dim=4 | 真实目标维数 **80**；任意6个正交态都是 E=1 的有效目标态 | 候选维数不足误判成真实目标不足；简并未完整处理 |
| n=80，H=diag(1:80)，C=0，nev=1，block=1，种子 e80 | converged，E=80，两个残差均0 | 最低目标能量为 **1** | 残差收敛无法认证最低谱；缺少补种子/完整性证据 |
| n=120，H=diag(1:120)，C=0，nev=6，其余默认 | not_converged；E≈[1.00015,2.00041,3.00772,4.01155,5.00113,6.12028]；最大 H 残差1.67999 | 最低六态能量1:6 | **正确拒绝**未收敛，但固定预算后没有继续改进机制；不记作假收敛缺陷 |

## S1 [P1] 所谓全 Casimir 残差仍然只是压缩残差

精确位置：`solvers.jl:701–705` 只计算 `C2_sub*y-c0*y`；`949` 原样复制这些数；`966` 用它们决定 converged。矩阵重载 `975–984` 已持有完整 C 算符，但仍只提供 `Q'CQ` 给主入口。主入口 `733` 的 callback 合约只返回压缩矩阵，因此没有足够信息计算遗漏的正交补分量。

若 Q 正交、v=Qy，则：

`||(C-cI)v||² = ||(Q'CQ-cI)y||² + ||(I-QQ')CQy||²`。

当前只计算右侧第一项。非零内部目标可由两侧表示混合产生完全准确的压缩特征值；前两个负例表明报告残差接近0时，完整残差仍为2，并可把真实目标维数1谎报为4。第三例说明这不只影响非零目标：PSD 零目标的精确核定理成立，但 `tol_null=.05` 接受的是近似核，不能直接把压缩残差当全残差。

建议：增加完整 Casimir action/逐态 residual callback，重建最终物理态后直接认证 `norm(C*v-c0*v)`；或显式提供 `(C-cI)^2` 的压缩二阶矩并有数值误差处理。不能仅修改返回字段名称、复用 `c2_dev` 或降低 tol_null 来宣称已修复。只有压缩矩阵时应明确“表示未认证”，不能给生产成功状态。

## S2 [P1] 简并 breakdown 后不补种子，把候选不足误报成目标不足

精确位置：`solvers.jl:841–843` 在 R 近零时立即结束；`930–934` 扩的是既有 Krylov 的 Ritz 候选窗口，不增加新的独立方向；`940–942` 和 `964–965` 无全目标维数证据即返回 `target_space_insufficient`。

在 H=I80、默认四个种子的反例中，第一步 R≈0 是正确的 Krylov breakdown，但只证明这四个方向已不变，不证明完整目标空间只有4维。代码返回 null_dim=4 并遗漏另外76个有效目标方向。原来的3维全简并测试不会进入这条路径。

建议：区分 `insufficient_candidates`/预算耗尽与已证实的 `target_space_insufficient`。保持 rank/deflation 信息，遇到 breakdown 时在已知空间正交补中补独立种子；需要的简并态数未满足时不可结束为真实维数不足。对目标维数的确定结论应来自完整表示约化或全空间证据。

## S3 [P1，最低谱语义] 精确激发态种子可得到错误最低能量而仍收敛

精确位置：`solvers.jl:756–761` 接收种子后，p=1 时 `779` 起的随机补种子循环为空；`841–843` 在精确本征种子处 breakdown；`966` 仅验证单态残差。H=diag(1:80)、e80 种子会得到 E=80 的 converged，最低值实际为1。

这不表示返回向量不是 H 本征态，而是生产选取最低目标谱时，输出缺少所需的低谱完整性证据。建议保留独立未种子方向、重启/补方向，并把“本征对已收敛”和“最低窗口已充分搜索/多重度证据”分开报告；参考仓库 `lowest_states` 对 seed 与 multiplicity_evidence 的处理理念。不能仅靠能量/H/C 残差宣告低谱完整。

## QR、正交和收敛预算的源码边界

- `637–651` 的 canonical_qr 总是保留 `min(n,p)` 列，未对部分降秩的 R 做 rank revealing deflation；`840–846` 只检查整个块范数而不是逐奇异值。此处是**源码风险**，本报告未把它单列为已复现错误输出。
- `834–838` 与 `898–901` 只对当前和前一块重正交，长递推时不存在对全部历史空间的正交性认证或 selective reorthogonalization；后面的 QR 能校正重建向量正交性，但不能自动证明遗漏简并态或 Ritz 窗口完整。
- 主流程只有固定 m_steps 的两遍递推，没有以未收敛残差驱动 restart/locking。120维对角例实际返回 not_converged，说明 H 的 tol 门禁是可确认的改善，但不构成可用于大体系的收敛能力证明。
- 不能把“两个块重正交/无restart”的源码观察直接升级为已证实的任意大 N 错误率或性能结论；本审查未做这类外推。

## 现有回归测试覆盖盲点

`solvers.jl:747–748` 在 `n <= max(m_krylov,8nev+24)` 时设置 **p=n**，构造全空间正交种子。现有3维简并、2维目标不足、2维复数测试都绕开有限块搜索的困难。`test/test_production_solver_regressions.jl` 中100维用例只验证极严 tol 下拒绝未收敛，不验证表示认证、简并完整性或默认预算有效收敛。

物理小体系能量回归的价值应保留；它们不能替代 n>72 的功能证据。新门禁应至少纳入本脚本前五类反例，同时从独立完整算符重新计算 Casimir 残差，不能只断言 solver 自报 residual。

## 复现命令与限制

在工作区根目录运行（PowerShell）：

```powershell
$env:JULIA_DEPOT_PATH='X:/research/fuzzy sphere计算优化/.julia-depot'
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=1 'review/v070_reaudit_20260919/solver_counterexamples.jl'
```

脚本中的断言验证的是缺陷能复现，不能称为“生产求解器测试全部 PASS”。本报告不认证真实大 N、不认证生产性能、不修改生产实现。S1、S2 及最低谱完整性问题解决前，不支持 v0.7.0 的准予生产裁决。


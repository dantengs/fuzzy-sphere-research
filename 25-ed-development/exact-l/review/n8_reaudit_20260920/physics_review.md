# N=8 回归物理门独立复审（2026-09-20）

## 结论与边界

**只修复三个启动错误后，还不能把这些 runner 的 `passed` 等同于恢复记录规定的物理门通过。** 本次发现一项已动态复现的 P1 验收阈值错误、一项已动态复现的 P2 态匹配误拒绝，以及一项未完成的 L² 残差证据要求。

先读了 `docs/N8_DQCP_CLUSTERSEU_RECOVERY_LOG_20260920.md`，随后审查当前工作树的 `n8_pipeline.jl`、`n8_legacy_regression.jl`、`n8_q11_global_regression.jl`、`n8_atlas_regression.jl`。HEAD 实查为 `286e2ac906b51473782d7495175ee61068c9872f`；源文件身份见下方 SHA256。这不是 r14 冻结部署的复验。

本次仅新增本审查报告及合成反例脚本；**未改生产代码、未运行 N=8、未访问集群、未提交作业或部署**。核心 solver / workspace 内存审查由另一工作项承担；此处未给资源预检结论。

## F1 / P1：物理门实际容差比记录要求宽，确实能产生假通过

要求来源：`docs/N8_DQCP_CLUSTERSEU_RECOVERY_LOG_20260920.md:115` 要求新态 H/L²/C² 残差 ≤ `5e-7`、Gram 缺陷 ≤ `1e-8`、新旧 E/L²/C² 逐态差 ≤ `1e-8`。

实际源码：

- `experiments/n8_pipeline.jl:10-12` 定义 H=`2e-7`、C²=`2e-5`、orthogonality=`2e-8`。
- `experiments/n8_legacy_regression.jl:53-55` 直接将上述值作为三个 runner 共用的 `N8_LEGACY_*_TOL`。
- `n8_legacy_regression.jl:269-273,385-399` 的 `action_verify_full` 用这些默认值作实际 full H / full C² / Gram 门；`:607-608` 用两个验证状态生成 `branch_pass`。
- 三个逐态比较器也直接用 C² 残差容差作 C² 新旧差容差：raw240 `:790-794,850-853`，q11 `:497-500,562-568`，Atlas `:417-420,501-504`。

因此 C² 新态残差门比文档宽 **40 倍**，Gram 门宽 **2 倍**，C² 新旧差门宽 **2000 倍**。H 门实际更严格，不构成此问题。

### 实际函数动态复现

反例脚本 `physics_counterexamples.jl` 直接截取并执行上述源文件中的常数、`action_verify_full` 与三个比较函数，未手写复制比较算法。

1. 2×2 合成问题：`H=I`，`C²=diag(0,2)`，`v=(cos(5e-7),sin(5e-7))`，E=1、目标 C²=0。实际 full C² 残差 `9.999999999999582e-7`，超过要求 `5e-7`，函数返回 `numerical_status="passed"`、`representation_status="passed"`。矩阵特征值为整数，且混合态残差由完整作用计算，非压缩期望值伪造。
2. 2×2 合成问题，`v=(sqrt(1+1.5e-8),0)`、`H=I`、`C²=0`。Gram 缺陷 `1.4999999908837935e-8`，超过要求 `1e-8`，仍返回上述两个 `passed`。
3. 12/40/72 行合成新旧谱，E/L²及整数 C² 标签完全相同，仅旧原始 C² 为标签加 `2e-7`。三个真实比较函数均返回 `pass=true`，尽管逐态差已经超过要求 `1e-8`。

第 3 项直接测试比较函数，不伪称通过了固定 raw240/Atlas 输入 SHA 门，也不声称真实基线当前存在该偏差；它证明比较门本身与合同不符。前两项直接测试生产验证器默认容差，足以证明其 `passed` 不保证规定物理阈值。

建议：明确独立的 `H_RESIDUAL_TOL`、`C2_RESIDUAL_TOL`、`GRAM_TOL` 和 `C2_MATCH_TOL`，按已同意的验收要求绑定三个 runner，禁止以同一 C² 常数同时代表残差门和逐态匹配门。补充高于阈值和等于阈值的真实函数行为测试，再跑小规模 actual-call smoke。不能通过仅改报告数字处理；若确需调整物理要求，应先明确论证并更新全部验收口径。

## F2 / P2：最近邻贪心态匹配会把合法的简并簇匹配判为不一致

位置：raw240 `n8_legacy_regression.jl:787-798`，q11 `n8_q11_global_regression.jl:494-516`，Atlas `n8_atlas_regression.jl:414-425`。

三个比较器均先按旧态能量顺序处理，每次在尚未使用的新态中挑能量最近者并删除；这个贪心算法不保证存在合法双射时能找到双射。

已动态复现：同一 tuple / ell / C² / 表示标签的二重近简并簇，旧能量 `[0, 0.9e-8]`、新能量 `[-0.8e-8, 0.1e-8]`。按序双射的两项误差均为 `8e-9`，小于 `1e-8`；两个簇的间距和簇中心比较也满足现有门。实际贪心却先把旧 0 配给新 `0.1e-8`，使旧 `0.9e-8` 只剩新 `-0.8e-8`，差 `1.7e-8`，最终缺一态。

把其余态设为完全一致且彼此分离，真实比较器输出：raw240 `11/12`、q11 `39/40`、Atlas `71/72`；三者 `pass=false`，而存在全部误差合格的双射。

这是**后续可能产生假物理 mismatch** 的确定性逻辑问题；未声称真实 N=8 已出现该能量配置。建议在每个能量簇、每个完整量子标签组内按能量排序配对；若日后需异质约束，则采用确定的二部图完全匹配。row CSV 应复用与簇判定一致的对应关系。

## E1 / 证据缺项：新态 L² 是构造标签，未独立测量 L² 残差

`n8_legacy_regression.jl:269-409` 的验证器只接收并作用 H、C²；`:621,638` 将 L² 写成 `ell*(ell+1)`，Atlas `:347-354` 也据 ell 构造 L²。q11 从共享分支记录直接继承该标签（`:798-806`）。恢复记录 `:115` 则要求新解的 L² 残差 ≤ `5e-7`。

因此三个 runner 的 L² 新旧数值差主要检验旧谱与新构造标签一致，**不是**新矢量 L² 完整作用残差。exact-L 基底若完全正确，该标签当然应成立；本次没有发现或动态证明 exact-L 构造有错，故不把这一项报告为已复现的坏物理态。需要独立的 exact-L 嵌入/最高权残差证书，或显式提升到可作用 L² 的基底后测量，否则结果应标记 `L2_residual_status=not_measured`，不能用现有 H/C² 门宣称三个残差全通过。

## 本次确认已有的保护

- raw240、Atlas 按物理 tuple、ell、表示/C² 标签及簇内 multiplicity 比较；q11 按已枚举的物理 sector、ell/C² 多重集比较，没有直接按 global rank 或旧 state index 匹配。
- 共享分支求解会扩展边界简并簇，要求至少两个 guards 或 compact basis 完全求解；不足则 branch 不通过。随后对包括 guards 的返回态执行 full exact-L H/C² 作用、范数与 Gram 检查。
- q11 明确把跨基底简并子空间验证标为 `not_comparable_missing_cross_basis_isometry`；其能量标签门不应被升级成完整向量门。
- 三个 runner 总体状态仍将 K/OPE/J/stress 等独立门保持未完成，没有从谱门自动推出全部 N=8 物理接受。

这些是静态调用路径确认，不替代 N=8 实测。guards 本身仍是有限谱窗启发式证据。

## 复现实验和身份

命令（在工作区根目录）：

```powershell
& 'C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe' --project=kimi-ds-gemini --startup-file=no --compiled-modules=no --threads=1 'review/n8_reaudit_20260920/physics_counterexamples.jl'
```

只使用 Julia 标准库及源码函数，不加载 N=8 operator 或 Slurm 上下文。首次默认沙箱运行遇 Julia `longpath: 拒绝访问`，经允许的小规模本地执行后完成；中途曾修正审查脚本截取 `struct` 时漏取 `end` 的范围错误。这两次初始失败均不是生产代码失败。最终运行 **exit 0，8/8 反例断言通过**。

注意这里的测试通过，含义是成功复现不符合预期的生产行为，不是物理门通过。脚本按当前源码行范围抽取真实函数，修改源文件后应核对范围及哈希。

最终 stdout：

```text
Actual tolerances: H=2.0e-7 C2=2.0e-5 orthogonality=2.0e-8
C2 residual=9.999999999999582e-7; numerical=passed representation=passed
Gram defect=1.4999999908837935e-8; numerical=passed representation=passed
C2 mismatch=2e-7 (> documented 1e-8), raw240/q11/Atlas pass=(true, true, true)
Sorted bijection max energy error=8.0e-9; greedy raw240/q11/Atlas pass=(false, false, false)
Matched row counts: (11, 39, 71)
Test Summary:                     | Pass  Total  Time
Unmodified runner counterexamples |    8      8  5.3s
```

实测源文件 SHA256：

| 文件 | SHA256 |
|---|---|
| n8_pipeline.jl | `1e4d9e4987d4e4c108e5e7e409e19cc0c8c41ba9457601aacaec6d025aee929b` |
| n8_legacy_regression.jl | `c965439d095fc062be9db3777dd41b21bf9bef28a00785d20dbb3eb3b5ba6aed` |
| n8_q11_global_regression.jl | `878901587feb48a983a88864af6156001f2d85a6afda57baa1abe62aff463321` |
| n8_atlas_regression.jl | `90847c66d0576976a5a904da1e029cc5adfa0f74be5bdcd7b8d201c2e06d9b3f` |

记忆只用于确定“全作用残差与谱窗独立验收”的审查方向；所有本报告缺陷和数字均来自当前源码和本次复现，不复用旧审查结论作现时事实。

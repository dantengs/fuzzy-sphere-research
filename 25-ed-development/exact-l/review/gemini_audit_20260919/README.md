# Gemini v0.5.3：物理正确性审查与可保留代码

审查日期：2026-09-19。对象：`kimi-ds-gemini`，提交 `a8d5c4cf909a69b400b0988e28f0d63c12f452b5`。

**结论：不能把当前新求解路径用于可信的生产物理结果。底层 Hamiltonian、Casimir 和若干优化有可复用价值；新选态、纯化、并行装配和结果认证存在已复现的错误。**

本次没有修改生产源码、提交集群任务或声称完成 N=11 验收。新增的是独立审查脚本、原始日志、机器可读结果和有尺寸限制的小体系参考入口。原测试会写 `results/o5_conformal.toml`；此次生成内容已保存到本目录，再按原 HEAD 内容恢复，文件 Git blob 一致。所有通过结论均限定于具体测试，不等同于整仓通过。

## 1. 实际物理反例

参数均为 DQCP `u1=1.0, v1=-0.8717, q1=q2=0`，目标 `C2=0`。L 是物理角动量，代码参数为 `two_L=2L`。

| 小体系 | 完整目标空间参考谱 | 原新求解器输出 | 判定 |
|---|---|---|---|
| N=3,L=0，取2态 | 3.259530126510192, 11.271269873489853 | 与参考相符，误差约 2e-15 | 此小例通过，不能外推 |
| N=4,L=0，取3态 | 4.938828309370863, 11.917275988948578, **16.923389999999937** | 4.938826221054403, 11.917275988948514, **21.545254545135556** | 漏掉第三态，最大 H 残差约 0.0454 |
| N=4,L=1，取1态 | **14.051689999999992** | **8.74212176426001** | 输出是 C2≈2 的态，完整 Casimir 残差≈2，错误表示 |

这些比较使用当前真实 `solve_dqcp_sector`，不是另写模拟算法。参考 H 来自当前块算符，并与独立费米 Fock 算术比较；C 来自完整生成元平方和的独立 Fock 计算，并与旧 action、新 streamed action、新 streamed Gram 互比。坐标嵌入共用单塔基底规范，因此不是完全无共享代码的第二套模型，但 H/C 多体作用的计算路线独立。

N=2/3/4 六个扇区（含带电扇区）均通过算符比较：H、C 的 Fock 差异、Hermitian 缺陷、[H,C]、串并行 H 差异和两种流式实现差异都小于 1e-8，实际最大值在 1e-12 以下。**不能将上述求解器失败归因于这些小体系的 Hamiltonian 物理公式错误。**

证据：[physical_checks.jl](physical_checks.jl)、physical_results.toml（原路径 `physical_results.toml`）、完整日志（原路径 `physical_checks.log`）。其中测试框的“6通过”指六个扇区的底层算符校验；原新求解器的失败数值另存，不表示它通过。

## 2. 必须隔离的缺陷

### P1：目标态不够时，主动混入其他表示

`packages/FuzzySphereCore/src/solvers.jl:659–664`：严格匹配数量不足 `nev` 时改为选最接近目标的 `nev` 个态，不再要求满足阈值；`null_dim` 也被错误地赋为这批混合态数量。必须返回目标不足/扩大搜索/明确失败，不能补非目标态。

### P1：Casimir 期望值不能认证任意目标表示

`solvers.jl:681,866–877` 与 runner 的 `c2_dev` 仅检查 `abs(<C2>-c0)`。反例 H=0、C=diag(0,2,4)、目标2、态 `(1,0,1)/sqrt(2)`：H残差=0，期望偏差约4.4e-16，**完整 `(C-2I)ψ` 残差=2**。当前双门禁会将这种诊断当作有效，实际目标态 `(0,1,0)` 未被找到。

应检查 `norm((C2-c0*I)*ψ)`。对于正半定 C2 的**精确零空间**，`ker(Q'C2Q)` 确实对应完整空间零空间；所以小空间零空间思路本身不是错。问题是近似阈值、错误回退、非零目标以及候选空间覆盖。

### P1：先按全空间能量裁窗，再筛对称性，可能删光目标态

`solvers.jl:712,772–775` 只重建最低 `max(nev+6,12)` 个 H Ritz 方向。目标表示可以在此窗口之外。增加 Lanczos 步数不等于扩大这个重建窗口；N=4,L=1 已实测失败。

### P1：seed“纯化”不保证目标，也没有验收

DQCP `observables.jl:632–654` 与 O5 `flavor_hw_iter.jl:101–110` 采用 `v <- [I-τ(C2-c0 I)]v`。当存在 λ<c0 的分量时，其相对幅度会增长，不是选择任意 c0 的谱投影。单态目标下，有限25步也不保证纯净；N=4,L=1日志在第25步仍打印 `<C2>≈0.167795`，之后继续求解。

O5还把谱上界硬编码成24，未证明对所有N成立。滤波可以作为受控初值启发式，但应有谱界、真正残差与失败状态，不能称为精确锁定表示。

### P1：tol和block_seeds不生效，简并态会漏

`solve_nullspace_projected` 接受 `tol`、`block_seeds`，函数体不使用二者进行收敛和多初始方向控制。H=I3、C=0、nev=3、block_seeds=3 实测只返回1态；低残差不能证明多重态完整。另一个对角矩阵反例在 tol=1e-30 时仍返回残差0.01374295的结果。

### P1：新并行组装存在真实竞态及线程池越界

`models/SO5DQCP/src/blocks.jl:124–136` 用 `threadid()` 索引缓存，却采用可迁移的动态任务。原仓库完整测试在普通4线程下实际报 `Multiple concurrent writes to Dict detected!`，位置是136行。`--threads=2,1` 则直接出现缓存索引越界。

修复应采用**任务/固定chunk独占缓存和收集队列**；只扩大thread数组不能解决任务迁移。数学分块和任务并行思想合理，这个实现不能原样提取。

### P1：恢复断点可能给新参数贴旧数据；空结果也会成功

`experiments/run_dqcp_sector.jl:10–24,50–61,106–128` 的断点没有保存或验证 N、L、电荷、耦合、目标Casimir、nev、代码版本。实测错参断点被跳过ED并标 `VALID/SUCCESS`；空values/residuals/c2_dev也被同样认证。脚本在正常后处理结束后删除断点，即使物理门禁失败；质量失败并不产生非零进程退出状态。

证据：operators_checkpoint.log（原路径 `operators_checkpoint.log`） 及两个 `checkpoint_*` 子目录。那些目录是**特意构造的负例夹具，禁止当物理结果使用**。

### P1/P2：可调用性与数据类型退化

- O5 `flavour_hw_nullspace` 默认 `num_th=nothing`，传给要求正数的 `exact_operator`，N3/N4均直接MethodError；显式传 `num_th=1` 或提供实C2后，又因 `FuzzySphereCore` 模块名未导入而UndefVarError（`flavor_hw_iter.jl:96`）。
- `solve_symmetry_projected` 无条件转发下游不支持的 `rng`，直接MethodError。
- 新求解器强制Float64缓冲，复Hermitian反例直接InexactError；O5中 `H : H` 不是类型转换。
- `ObservableSum` 新内构造器过窄，破坏 `action_workspace(C)` 和 `generator_candidates` 的常规调用。后者关系到后续共形生成元流程。
- Casimir/Gram中无条件`:static`循环，在非主线程或嵌套任务里报错，`parallel=false`也未消除该限制。

完整推导、精确位置和反例见 [solver_review.md](solver_review.md)、[operators_review.md](operators_review.md)。

## 3. 哪些内容可以保留

| 内容 | 当前证据与提取判断 |
|---|---|
| Exact-L四塔/块Hamiltonian、owner/row tile作用 | 六扇区独立Fock匹配，单线程原Exact-L回归101/101通过。保留数学与算符作用；新并行装配另隔离 |
| 流式Casimir `sum((B*V)'*(B*V))` | 相位由实/虚两部分正确合并；与独立C2匹配。保留公式和通道流式生命周期；不得将期望值当完整表示认证 |
| 流式完整C2*x | 六扇区与非流式action一致，可用于真正Casimir残差。大N重建成本尚未测量 |
| O5融合Hamiltonian装配 | N3/N4与独立分项装配比较：4线程最大误差约4.2e-16。可保留固定参数下融合组装；不能无证据声称生产加速比 |
| 实数表示、共享只读矩阵、去除构造临时表 | 小体系作用一致；可以保留在已验证的实表示中。复杂算符仍需保持相位与正确类型 |
| 实例私有workspace | 设计合理，避免全局缓冲互相覆盖；当前clone构造器与static限制必须修后再声明并发可用 |
| 双通三项递推重建 | alpha/beta与回放索引代数一致，确实可减少保存的Krylov向量。仅保留技术思路；不原样接收当前无重启、无简并覆盖、无收敛控制的生产求解器 |
| 原 `lowest_states` | 可作为已有求解组件，必须给出绝对残差上限atol并在正确目标空间中使用；低残差不是物理选态和完整性的替代品 |

不接受文档中的“全程零分配”“固定20GiB上限”“保证无OOM”“机器精度纯化”等无匹配证据的结论。流式投影仍有 `U_real/U_imag` 两个 `k_dim*m` 矩阵；两遍法后续仍持有候选矩阵及作用结果。Windows上的 `get_proc_rss_gib` 实际返回系统已用内存，此次日志的RSS数字**不能作为进程内存实测**。本次未做Linux峰值RSS或生产性能验收。

## 4. 已抽取的可运行参考入口

- [strict_dense_reference.jl](strict_dense_reference.jl)：独立于模型的小矩阵严格参考求解器，支持复Hermitian H/C；对完整目标空间对角化，检查目标数、H保持目标空间、完整H/C残差和正交性。默认维数上限256。**11/11测试通过**。
- [verified_small_dqcp.jl](verified_small_dqcp.jl)：复用现有块H和流式C2，绕开错误seed、能量裁窗和错误回退，调用上述参考求解器。明确限制N=2:4、维数≤256、Julia单线程且无interactive pool，避免已证并行组装竞态。**这不是N=11算法**。
- [verified_components_checks.jl](verified_components_checks.jl)：抽取入口及O5融合装配检查，**18/18通过**。O5坏接口异常被单独记录，18通过不代表新O5求解器通过。

用法（在 `kimi-ds-gemini` 项目环境、`--threads=1` 的Julia中）：

```julia
include("../review/gemini_audit_20260919/verified_small_dqcp.jl")
using .VerifiedSmallDQCP
r = solve_small_dqcp(4; two_L=2, target_casimir=0.0, nev=1)
r.values                  # ≈ [14.05169]
r.h_residuals             # 本次 < 4e-13
r.casimir_residuals       # 本次 < 1e-14
```

该入口验证小体系算符和选态，不替代独立Fock oracle，也不证明大N算符或性能正确。

## 5. 本次测试清单和复现

环境：Julia1.11.7，BLAS=1，Windows；原库不变。Julia可执行路径为 `C:/Users/researcher/AppData/Local/Temp/fuzzy-sphere-exactl-n8-20260914/runtime/julia-1.11.7/bin/julia.exe`，依赖depot为工作区 `.julia-depot`。在工作区根目录执行下列参数；将 `julia` 替换为该可执行文件即可。部分本机Julia运行环境读取需沙箱外执行，本次未下载依赖。

```text
julia --startup-file=no --compiled-modules=no --threads=1 review/gemini_audit_20260919/generic_checks.jl
julia --startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=4 review/gemini_audit_20260919/physical_checks.jl
julia --startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=1 review/gemini_audit_20260919/verified_components_checks.jl
julia --startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=1 kimi-ds-gemini/test/dqcp_exact_l.jl
julia --startup-file=no --compiled-modules=no --project=kimi-ds-gemini --threads=2,1 review/gemini_audit_20260919/operators_dynamic_checks.jl pool
```

- generic_checks.log（原路径 `generic_checks.log`）：7个原求解器反例，随后11项独立参考测试。反例打印出错误行为是**复现成功而非求解成功**；其中仅内存清理被替换为no-op，不改数值代码。
- physical_checks.log（原路径 `physical_checks.log`）：六扇区算符通过，原求解器失败如第1节。
- verified_components_checks.log（原路径 `verified_components_checks.log`）、结果（原路径 `verified_components_results.toml`）：单线程安全参考18通过。
- exact_l_single_thread.log（原路径 `exact_l_single_thread.log`）：55+6+33+7=101项通过。
- original_suite.log（原路径 `original_suite.log`）：普通4线程完整套件在155+9+55项通过后遇到并发Dict异常而中断；**整套未通过，后续模块未执行**。
- operators_pool.log（原路径 `operators_pool.log`）、operators_spawn.log（原路径 `operators_spawn.log`）、operators_constructors.log（原路径 `operators_constructors.log`）：线程池、后台任务和构造器错误实证。
- 4线程抽取入口测试曾18通过，结果另存 `verified_components_4thread*`；因完整套件随后证实竞态，不将一次成功认证为线程安全，最终入口已明确拒绝该配置。

## 6. 后续恢复生产的顺序

1. 先以独立小体系参考锁定目标谱、简并计数与全H/C残差；禁止空结果或错误表示补数。
2. 修复task-owned组装、构造器、O5导入/default参数和包装器，再跑跨线程数回归。
3. 重新设计受控目标子空间求解：目标先保留、真block/restart覆盖、收敛/正交认证，双通省内存只是其中一个可选机制。不要把固定25步滤波包装成精确投影。
4. 补齐断点身份、版本与结果完整性校验，质量失败必须形成机器可识别的失败状态。
5. 小体系独立oracle通过后，再分尺寸测Linux峰值内存、构造次数和完整求解时间，最后恢复N=11。

文档中存在测试不足、接口名与行为不一致以及夸大保证的明确证据；不需要推测此前模型的心理动机。今后的验收对象是运行行为、完整物理诊断和可追溯原始证据。

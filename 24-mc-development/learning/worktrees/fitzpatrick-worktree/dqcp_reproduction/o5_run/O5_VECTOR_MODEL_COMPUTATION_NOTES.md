# Ordinary O(5) vector model 计算与代码开发经验

> 更新日期：2026-09-06（Asia/Shanghai）  
> 当前主线：`codex/o5-fitzpatrick-improvement`  
> 本文只讨论六 flavour、`Ne = N_orb` 的 ordinary O(5) vector model；SO(5) DQCP 不是同一模型，不能混用 Hamiltonian、扇区、本征态、OPE 或缓存。

## 1. 文档目的与结论边界

本文记录从小尺寸直接能谱/耦合扫描，到 Fitzpatrick 共形生成元优化，再到 N=9、N=10 大规模精确对角化的主要经验。目标是让后续维护者能够回答四个问题：

1. 当前到底算了什么，哪些结果已经通过数值门；
2. 为什么从“按能量序号识别态”转向 Fitzpatrick 后处理；
3. 哪些代码和集群问题曾导致失败或潜在错误，如何防止复发；
4. N=10 下一步在什么条件下才能继续。

必须始终区分以下三层状态：

- **作业成功**：进程退出码为 0，产物和资源日志完整；
- **数值验收**：残差、正交性、缓存身份、截断和阈值审计通过；
- **物理验收**：态的 primary/descendant 身份、临界耦合、有限尺寸趋势和连续极限都得到独立支持。

当前 N=6--9 的 Fitzpatrick 结果属于固定耦合下的数值诊断；N=10 仍在构建 coarse 七扇区缓存。所有相关产物都应保持 `physical_accepted=false`，不能因 Slurm `COMPLETED` 或局部门通过而自动升级为临界 O(5) CFT 数据。

## 2. 不可混淆的代码路线

| 路线 | 主要入口 | 用途 | 当前判断 |
|---|---|---|---|
| 直接能谱与耦合扫描 | `o5_vector_scan.jl` | 构造 Hamiltonian、扫描 `(U1,h1)`、按 `L²/C2` 和谱学规则识别低能态 | 适合找候选区和做回归；高能混合态、avoided crossing 和 descendant 身份不够稳健 |
| paper-scale ED | 独立分支 `codex/o5-paper-scale` | 分 sector/block 扩大 N、降低单任务内存、支持断点与 merge | 架构可复用，但其缓存、参数签名和结果不能直接当作 Fitzpatrick 缓存 |
| Fitzpatrick 主线 | `o5_fitzpatrick_generator.jl` | 在已有低能本征空间拟合 `P+K`，用 `K†K` 重组 primary/descendant 和 OPE 权重 | 当前主线；不改变 Hamiltonian 和裸本征值 |
| N≥11 MPS/DMRG 原型 | `o5_dmrg_n11_prototype.jl`（paper-scale 分支） | 绕开 64-bit Fock 编码上限 | 尚未完成 ED 对照、bond-dimension 收敛和 excited-state 子空间重对角化，不是生产结果 |

直接扫描与 Fitzpatrick 路线可以共享物理构造和部分回归，但必须保留 branch、commit、运行参数和结果目录边界。尤其不要把旧的 `Delta_stress=3` 标尺表与当前 Fitzpatrick continuation 的 `Delta_current=2` 表直接拼成一条有限尺寸序列。

## 3. 固定的物理与数值口径

### 3.1 模型

模型使用六个最低 Landau level 费米子 flavour：五个构成 O(5) vector，一个为 singlet，

\[
N_f=6,\qquad N_e=N_{\rm orb}.
\]

当前实现的 Hamiltonian 为

\[
H=\int_{S^2}d\Omega\left[(n_{\rm tot})^2
-U_1\sum_{a=1}^{5}V_a\nabla^2V_a+h_1n_{00}\right],
\qquad V_a=\psi_a^\dagger\psi_0+\psi_0^\dagger\psi_a.
\]

当前大规模 Fitzpatrick continuation 固定

```text
U1 = 0.197
h1 = -0.0985
Delta_current = 2
Delta_max = 4.2
eig_tol = 1e-8
ncv = 0  # 实际按保留态数自动选取，并要求 ncv >= nev + 2
Julia/OpenBLAS threads = 1
FuzzifiED native threads = 48
Julia = 1.10.12
FuzzifiED = 1.3.0
```

`(0.197,-0.0985)` 是低尺寸低 cost 谷中的共同耦合，不是已经证明的精确临界耦合。current 或 stress 被用来定标后，它们不能再作为独立预测量。

### 3.2 当前 Fitzpatrick 扇区

coarse 点需要七个精确身份的缓存：

```text
00p, 00m, 10p, 10m, 20p, 20m, 11m
```

其中 N=10 的保留态数为：`00m=96`、`11m=24`，其余为 48。缓存文件名使用完整量子数标签，而不是仅使用上述简写；简写只适合人类阅读和调度表。

### 3.3 Fitzpatrick 优化做什么、不做什么

实现用 density、gradient、field 三个 `ell=1,m=0` 微观候选项拟合

\[
\Lambda_z=P_z+K_z,
\]

再按能量升降方向构造 `K_z`，在标量低能子空间对角化

\[
K^\dagger\!\cdot K=3K_z^\dagger K_z.
\]

它能在相同量子数的混合窗口内旋转基底，重新分配 primary、descendant 和 OPE 权重，但不会改变原始 Hamiltonian 本征值，也不会补出没有计算的态或矩阵元。若

\[
|\widehat a\rangle=\sum_i U_{ia}|i\rangle,
\]

则 OPE 随同一正交/酉变换重组：

\[
\lambda_{\phi\phi\widehat a}=\sum_i U_{ia}^*\lambda_{\phi\phi i}.
\]

完整子空间中的总权重不应凭空增加。最低 `S`、`T2` 等一维候选空间没有非平凡旋转自由度，因此 `lambda_raw == lambda_K` 只是回归检查，不能宣传为 OPE 改善。

## 4. 为什么需要 Fitzpatrick 路线

早期直接扫描证明了六-flavour Hamiltonian、O(5) Casimir、最高权分块和低能共形塔能够工作，但也暴露了以下限制：

- 仅按能量序号、近整数 descendant gap 和表示标签追踪高能态，在 avoided crossing 或同量子数强混合时会交换标签；
- stress=3、current=2 或 Appendix-B cost 中的量若已参与定标/调参，就不是独立物理检验；
- 网格最优点若落在边界，只说明搜索区域未闭合，不能当作局部极小值；
- 小尺寸 `1/N_orb` 线性拟合可作诊断，不构成可信误差棒；
- O(5) 并没有可直接复现的已发表临界耦合，项目结果是独立推广而非已知 O(5) 数字的复现。

Fitzpatrick 路线把问题改写为“在已计算的低能子空间内，用近似共形代数选择更物理的基底”。三条拟合约束与三个候选项可近乎精确插值，因此训练 residual 很小本身不是强证据；真正有预测力的是未参与拟合的 `phi`、`T2` descendant fidelity、singlet descendant 归一化、截断闭合和跨 cutoff 稳定性。

## 5. Fitzpatrick 计算的关键设计

### 5.1 source、target、anchor 截断必须分开

- `nstates`：source sector 中保留的低能态数，决定可分析的 primary/混合窗口；
- `target_nstates`：`phi`、`T2` 等 `ell=1` target 谱的深度，决定 `K|psi>` 中间态求和是否闭合；
- `anchor_nstates`：singlet `Ry=-` 谱的深度，用于包住拟合所需的 descendant anchor。

三者物理作用不同。统一增加所有扇区会浪费大量内存和本征求解时间，也掩盖到底是哪一种闭合不足。

N=8 是最清楚的反例：`anchor=64` 只保留两个 `ell=1` singlet，最高能级仍低于目标 `Delta_S+3`，所以 `d3singlet_bracketed=false`；增至 `anchor=96` 后出现目标上方的第三个态，`generator_fit_accepted=true`。两组主要谱/OPE 数值虽相近，64-state 结果仍只能作为失败诊断。

### 5.2 阈值不能替代谱隙检查

`k2_threshold` 只能在 `K†K` 谱存在稳定间隔时使用。每次必须同时记录并比较：

- `k2_spectrum_*`；
- `threshold_dim_*`；
- `k2_gap_*`；
- source/target/anchor cutoff audit；
- 多个阈值平台，而不是只看 nominal threshold。

N=9 使用 `0.1/0.25/0.5/0.8` 做了平台检查；这些阈值下的稳定性是局部数值证据，仍不是连续极限证明。

### 5.3 简并子空间必须显式处理

FuzzifiED/ARPACK 在真实 N=6 测试中返回过最大重叠约 `0.398` 的简并本征向量。直接缓存或测量这些向量会破坏正交性和态标签。

当前修复只在严格的等能簇内工作：

1. 对簇内向量做满秩 SVD 正交化；
2. 在该子空间重对角化投影的 `L²`；
3. 在等 `L²` 子簇中继续重对角化 `C2`；
4. 用 Hamiltonian Rayleigh quotient 重算能量和残差；
5. 禁止混合不同能量簇，跨簇重叠过大时 fail closed。

不能通过放宽正交阈值或把相邻小能隙“链式”并入一个大簇来掩盖问题。独立 ARPACK 调用在截断边界选中不同简并向量是允许的 cutoff-subspace nondeterminism；验收应比较稳定低能子空间和物理量，而不是要求边界上每个向量逐列相同。

## 6. 缓存、恢复与可复现性

### 6.1 两种“热启动”必须区分

- **ground-state seed**：只提供下一次 ARPACK 初始向量；Hamiltonian 和全部本征态仍会重算，不是完成缓存，也不是 Krylov 断点；
- **full eigencache**：保存某个精确 sector、参数和态数下的完整低能本征系统；命中后可零 eigensolve 重建 point。

精确基态 seed 用于多态求解时必须加入确定性小扰动并重新归一化，否则 Krylov 空间可能被困在一维不变子空间。已有 N=6--8 benchmark 表明 seed 的 eigensolver 加速约为 `1.015x/1.271x/1.064x`，但 N=8 的端到端加速仅 `1.004x`：Basis、算符、生成元和 `K†K` 构造已经占主导。因此不能把“热启动”描述成普遍的总时长加速。

### 6.2 full eigencache 是严格身份对象

缓存身份至少绑定：

- `N_orb`、完整 sector 量子数、basis fingerprint 和维数；
- `U1/h1`、模型常数和填充；
- 精确请求态数、`eig_tol`、请求/实际 `ncv`；
- Julia、FuzzifiED、Manifest、关键源文件哈希；
- 数据字节数、完整数据 SHA-256 和 canonical identity digest。

因此不能把 96-state 缓存切片或改名冒充 48-state 缓存，也不能只凭文件名/大小判断可复用。completion marker 必须绑定数据哈希与 identity digest；receipt 自身也有完成哈希。

### 6.3 并行单位是独立 cache shard

当前 eigencache 的 writer lock 覆盖整个 cache 目录，而不是单个文件。不同 sector 若共享同一 cache 根目录并发写入，会被锁串行化或发生不安全竞争。N=10 的正确并行方式是：

- 每个 sector 一个唯一 result root 和 cache directory；
- 一个 cache 目录始终只有一个 writer；
- sector 之间跨节点并行；
- 所有 shard 完成并独立验收后，再用只读 merge 汇总。

merge 对七个源重新检查 receipt、marker、数据 SHA、完整 identity 和 canonical digest。合并使用同一文件系统内的 hard link，并通过原子目录 rename 发布，避免复制百 GiB 本征向量，也避免产生半完成目标。最终目录必须恰好包含 expected seven，不能接受缺失、额外、混合版本或篡改的缓存。

## 7. 计算里程碑与资源实测

### 7.1 N=6--8

N=6--8 完成了历史回归、current-scale coarse/fine 比较、threshold 检查和 cache-only replay。Fitzpatrick holdout fidelity 明显改善：`phi` 约从 `0.85--0.88` 提升到 `0.994`，`T2` 约从 `0.94--0.96` 提升到 `0.997`。这支持“生成元方向更接近 CFT descendant 映射”，不代表裸能谱得到改善。

N=8 必须使用 `anchor=96` 才通过 anchor bracket；`anchor=64` 的结果不应列入物理接受序列。

### 7.2 N=9 完成点

Slurm job 74 已退出 0，`failed_checks=0`，最终阶段为 `n9-numerical-diagnostics-completed`。coarse `48/48/96` 与 fine `64/64/128` 均通过 point gate，source/target/anchor 独立 cutoff 审计和四阈值平台通过。实测峰值约 `25.27 GiB`，cache 总量约 `24 GiB`，总墙钟约 `6 h 38 min`。

fine 点的数值锚点如下，仅作为固定耦合有限尺寸诊断：

| 量 | N=9 fine |
|---|---:|
| `Delta_phi` | 0.5063200498787682 |
| `Delta_S` | 1.5466885837427622 |
| `Delta_T2` | 1.1688504152571928 |
| `Delta_stress` | 2.876466604959882 |
| `Delta_current` | 2 |
| `Delta_Sprime` candidate | 3.46632178516386 |
| `lambda_phi_phi_S` | 0.30211760104795476 |
| `lambda_phi_phi_T2` | 0.8589476411811271 |
| `lambda_phi_phi_Sprime` candidate | 0.015572080439433426 |
| `phi` holdout fidelity | 0.9942756217013069 |
| `T2` holdout fidelity | 0.9966395705171213 |
| descendant reference fidelity | 0.9999999999997229 |
| `K2/CFT` ratio | 0.9621094171715723 |
| descendant energy variance | 0.02251642754821493 |

### 7.3 N=10 pilot

成功 pilot 为 job 78，范围仅为 `00p/48`：

```text
dimension = 47,451,204
max H residual = 5.231421657975655e-11
eigensolve = 18,357.08 s  (~5 h 06 min)
cold total = 23,885.43 s (~6 h 38 min)
cold peak RSS = 165,827,956 KiB (~158.15 GiB)
cache = 21,637,405,992 bytes (~20.15 GiB)
cache-only replay = 1,931.53 s (~32 min 12 s)
replay peak RSS = 43,058,348 KiB (~41.06 GiB)
```

该 pilot 只给出了一个 sector 的资源上界，不能据此证明七个缓存同时载入并构造 generator/OPE 时内存安全。

### 7.4 N=10 coarse shard wave（截至 2026-09-06 核验）

生产快照为 `fitz_f7e1013`，commit `f7e1013eaf1b36450f4eb0c657a36cae3d7b4491`。运行前通过 41 个 Python 测试、Bash 语法、源文件一致性、20.15 GiB pilot 数据哈希/头部/canonical identity replay 和 scheduler dry run。

五个新 shard 已完成并通过完整性门：

| sector | states | Hilbert 维数 | eigensolve | peak RSS | cache | 最大 H residual |
|---|---:|---:|---:|---:|---:|---:|
| `10p` | 48 | 40,153,765 | 1.476 h | 135.72 GiB | 17.05 GiB | 1.33e-9 |
| `10m` | 48 | 40,153,765 | 2.068 h | 136.68 GiB | 17.05 GiB | 7.08e-10 |
| `20p` | 48 | 24,787,637 | 0.949 h | 87.85 GiB | 10.53 GiB | 4.69e-10 |
| `20m` | 48 | 24,776,862 | 1.004 h | 88.03 GiB | 10.52 GiB | 3.01e-10 |
| `11m` | 24 | 34,338,507 | 0.494 h | 110.98 GiB | 8.44 GiB | 5.75e-9 |

调度状态：

- job 112：`00m/96`，Intel 节点，450 GiB，核验时已运行约 10 小时，尚无 `exit.meta`；
- jobs 113--117：上述五个 shard 已退出 0；
- job 118：merge，真实依赖为 `afterok:112:113:114:115:116:117`，当前等待 job 112；
- 已验证 pilot `00p/48` 作为第七个源参与 merge；
- AMD4 始终排除。

因此当前准确表述是：**N=10 coarse 的 6/7 个 sector 数据已经存在（含 pilot 00p），但 expected-seven merged cache 尚未发布，全点 generator/OPE reconstruction 也尚未执行。**

## 8. 已遇到的代码与运行问题

| 问题/症状 | 根因 | 修复与防复发措施 |
|---|---|---|
| 简并本征态最大重叠约 0.398 | native ARPACK 返回的简并基不保证满足后续要求的正交/守恒量本征基 | 仅在严格等能簇内 SVD 正交化，再按 `L²/C2` 重对角化；重算 H/label residual；跨能簇重叠异常则停止 |
| FuzzifiED 1.3 native `*neupd` 可能越过 wrapper 缓冲区写 scratch column | Julia wrapper 只按 `nev` 分配，native 路径可能写 `nev+1` | `safe_fitz_get_eigensystem` 为 eigenvalue/eigenvector 多分配一列，`GC.@preserve` 保活，只暴露前 `nev` 列，并要求 `nev+2 <= ncv` |
| `OpMat` 乘 `SubArray` 失败 | native/包装器需要 concrete contiguous vector | 在算符作用前显式构造 `Vector`；不要把 view 直接传给 native 接口 |
| 精确基态 seed 使多态 ARPACK 陷入一维 Krylov | 初始向量恰为本征矢 | 加确定性相对噪声 `1e-6` 后归一化；seed 只作初值，不能当完成态 |
| mixed cold/cache 结果集合出现 schema/order 异质 | Julia `NamedTuple` 字段顺序参与类型，普通向量推断不稳 | 显式使用 `Vector{NamedTuple}`，并让 cold/cache 返回同一字段集合 |
| N=8 `anchor=64` 看似结果稳定但验收失败 | 谱没有包住 `Delta_S+3` anchor；rank 满不等于物理闭合 | 将 anchor 增至 96；把 bracket/closure 设为独立硬门，失败时 improved 列仅作诊断 |
| 第一次 N=10 job 75 立刻失败 | Intel 节点没有 `/usr/bin/time`，数值程序尚未启动 | commit `86f951b` 引入 Python `RUSAGE_CHILDREN` 资源监视器，保留 child exit code；先做节点 smoke test |
| 多 sector 并发共享 cache 根目录 | writer lock 粒度是整个目录 | 每 sector 唯一 shard cache；同一目录禁止多 writer；完成后只读 merge |
| 想用 96-state 缓存代替 48-state 缓存 | 缓存 identity 包含精确请求态数和实际 `ncv` | 禁止切片、改名或隐式降阶；每种截断生成独立身份 |
| Python shard validator 初版不能独立重算完整 canonical identity | 仅校验字段/文件名仍可能与 writer canonicalization 偏离 | 增加 `verify_fitzpatrick_cache_identity.jl`，使用与 writer 相同的 sorted-TOML canonicalization 独立重算 digest |
| validator 找不到真实 N=10 cache | 实际文件名含完整量子数 tag，不是 `00p/10m` 简写 | commit `31857c7` 增加 `cache_sector_tag`，验证完整 tag、marker 和嵌入身份 |
| AMD4 安全检查误报 | 初版 grep 整个 `scontrol`，正确的 `ExcNodeList=AMD4` 也被当成使用 AMD4 | 只解析有效 `NodeList/ReqNodeList`；保留 `ExcNodeList=AMD4` 作为正向证据 |
| immutable snapshot preflight 在提交前失败 | `sha256sum -c` 从 login cwd 解释 manifest 相对路径 | commit `f7e1013` 在 snapshot 根目录内执行校验；失败 control 目录保留，不覆盖重用 |
| PowerShell 到远端 shell 的 grep 引号被改写 | 多层 quoting 令 pattern/word boundary 语义变化 | 使用简单、分步、无歧义的精确字段检查；提交前保存 dry-run 与 effective `scontrol` |
| 因用户队列非空而错误阻止 O(5) 提交 | `test -z "$(squeue -u $USER)"` 把无关 DQCP job 也视为冲突 | 只检查本项目 job 名、输出根和 cache writer 冲突；无关作业可以共存，由 Slurm 排队 |
| merge 可能误收缺失/旧/篡改 shard | 只数文件或只信 marker 不足 | expected-seven 严格集合、逐源重新哈希和 identity replay、同文件系统 hard link、原子 rename；merge 使用真实 `afterok` |
| Windows 生成的 Slurm 脚本出现 CRLF | Bash 节点不能可靠执行 CRLF entry point | `.gitattributes` 固定 `*.sh text eol=lf`；`git -c core.autocrlf=false archive`；远端 `bash -n` 为部署门 |
| Windows sandbox 中临时目录测试失败 | 测试需要创建/访问 sandbox 不允许的临时目录 | 明确区分权限失败与数值失败；在获准环境重跑全套测试，不把权限错误当通过 |
| 多 Julia 进程并发预编译触发 pidfile/缓存锁问题 | Windows 共享 depot 编译缓存竞争 | 验证时使用固定 runtime/depot，必要时 `--compiled-modules=no`；生产快照固定 Project/Manifest |
| warm-start 只加速 eigensolver，却被误解为总流程加速 | N≥8 的固定成本由 Basis/算符/生成元构造主导 | 同时记录 eigensolve 和 end-to-end 时间；未做重复统计时只报告 single-run benchmark |

## 9. Slurm 并行与资源规划经验

1. **先实测单 shard，再增加并发。** N=10 pilot 证明 `00p` 冷算约 158 GiB RSS；不同 sector 的实测峰值差异很大，不能仅按 Hilbert 维数线性猜测。
2. **并行化 sector，不并发写同一 cache。** N=10 同时占用 Intel 与 AMD1--3；AMD0 被无关 job 占用时，让 `10p` 正常排队，释放后自动启动，随后通过 `afterok` 释放 `11m`。
3. **依赖必须是 scheduler 事实。** merge job 的 `afterok` 要在 effective `scontrol` 中核验，不能只写在说明文本里，也不能使用 `afterany`。
4. **内存而非 CPU 数常是第一约束。** Julia/BLAS 固定单线程，CPU 主要分配给 FuzzifiED native OpenMP；节点独占是为了内存和可重复资源计量。
5. **保留失败目录和新建唯一 run label。** job 75、错误 snapshot preflight 和旧部署都作为证据保留；重试使用新目录，防止旧 marker 被误认为新成功。
6. **低内存/维护节点不用于大 ED。** 新加入的小内存节点即使认证成功，也不意味着适合 N=10；调度必须基于 Slurm `RealMemory`、节点状态和 pilot RSS。
7. **共享文件系统容量要在提交前量化。** hard-link merge 避免数据复制，但每个新 identity 仍会产生新的大型本征向量；提交 fine cutoff 前要重新检查 NFS 空间。

## 10. 验收层级与推荐检查顺序

每个新计算应按下列顺序 fail closed：

1. **来源**：clean commit、Project/Manifest、四个数值 Julia 源、runtime 和 archive SHA；
2. **启动**：节点/partition/CPU/memory/排除节点符合设计，资源监视器 smoke test 通过；
3. **本征系统**：有限数值、正交性、H residual、`L²/C2` residual、简并簇处理；
4. **缓存**：完整量子数 tag、精确态数、canonical identity、数据 SHA、marker/receipt SHA；
5. **shard**：冷 eigensolve 时间为正、资源日志 child exit=0、结果目录唯一；
6. **merge**：exact expected set、逐源重新校验、真实 `afterok`、原子发布；
7. **point reconstruction**：七个 cache hit、零 eigensolve、当前标尺和固定耦合一致；
8. **Fitzpatrick 数值门**：constraint rank/condition、holdout fidelity、anchor bracket、closure margin、`K†K` 谱隙；
9. **稳健性**：source/target/anchor 独立 cutoff 和 threshold platform；
10. **物理门**：coupling dependence、跨 N 态追踪、primary/descendant 连续性、OPE 规范和连续极限。

`exit_code=0` 只覆盖前几层，不能替代后面的检查。

## 11. 当前未完成事项与 N=10 放行顺序

### 11.1 立即阶段

1. 等待 job 112 `00m/96` 完成；检查 `exit.meta`、`sector_receipts.csv`、resource log、数据 SHA 和 canonical identity；
2. 让 job 118 通过现有 `afterok` 自动执行；确认 merged 目录恰好七个缓存且 hard-link inode 关系成立；
3. 汇总七个 sector 的 cache bytes、冷算 RSS、replay RSS，建立“同时载入 + generator/OPE 小矩阵”的保守内存包络。

### 11.2 coarse point

只有内存包络安全后，才提交独立 cache-only N=10 coarse point：

- 必须七个 cache hit、零 eigensolve；
- point gate、source/target/anchor closure、threshold platform 必须全部通过；
- 若 generator fit 或 bracket 失败，只扩大对应 cutoff，不盲目重算全部 sector。

### 11.3 fine 与物理解释

coarse 通过后再设计 fine 身份。fine 不能通过 coarse 缓存切片或重命名得到。随后仍需：

- 持久化完整 generator-candidate/OPE 小矩阵 refit bundle，而不只是固定生成元的 compact projection TOML；
- 比较跨 cutoff projectors/subspaces，而不只比较几个标量输出；
- 检查 coupling 邻域和跨 N 态连续性；
- 处理 OPE 微观算符归一化、O(5) 分量因子、相位和球面到平直空间因子；
- 在可控尺寸序列上做外推并给出系统误差。

在这些步骤完成前，`S'`、高能 primary 和相关 OPE 都应写作 candidate/diagnostic。

### 11.4 N≥11

六 flavour ED 在 `N_orb=11` 时有 66 个 fermion modes，超过当前 `Int64` Fock-state 编码。后续若走 MPS/DMRG，必须作为独立验证路线：先在 ED 可达尺寸比较能量、`L²/C2`、`kappa_Lz` 和 bond dimension，再实现 excited-state 子空间重对角化、sector merge 和 OPE。现有原型不能直接生产 N=11 物理表。

## 12. 提交/恢复前检查清单

### 代码与快照

- [ ] 当前分支、HEAD 和工作树状态已记录；
- [ ] Project/Manifest、Julia、FuzzifiED 和关键源 SHA 已固定；
- [ ] shell 文件为 LF，远端 `bash -n` 通过；
- [ ] 数值源与最后一个成功基线做 byte-for-byte 对照；
- [ ] 使用新的、不可覆盖的 result/control label。

### 数值参数

- [ ] `N_orb/nf/Ne/U1/h1/current-or-stress scale` 明确；
- [ ] 每个 sector 的完整量子数和精确态数明确；
- [ ] source/target/anchor cutoff 分别记录；
- [ ] `eig_tol/requested ncv/effective ncv/native threads` 记录；
- [ ] `physical_accepted=false` 为默认值。

### 调度与存储

- [ ] 节点状态、`RealMemory`、NFS free space 已检查；
- [ ] 每个并发 writer 使用独立 cache 目录；
- [ ] `afterok`、NodeList/ReqNodeList 和排除节点从 effective job 中复核；
- [ ] 不因用户队列中存在无关作业而误阻止提交；
- [ ] 不取消或修改不属于本 O(5) wave 的作业。

### 结果

- [ ] `exit.meta`、resource log、receipt、completion marker 齐全；
- [ ] 数据 SHA、bytes、identity digest、完整 sector tag 一致；
- [ ] eigensystem residual/orthogonality 通过；
- [ ] cache-only replay 为全 hit、零 eigensolve；
- [ ] cutoff/threshold 审计与物理接受状态分开报告。

## 13. 关键文件和提交

核心代码：

- `o5_vector_scan.jl`：模型、直接扫描与低能谱识别；
- `o5_fitzpatrick_generator.jl`：生成元拟合、`K†K` 投影和 OPE 重组；
- `o5_fitzpatrick_hotstart.jl`：安全 native eigensolver、seed 和简并态处理；
- `o5_fitzpatrick_eigencache.jl`：full-state cache 和身份协议；
- `check_fitzpatrick_scale_point.py`：cache-only point gate；
- `check_fitzpatrick_sector_shard.py`：shard 数据/资源/身份门；
- `verify_fitzpatrick_cache_identity.jl`：独立 canonical identity replay；
- `merge_fitzpatrick_cache_shards.py`：expected-seven hard-link merge；
- `fitzpatrick_n10_sector.slurm.sh`、`fitzpatrick_n10_merge.slurm.sh`：N=10 执行入口；
- `submit_fitzpatrick_n10_scale.sh`：唯一推荐的 N=10 coarse wave release path。

关键提交：

| commit | 作用 |
|---|---|
| `dbd65f0` | ordinary O(5) Fitzpatrick continuation 可恢复化与 gate |
| `1e4023c` | Windows-built archive 的 LF/可移植快照 |
| `f90dd0c` | N=9 gated validation 与受限 N=10 pilot |
| `86f951b` | 用 Python RUSAGE 替代 Intel 缺失的 `/usr/bin/time` |
| `97b1d42` | 可恢复的 N=10 sector scale wave |
| `2c28012` | 强化 N=10 提交与验证 |
| `31857c7` | 修正完整 cache sector tag 匹配 |
| `f7e1013` | 从 snapshot 根目录验证 manifest；当前生产快照 |
| `ab8705b` | 记录 N=10 scale submission（文档提交，未改变运行快照） |

相关状态文档：

- `CONTINUATION_STATE_20260904.md`
- `CLUSTER_RUN_20260904.md`
- `SCALE_N9_N10_20260904.md`
- `FITZPATRICK_HOTSTART.md`
- `FITZPATRICK_HOTSTART_RESULTS.md`

对话事实来源：

- `research-notes`（O5 vector model 计算）
- `research-notes`（梳理并优化模糊球项目）

当对话摘要与集群产物冲突时，以不可变 snapshot、`exit.meta`、receipt/marker、数据哈希和 gate 输出为准。

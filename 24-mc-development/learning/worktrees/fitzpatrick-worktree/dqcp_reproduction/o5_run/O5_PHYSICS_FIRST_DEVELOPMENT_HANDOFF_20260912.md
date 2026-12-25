# O(5) 模糊球物理优先开发交割文档（2026-09-12）

## 0. 新会话入口

这是 `codex/o5-row-owner-spmv-optimization` 分支的当前首要交割文档。
新会话应先读本文，再按需查阅
`O5_ROW_OWNER_SPMV_OPTIMIZATION_CHECKPOINT_20260908.md`、计划和结果文档；
不要依赖旧对话记忆重建状态。

```text
PROJECT_STATE_VERSION: o5-physics-first-20260912-v2
OBJECTIVE: 在不改变 O(5) 物理模型、态识别和高精度数值结论的前提下，继续降低峰值内存、提高 CPU 利用率并缩短完整谱计算墙钟时间。
ROLE: 新会话主代理负责物理判断、实现集成、真实计算和最终结论。
CURRENT_CHECKPOINT: Task 1 的两轮 N=6/N=7 反序真实物理/HWM 计算和 Task 2 的 N=4/N=6 标签缓冲计算已完成；详见 O5_STATE_LIFECYCLE_AND_LABEL_BUFFER_RESULTS_20260912.md。
CLAIM_STATUS: grouped-reuse 与 state-view/label-buffer 已报告低能观测量为 numerically_validated；全缓存子空间与 cutoff gate 未通过，原因仍待 oversolve；总体峰值内存下降不能确认；MPI 未验证。
NEXT_ACTION: 直接进入 Task 3，增加按扇区 ncv 配置并以 40/64/80 对照当前 48/96/128，运行 N=6/N=7 冷启动完整物理与 HWM 扫描。
```

## 1. 最高优先原则

后续开发按以下顺序优化：

1. 得到物理和数学上正确、可解释的真实 O(5) 计算结果。
2. 保证足以支持该物理结论的数值精度、态身份和截断收敛。
3. 降低峰值内存，提高 CPU 利用率和计算速度。
4. 最后才考虑一般软件工程意义上的安全性、鲁棒性和发布流程。

只保留下列硬门禁：

- Hamiltonian、符号约定、填充、耦合和 O(5) 模型范围正确；
- 对称性扇区、基底、算符映射和归一化正确；
- ARPACK 收敛且 H 残差满足既定精度；
- 简并态按子空间比较，L2/C2 标签、Gram 矩阵和态身份正确；
- 生成元、K-dagger-K、OPE 投影及其物理归一化正确；
- 改变 `ncv`、`nstates` 或并行方式后，能谱、简并子空间和最终物理量保持高精度一致；
- 截断边界不切断需要保留的简并块或物理多重态。

以下工作默认不再主动扩展：

- CLI 恶意或异常输入覆盖；
- 大量 fuzz、sanitizer 和与真实物理路径无关的边界组合；
- 冗余文件锁、复杂发布协议、重复 schema/元数据检查；
- 没有实际失败证据的通用故障恢复和防御逻辑。

只有当问题会改变物理结果、损坏昂贵计算或导致无法继续断点时，才增加相应保护。

## 2. 当前工作副本

- 项目根：`E:/research\fuzzy sphere技术学习`
- 目标 worktree：`E:/research\fuzzy sphere技术学习\.fitzpatrick-worktree`
- 分支：`codex/o5-row-owner-spmv-optimization`
- HEAD/基线：`ddc7ea61226eb64b5bacf1536cefff6947728f98`
- 状态：有意保持未提交；未经用户指令不要 commit。
- 六个迁移后的关联 worktree 已执行 `git worktree repair`，分支与 HEAD 可解析。
- 所有 worktree 的 `git ls-files --deleted` 为 0；`git fsck --full --no-reflogs`
  未发现丢失或损坏对象。
- 六个关键 O(5) 文件的 SHA-256 已与迁移前记录逐一一致。
- 用户文件 `dqcp_reproduction/o5_run/O5_VECTOR_MODEL_COMPUTATION_NOTES.md`
  不得修改或删除。

## 3. 物理模型与数值语义

本分支处理的是 six-flavour ordinary O(5) fuzzy-sphere 模型，不得与
four-flavour SO(5) DQCP 数据、缓存或扇区混用。

当前默认耦合为：

```text
u1 = 0.197
h1 = -0.0985
```

主要计算使用六个最高权/离散对称性扇区：

```text
(q1,q2,parity,ry) =
(0,0,0,+1), (0,0,0,-1),
(1,0,1,+1), (1,0,1,-1),
(2,0,0,+1), (2,0,0,-1)
```

有限尺寸能量标度仍区分 stress 与 current 锚点：

```text
alpha_T = 3 / (E_T - E_0)
alpha_J = 2 / (E_J - E_0)
```

不得因为某个能级更接近 bootstrap 数值而改变态身份。独立 ARPACK 运行中的
简并列向量不要求逐列相等，应比较无序能量集合、投影子、主角、Gram 矩阵和
相位不变的算符矩阵元。

## 4. 已完成的性能优化

### 4.1 grouped-reuse 原生 SpMV

当前生产候选保持：

```text
kernel = grouped-reuse
threads = 48 physical cores
affinity = one socket / close
memory placement = socket-local first touch
```

已有集群证据：

| 规模 | 相对 baseline 加速 | 热核 CPU 利用率 | 峰值内存结论 |
|---|---:|---:|---|
| N=8 | 1.448x | 83.25% | 约增加 1.84%，不能称为降低 |
| N=9 | 2.714x | 87.44% | 约降低 0.994%，仅该工作量成立 |

因此 CPU 优化目标已有明确进展，但“普遍降低峰值内存”尚未成立。

N=9 hot-row profile：

```text
dim = 4,289,407
nnz = 344,268,370
threads = 48
group_size = 8
score coverage = 26.1425348%
update coverage = 17.2609162%
```

覆盖率低于 60% 门，因此 hot-row privatization 已正式 no-go，没有实现或分配
hot-row private buffer。

N=9 direct baseline/candidate 验证：

```text
relative L2 = 2.2785572647070622e-16
symmetry defect = 2.8785376664073294e-18
```

这支持同一 N=9/00m direct matvec 的机器精度实现等价，不自动升级为新的物理接受。

### 4.2 本征态存储生命周期原型

本轮新增的算术中性优化位于：

- `dqcp_reproduction/o5_run/o5_fitzpatrick_hotstart.jl`
- `dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl`
- `dqcp_reproduction/o5_run/validate_o5_fitzpatrick_state_storage.jl`

实现语义：

1. FuzzifiED 1.3.0 原生 `*neupd` 调用期间继续保留 `dim × (nev+1)` 缓冲区，
   不改变已验证的 ABI workaround。
2. 原生调用返回后，只复制一次前 `nev` 列，形成 `dim × nstates` 精确尺寸矩阵。
3. 每个 level 保存该矩阵的列 view，不再逐列复制为长期独立 Vector。
4. 仅在 FuzzifiED 原生 `Operator` 边界按需物化为连续 Vector。
5. Hamiltonian、扇区、ARPACK、容差、稀疏格式和浮点累加顺序均未改变。

理论上避免的标签/缓存阶段重复常驻量为每扇区：

```text
8 * dim * nstates bytes
```

该数字目前只是对象生命周期上界。Windows 本机不能给出 Linux `VmHWM`，
因此在 ResearchCluster 对照完成前不得宣称峰值内存已经下降。

### 4.3 已拒绝的架构方向

- 项目内 CSC 释放/ARPACK matvec 拦截：no-go。N=9 理论节省约 1.283 GiB，
  但当前不能证明 restart/error 等全部求解器路径均经过受控接口。
- 复制完整 CSR 后再保留 CSC：会净增内存，不实施。
- 更换 Krylov/ARPACK 求解器或加入新依赖：会改变锁定环境和收敛行为，不实施。
- Float32/混合精度保存本征向量：不满足当前高精度物理目标，不实施。

## 5. 已完成的物理与数值验证

| 验证 | 结果 | 最强合理结论 |
|---|---|---|
| O(5) Casimir normalization | 1/1 | 代数归一化通过 |
| highest-weight / zero-weight | 11/11 | 两种构造一致 |
| 状态列所有权 N=4 | 9/9；max H residual `3.122e-10` | 新存储表示本地数值通过 |
| eigencache | 787/787；dense max H residual `3.137e-16` | 缓存/简并处理通过 |
| continuation 独立矩阵审查 | 65/65 | 投影和断点语义通过 |
| 完整 N=4 generator，六扇区 | max H residual `7.570e-12` | 全路径计算成功 |
| 原生 vecprod | 22/22 | grouped-reuse 实现回归通过 |
| N=6/N=7 benchmark contract | 11 项通过，3 项环境跳过 | 基准契约有效 |

完整 N=4 generator 仍报告生成元锚点不完整/秩不足，因此
`physical_accepted=false`。这是 N=4 的既有物理诊断，不是存储优化回归；
不得把该烟测解释为新的 CFT 物理结果。

既有 grouped-reuse N=6/N=7 全本征求解等价数据：

```text
max |ΔE|:
  N=6  3.331e-16
  N=7  4.441e-16
max principal-angle sine:
  N=6  2.581e-8
  N=7  4.470e-8
H/L2/C2 residual gates: pass at 1e-6
```

这证明既有原生优化的实现等价。新状态存储生命周期的 N=6/N=7 同工作量
ResearchCluster 计算已完成：已报告低能观测量数值等价，但全缓存子空间/cutoff gate
和 HWM 收益门禁未通过；详见
`O5_STATE_LIFECYCLE_AND_LABEL_BUFFER_RESULTS_20260912.md`。

## 6. ResearchCluster 固定运行框架

集群 Julia 配置已经确认可用：

```text
Julia executable: /cluster/releases/current/software/julia/1.11.7/bin/julia
Julia version: 1.11.7
Project.toml / Manifest.toml: 固定且哈希与预期一致
shared depot: 可读
FuzzifiED: 可加载
```

作业脚本初始化顺序固定为：

```bash
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
```

不得依赖随机 PATH 中的 Julia，也不得在作业中解析或升级项目依赖。
本地 E 盘 smoke test 使用 Julia 1.10.12 和迁移后的 depot；集群性能及最终
大规模数值结论以固定 Julia 1.11.7 环境为准。

最终远程只读快照：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_vecopt_hotprofilev3-f876aa12e43a44af
SOURCE_ID = f876aa12e43a44af106bcd8b74effbde811d9a54675b19d9feabb4bae0594cc9
library SHA-256 = 67f8c51dc4e331d5266958f538332ecb66f730f2b13069adf6d2753ae4a1d6e8
```

远程 `.staging-hotprofilev2-affinity-20260909` 仍存在；此前删除整个目录
未获精确授权。新会话不得把它当作可部署版本，也不得未经明确指令删除。

MPI/IB 尚未进入测试。严格来说，MPI shared-memory window 只覆盖同一节点；
跨节点最终需要分布式矩阵、通信和全局归约，而不是共享地址空间。

## 7. 当前缓存与清理状态

- 成功 N=4 smoke 结果目录
  `C:/Users/researcher\AppData\Local\Temp\codex-o5-state-storage-smoke` 已删除。
- 本轮 state-storage 与 handoff 审阅 staging 在文件复制和散列确认后删除。
- 最终审计未发现目标 `o5_run` 中遗留的 `.build`、`.asan`、`__pycache__`、
  `.pytest_cache` 或测试 `tmp*` 目录。
- 远程成功作业 1197、1211、1215、1217 的证据目录和只读快照属于复现链，
  不是测试缓存，不删除。

后续清理规则：

1. 测试成功后，记录必要数值，再删除不再使用的临时输出和缓存。
2. 测试失败时先保留失败输出完成诊断；在下一次修正计算开始前再删除旧失败输出。
3. 不删除用户笔记、不可变结果快照、必要的物理复现证据或未经明确授权的远程目录。

## 8. 后续任务与执行顺序

### Task 1 — 当前候选的 Cluster N=6/N=7 物理与 HWM 门禁（已执行）

两轮反序真实计算已经完成。低能观测量数值等价；全缓存子空间/cutoff gate
未通过，且 HWM 指标方向不稳定，因此没有峰值内存收益声明。原始执行要求保留
如下，结果见 `O5_STATE_LIFECYCLE_AND_LABEL_BUFFER_RESULTS_20260912.md`。

1. 只读检查 `squeue --me`、空闲节点、物理核和内存。
2. 使用固定 Julia 1.11.7、固定 Project/Manifest、共享 depot。
3. 运行 immediate-pre-state-lifecycle baseline 与当前 state-view candidate，
   两者除状态所有权变化外保持完全相同。
4. N=6/N=7 可以独立并行提交到空闲机器；作业非独占，避免占用整节点。
5. 比较：无序低能谱、简并子空间主角、Gram、H/L2/C2 残差、CFT 标签、
   生成元系数、投影/OPE 不变量。
6. 记录相同资源下的 phase timing、实际线程数、`VmHWM`、cgroup memory peak
   和 eigensolver 收敛信息。
7. 只有物理门禁通过且同工作量 HWM 下降，才能报告本轮峰值内存收益。

若当前集群没有满足内存/CPU 条件的空闲资源，停止提交并报告，不要降低
物理计算规模来伪造性能结论。

### Task 2 — 标签阶段复用连续工作向量（已实现并运行）

旧 H/L2/C2 标签循环对每个状态重复生成 `states[:,i]` Vector。
N=9、`dim=4,289,407` 时，一个 Float64 向量约 32.7 MiB。

第一版只做：

- 预分配一个连续 state buffer；
- 每列使用 `copyto!` 填充；
- 保持 H、L2、C2 的算符调用、内积和残差公式顺序不变；
- 暂不改 FuzzifiED native ABI，暂不引入 view pointer alias。

上述第一版已经实现，并以真实 N=4/N=6 物理计算比较能谱、残差、标签和投影结果。
N=6 已报告低能字段在 `1e-8` 门槛内一致；单次 compute 缩短 2.75%，但
进程 HWM 上升且 cgroup peak 下降，不能宣称峰值收益。
若确认 FuzzifiED 存在可靠的原地 `mul!` 接口，再单独考虑复用 image buffer。

### Task 3 — 分扇区扫描 ARPACK `ncv`

当前默认：

```text
effective ncv = min(max(2*nstates, nstates+10), dim)
required relation: nstates + 2 <= ncv <= dim
```

候选扫描：

```text
nstates + 8
nstates + 16
ceil(1.5 * nstates)
2 * nstates  # current baseline
```

N=9、`nstates=64`、`ncv=128` 时，仅 `dim × ncv` 双精度 Krylov 基底估算
约 4.09 GiB；若 `ncv=80` 仍保持相同物理子空间，单项理论节省约 1.53 GiB。
最终值必须按扇区选择，不能为了内存强行统一。

### Task 4 — 物理驱动的自适应 `nstates`

不同扇区目前约使用 24、48、64 个状态。可先求较小窗口，只有在下列条件
未满足时继续扩展：

- 真空、标量、矢量、张量和所需后裔均已出现；
- 分析窗口及其边界简并块完整；
- 目标态身份和投影在 `n` 与 `n+Δn` 下稳定。

`nstates` 同时控制返回态矩阵和默认 `ncv`，因此可能是后续最大的内存优化。
不能仅因为低能目标态已出现就忽略截断边界。

### Task 5 — 标签完成后压缩长期状态

当前任意列 view 存活都会保持完整 `dim × nstates` 矩阵。
先统计各扇区下游真正需要的状态比例，再只压缩保留：

- CFT 锚点和生成元拟合态；
- `scalar_delta_max` 窗口内投影态；
- 相关简并伙伴和必要的源/目标闭包。

标签元数据可以全部保留；不得因节省内存丢失物理多重态或投影闭包。

### Task 6 — 非 MPI 的任务级集群并行

在 IB 未完成期间，优先并行独立工作：

- 六个物理扇区分别作为独立 Slurm shard；
- N=6、N=7、N=8、N=9 之间并行；
- 每个作业内部继续使用 grouped-reuse 和单 socket 物理核；
- 每个 writer 使用独立结果目录；
- 汇总任务只读取通过物理数值门禁的 shard。

这能提高整个集群吞吐和缩短墙钟时间，但不是跨节点 MPI 本征求解。

### Task 7 — 后续候选

只有前述任务收益不足时再考虑：

- L2/C2 多向量 block-SpMV，提高稀疏矩阵带宽复用；
- 多耦合点扫描中复用 Hamiltonian 稀疏结构和已验证热启动；
- IB 就绪后的 row-distributed operator 与 distributed Krylov。

这些方向不得与前一项优化混合提交，必须保持单变量性能归因。

## 9. 新会话禁止直接执行的事项

- 不 commit，除非用户明确要求。
- 不启动 MPI/IB 作业。
- 不实现 hot-row privatization。
- 不复制完整 CSR 或尝试释放仍由 FuzzifiED/ARPACK 使用的 CSC。
- 不更换求解器、不升级 Julia/FuzzifiED、不修改锁定 Manifest。
- 不用 Float32 或混合精度替代物理本征向量。
- 不把低 N smoke、作业 COMPLETED、缓存可读取或 residual 单项通过
  自动写成 `physical_accepted`。
- 不修改或删除 `O5_VECTOR_MODEL_COMPUTATION_NOTES.md`。

## 10. 新会话恢复步骤

1. 读取本文件和 `O5_ROW_OWNER_SPMV_OPTIMIZATION_CHECKPOINT_20260908.md`。
2. 读取项目技能
   `E:/research\fuzzy sphere技术学习\skills\fuzzy-sphere-numerics\SKILL.md`。
3. 在目标 worktree 运行 `git status --short`、`git branch --show-current`、
   `git rev-parse HEAD`；保留全部现有未提交改动。
4. 确认没有未诊断失败输出或活跃 writer。
5. 若用户允许访问 ResearchCluster，先只读检查资源和队列；资源不足则报告。
6. 从 Task 3 的按扇区 `ncv` 接口和 40/64/80 扫描开始；不要重复 Task 1/2。
7. 每完成一个优化，先跑真实物理计算并比较，再清理成功临时文件。

建议新会话首条指令：

```text
请读取 E:/research\fuzzy sphere技术学习\.fitzpatrick-worktree\dqcp_reproduction\o5_run\O5_PHYSICS_FIRST_DEVELOPMENT_HANDOFF_20260912.md，
使用项目 fuzzy-sphere-numerics 技能，保持当前未提交改动，从 Task 3 的按扇区 ncv=40/64/80 对照当前 48/96/128 开始，并直接运行 N=6/N=7 冷启动物理计算。Task 1/2 已完成，不重复依赖盘点或一般安全性测试。
```

## 11. 关键文件索引

| 文件 | 作用 |
|---|---|
| `o5_fitzpatrick_generator.jl` | 六扇区求解、标签、生成元、投影和 OPE 主流程 |
| `o5_fitzpatrick_hotstart.jl` | FuzzifiED eigensolver wrapper、buffer workaround、简并解析和热启动 |
| `o5_fitzpatrick_eigencache.jl` | eigensystem cache |
| `validate_o5_fitzpatrick_state_storage.jl` | 新状态所有权真实 N=4 物理测试 |
| `validate_o5_fitzpatrick_eigencache.jl` | 缓存、简并子空间和真实 N=4/N=6 验证 |
| `compare_fitzpatrick_n67_cache_subspaces.jl` | N=6/N=7 子空间比较 |
| `compare_fitzpatrick_state_lifecycle_subspaces.jl` | 双源码身份的生命周期缓存子空间比较 |
| `O5_STATE_LIFECYCLE_AND_LABEL_BUFFER_RESULTS_20260912.md` | Task 1/2 真实集群结果与声明边界 |
| `benchmark_fuzzified_vecprod.jl` | 原生 SpMV 性能/精度基准 |
| `native/fuzzified_vecprod_balanced.cpp` | grouped-reuse 原生内核 |
| `O5_ROW_OWNER_SPMV_OPTIMIZATION_RESULTS_20260908.md` | 已完成集群性能结果 |
| `O5_ROW_OWNER_SPMV_OPTIMIZATION_CHECKPOINT_20260908.md` | 详细历史断点 |

## 12. 未解决问题与当前置信度

- grouped-reuse CPU 加速：高置信，已有 N=8/N=9 集群证据。
- grouped-reuse 总体峰值内存下降：未成立，N=8/N=9 结果方向不一致。
- 新状态存储对已报告 N=6/N=7 低能观测量的数值等价：高置信，两轮 ResearchCluster
  冷启动结果支持；全缓存子空间和 cutoff gate 仍未通过。
- 子空间失败的具体原因：同源码重复支持“并非 state-view 特有”，但固定
  `nstates`/窗口截断仅是候选原因，必须 oversolve 才能确认。
- 新状态存储和标签缓冲的实际 HWM 收益：不成立；进程 HWM 与 cgroup peak
  方向不一致。
- 最优分扇区 `ncv` 与 `nstates`：未知，必须扫描并比较物理子空间。
- 跨节点 MPI：尚未实现、尚未测试、不得宣称达到。

最后更新：2026-09-12，Asia/Shanghai。当前文件是状态交割，不是代码提交或物理发布。

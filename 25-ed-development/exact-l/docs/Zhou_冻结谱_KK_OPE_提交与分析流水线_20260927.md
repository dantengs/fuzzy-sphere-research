# Zhou 冻结谱 → KK → OPE → 跨 N 分析：任务提交与验收流水线

本方案整理自对话 `spectrum_tables`，并核对实际提交脚本和结果报告。整理日期为 2026-09-27。现有数据优先复用；后续新增内容按下面的依赖关系补算。

当前可执行入口是 [pipeline.sh](../n11_kk_followup_20260927/pipeline.sh)，只覆盖已确定的 **N=11、Job 2946 → L0/L1 KK** 计算。默认 `plan` 不提交；`submit` 才调用 Slurm。完整物理分析流程及尚待实现的连接步骤在本文列明，不把它们描述为已经自动化。

## 1. 固定两个版本和输入身份

| 用途 | 固定版本 | 使用规则 |
|---|---|---|
| N=11 本征谱及 FuzzifiED 包 | `Zhou_v0.0.3-freeze`；`541543104f00677adcaebbd1adfd61806df92130` | Job 2946 的已验检查点作为只读输入；后处理加载该谱对应包 |
| KK 生成元及投影 | `codex/zhou-kk-backend`；`49ff5e1ea9bdeeef6f67528d83b76e2b83f33030` | 独立后端读取冻结本征态，输出到新目录 |
| 提交与整理层 | 本目录新增 `pipeline.sh`、锁定清单、任务 manifest | 不属于上述两个历史提交；保留自身 SHA 和提交回执 |

N11 模型点：半填充 `Ne=2N`、`U=1`、`g=V/U=0.9753477137817606`。整数子群组合为 `(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)`，每组 `L=0,1,2`，合计 18 块、739 个保存态。这不是所有表示和所有角动量的全 Hilbert 空间。

远端固定路径：

```bash
RUN=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
SPECTRUM="$RUN/checkpoints/n11_gstar_k40"
PKG="$RUN/FuzzifiED.jl"
CODE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
BASE=/nfs/work/researcher/ZhouN11KKFollowup_20260927
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
```

SHA256SUMS.remote（原路径 `../n11_kk_followup_20260927/SHA256SUMS.remote`） 锁定谱表、原提交脚本、四个 KK 源文件和两个实际加载的包核心文件。清单不是整个 FuzzifiED 包或全部本征向量的完整校验；完整输入仍要核对原 Job 2946 审计和各 payload 的收据。

原对话最后一条回答把 `comp_operator.jl` 的缩写尾部写混了。本次按实际 SHA 记录，完整值为 `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`，以完整值为准。

## 2. 流水线与任务依赖

```mermaid
flowchart TD
  A[固定版本、模型点与输入 SHA] --> B[Job 2946 已验收冻结谱]
  B --> C[L0 KK：6 个组合，标定生成元]
  C --> D[L1 KK：6×3 个角动量分量]
  D --> E[N11 独立数值验收：待适配]
  B --> F[已有宇称、Γ²目录、singlet/tensor 插入]
  E --> G[按态身份合并 KK、表示与宇称]
  F --> G
  G --> H[投影矩阵元、归一化、相位和 CG 检查]
  H --> I[逐 N 可比性筛选]
  I --> J[外推敏感性与表格]
  B --> K[可选：按需补 L3 或扩大目标能窗]
  K --> L[L2 完整 KK]
  L --> E
```

| 阶段 | 输入 → 输出 | 提交/执行方式 | 当前情况 |
|---|---|---|---|
| P0 输入确认 | 固定版本、模型、SHA、谱审计 → 输入清单 | 轻量检查；大 payload 的逐个校验放计算节点 | Job 2946 已有验收记录 |
| P1 L0 KK | L0/L1 态 → `scalar_l0/pairs/*.ckpt`、`summary.ckpt` | `run_zhou_kk.jl 11 SPECTRUM SCALAR` | Job 3043 内第一阶段 |
| P2 L1 KK | L1 态、L0/L1/L2 目标、P1 标定 → `spin1_l1/components/*.ckpt`、`summary.ckpt` | `run_zhou_spin1_kk.jl 11 SPECTRUM SCALAR SPIN1` | Job 3043 内第二阶段 |
| P3 N11 独立验收 | P1/P2、原谱身份 → 审计收据和逐通道状态 | 需适配 N11 validator；不可直接用现有 N10 validator | 尚未实现通用适配 |
| P4 态身份合并 | 谱、P3、真实宇称、表示证据 → 状态主表 | 新增带来源与状态键的后处理 join | 新 KK 数据接入待做 |
| P5 OPE 提取 | P4、已有算符目录 → 有限 N 归一化通道 | 已有通道直接复用；新投影态重做小矩阵收缩 | 不等于重算整个目录 |
| P6 跨 N 分析 | 通过身份/约定筛选的逐 N 数据 → 拟合和模型敏感性 | 本地 Python | 旧输入的谱/OPE分析已有；新 KK 标签尚未接入 |
| P7 交付 | 数据、来源、诊断 → CSV/JSON/Excel、说明 | 单独版本目录 | 旧 N≤11 工作簿已有 |

2026-09-27 17:09 左右（北京时间）的单次查询：`3043 RUNNING example-node-384-4`，elapsed `10:33`，两个汇总检查点尚未出现。此为历史快照，不代表阅读本文时的实时状态。本次整理没有提交新计算。

## 3. 任务提交、查看与恢复

现有 [n11_kk_l01_epyc.sbatch](../n11_kk_followup_20260927/n11_kk_l01_epyc.sbatch) 已部署并由 Job 3043 使用。资源为 `normal` 分区、`example-node-384-4`、独占单节点、64 CPU、`--threads-per-core=1`、`--mem=0`、24 小时。Julia 64 线程，OpenBLAS 8 线程；这是 KK 作业实际设置，不能照搬 Job 2946 的 BLAS=1 性能数。

本次新增包装脚本仍在本地。需要使用时，仅上传两个新增文件；无需覆盖正在运行作业的原提交脚本：

```powershell
$task = 'X:/research/fuzzy sphere计算优化/n11_kk_followup_20260927'
& 'C:/Windows/System32/OpenSSH/scp.exe' "$task/pipeline.sh" "$task/SHA256SUMS.remote" 'cluster-example:/nfs/work/researcher/ZhouN11KKFollowup_20260927/'
& 'C:/Windows/System32/OpenSSH/ssh.exe' -o BatchMode=yes cluster-example 'bash /nfs/work/researcher/ZhouN11KKFollowup_20260927/pipeline.sh plan'
& 'C:/Windows/System32/OpenSSH/ssh.exe' -o BatchMode=yes cluster-example 'bash /nfs/work/researcher/ZhouN11KKFollowup_20260927/pipeline.sh check'
& 'C:/Windows/System32/OpenSSH/ssh.exe' -o BatchMode=yes cluster-example 'bash /nfs/work/researcher/ZhouN11KKFollowup_20260927/pipeline.sh status'
```

`status` 只查询一次队列及文件数量，不等待完成。预期计数为 scalar 6 个 pair、spin1 18 个 component。计数/summary 存在不等于 SHA 或物理验收通过。队列查不到也不等于成功：需要日志、退出记录和完整检查点。该集群历史记录可能被清理，`sacct` 不能作为唯一证据。

只有需要续算、且不存在同名活动任务时才运行：

```bash
bash /nfs/work/researcher/ZhouN11KKFollowup_20260927/pipeline.sh submit
```

包装层默认预览，实际提交时校验锁定文件、检查当前用户的同名任务并用 `flock` 避免包装层自身重复提交。回执保存在 `submission_receipts/`，提交后只做一次队列查询。原脚本也能直接 `sbatch`，但它没有重复提交锁；不要绕过包装层同时写相同输出目录。调度器通信失败或回执异常时先查看队列，避免盲目重试。

续算粒度是完成的 pair/component，不是每一个 source 向量。中断在某个分量内部时，该分量重新计算；前面已原子保存且身份匹配的分量复用。完整 scalar summary 已存在时原脚本校验 payload SHA 后跳过 scalar；spin1 同理。损坏检查点或身份冲突应保留现场并另开输出目录，不能通过删收据或改 SHA 强行续算。

两个 runner 的实际依赖为：

```bash
"$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$CODE/run_zhou_kk.jl" 11 "$SPECTRUM" "$BASE/scalar_l0"
"$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$CODE/run_zhou_spin1_kk.jl" 11 "$SPECTRUM" "$BASE/scalar_l0" "$BASE/spin1_l1"
```

上面用于解释调用关系；实际重启走原 sbatch 的 summary 检查，不要在登录节点或已有 summary 的目录直接调用 runner。scalar 标定依赖 `(0,0)` 和 `(0,1)`；生产入口清除 `KK_PAIRS` / `KK_SPIN1_PAIRS`，计算全部六组。现在采用一个作业内顺序执行，避免不同作业竞争同一组输出。以后拆成 Slurm DAG 时，数值验收必须作为成功退出的依赖阶段，只有 `afterok` 不能证明物理正确。

## 4. N11 验收及结果解释

**现有 validator 的适用范围：** `validate_full.jl` 固定 `N==10`，并检查 N10 标定系数与旧 singlet 能窗；`validate_spin1.jl` 也固定 `N==10`。应新增独立 N11 适配器并保存其版本，不应在冻结的 `49ff5e1…` 文件上直接改 `10→11`，更不能沿用 N10 的数值常数作为 N11 预期。

N11 适配器需要包含以下检查，全部通过后才签发 `numerical_pass_finite_window`：

1. 核对 summary/pair/component 的 SHA、schema、N、六组完整覆盖，逐块绑定 Job 2946 的 source/target payload SHA；核对模型元数据与 `ZhouGenerator.jl` SHA。
2. scalar 共 6 个 pair，spin1 共 18 个 component。核对重叠矩阵尺寸、有限数值、Gram 半正定性、源/目标能量与 C2 列对应关系、原 H/C2 残差及态范数。runner 使用的输入残差上限为 `1e-6`；原谱已验峰值 H `9.6122e-9`、C2 `7.1382e-8` 可作回归参照。
3. 重放 N11 自身的真空泄漏/S→∂S 标定，检查 spin1 的 `scalar_summary_sha` 和生成元系数完全一致。保留标定态 index、energy、C2、相位与拟合残差。
4. 独立检查 `L1→L0 = −√3 (L0→L1)†`、`L1→L1` 厄米性及 CG 权重 `(1/3,1,5/3)`；现有 N10 数值门槛分别为 `1e-8`。
5. 在匹配的 C2 和严格降能 `Et<Es−1e-10` 条件下重建小矩阵 K²；核对本征值、低子空间中重对角化的能量及 H 混合残差。scalar 的权重为 3，spin1 按上述三权重求和。
6. 保留目标能窗上限、闭合余量、捕获比例、窗外 image norm 和所有缺失状态。小 K²（默认 `≤0.25`）仅是这个生成元和已保存能窗下的筛选证据；不能独立认证 CFT primary。

建议逐通道保留原状态码：`missing_L1_C2_target`、`missing_angular_or_C2_target`、`no_closed_source_energy_window`、`no_mode_below_threshold`、`projected_saved_window_only`、`projected_three_target_saved_window_only`。它们不应都压缩成一个 PASS/FAIL；缺目标表示无法判定，不能把对应矩阵元填零。

同 C2 不一定是同一个 SO(5) 不可约表示。739 个原始保存态还包含不同子群块中的对称副本；主表以 `(run_sha,N,g,sA,sB,L,eig_sha,index)` 唯一索引，再另外记录表示、真实宇称、能量序号和跨块合并证据。不要仅靠浮点能量最近邻连接 OPE 和 KK。

P4 应输出两张表：原态身份表，以及 KK 投影态系数表。后者必须保留 source indices 和投影系数矩阵 Q。投影后的 OPE 使用 `Q_bra† M Q_ket`，不能把一个混合后的新态简单贴到旧谱某个 index 上。

## 5. OPE 数据复用与新增通道

| 数据 | 已有结果 | 后续动作 |
|---|---|---|
| N11 Γ² 密度目录 | 84 条允许边、141,114 个约化矩阵元；远端 `/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924` | 先查目录和态身份，缺实际边/算符才补算 |
| 四个论文归一化 φφ 通道 | `ope_route/results/n11_gstar/n11_four_paper_channels.csv` | 保留既有数值及验收；新增 KK 只补证据或重做投影收缩 |
| SSS、singlet 插入 STT | `ope_n11_singlet_route/results/n11_core`、`n11_tensor` | 保留真空扣除、标定与 S 相位 |
| tensor 插入 STT、TTT | `ope_tensor_n11/results/complete/n11_tensor_complete.csv` | 保留 F/G 分量对照和 trace/等距 CG 约定 |

84 条 Γ² 边仅覆盖该算符在所选块中的允许边，不覆盖任意局域算符、任意风味分量或任意跨组跃迁。141,114 个约化矩阵元也不是 141,114 个独立 CFT OPE 系数。

新通道的处理顺序：确定 bra/ket 和插入算符 → 查对应边及 rank → 检查真实宇称与选择定则 → 如需 KK 投影，做 `Q†MQ` → 按该算符的真空响应/CG/球谐半径约定归一化 → 固定相位 → 对照厄米共轭、禁戒元和对称分量 → 标注有限 N 或跨 N 认证等级。

内部 SO(5) 张量 `T14` 与时空 stress 必须使用不同字段。`Γ²`、singlet 局域插入、tensor 局域插入的归一化不能互相替代。奇 N 半整数扇区的裸段交换符号不等于真实四味宇称；沿用已验具体角色的映射，不能全空间套用一个符号。

已有有限 N 结果可独立重放，不依赖 Job 3043 完成。下面命令只在**新的审计输出目录**运行一次：

```powershell
Set-Location 'X:/research/fuzzy sphere计算优化'
python ope_n11_singlet_route/verify_n11_singlet_core.py ope_n11_singlet_route/results/n11_core outputs/n11_pipeline_core_audit_20260927
python ope_n11_singlet_route/verify_n11_singlet_tensor.py ope_n11_singlet_route/results/n11_core ope_n11_singlet_route/results/n11_tensor outputs/n11_pipeline_tensor_audit_20260927
```

这些命令是已有 verifier 的调用，不会补做新的物理计算。四通道 `merge_n11_channels.py` 是构建工具且拒绝覆盖已有结果，不应当作可反复执行的只读验证器。

## 6. 跨 N 分析和表格更新

谱的现有入口是 `analysis/so5_spectrum_extrapolation_20260925/extrapolate.py`，然后 `assess.py`。这两个脚本固定读取旁边 `inputs/`，写入旁边 `results/`；更新应先复制整个分析目录到新版本目录，再添加已核验的新输入，避免覆盖原报告。

```powershell
Set-Location 'X:/research/fuzzy sphere计算优化'
Copy-Item -LiteralPath 'analysis/so5_spectrum_extrapolation_20260925' -Destination 'analysis/so5_pipeline_replay_20260927' -Recurse
python analysis/so5_pipeline_replay_20260927/extrapolate.py
python analysis/so5_pipeline_replay_20260927/assess.py
```

目的目录须尚不存在。以上只复现旧输入；**它们不会自动读取新 KK summary**。P4 的身份表接入后，应在新的分析版本里增加 KK 证据列并重跑筛选，再生成新版工作簿。

当前谱主比较为 N=6–10 与 N=6–11；有 88 条符合既定条件的六尺寸谱序统计量。N=5 仅限已有命名核心态的条件敏感性检查。使用随 N 调耦合的 `g_N` 序列，不能解释成固定 g 极限。定义 `Δ_N=2(E−E0)/(EJ−E0)`；J=2、stress≈3 是标定/调耦合条件。

沿用线性 `a+b/N`、二次 `a+b/N+c/N²`、`a+b/√N`，以及 N=6/7/8 起始窗口、逐点留一检查；至少保留一个残差自由度。保留输入点、拟合点数、残差、条件数、N≤10 预测 N11 的偏差、窗口/模型漂移和非统计包络。不能把模型包络解释成统计置信区间。

OPE 外推已有代码位于 `.agent-worktrees/ope-extrapolation-20260925/review/ope_extrapolation_20260925/analyze.py`。四个 φφ 通道已有多 N 序列；修正 SSS/STT/TTT 只有 N10/11 两个可比点时保留有限 N 值，不能据此给可靠外推。

旧交付工作簿位于 `outputs/spectrum_tables/SO5_DQCP_N_le_11_extrapolation.xlsx`。其 `prepare_data.py` **硬编码了两个 worktree 的数据源**，不是读取仓库顶层 analysis；更新时必须同步修改数据源至新的分析版本。仅运行顶层脚本再重新导出 Excel 会仍然读取旧数据，这是 P7 必须核对的依赖。

新版建议保留三类结果：每 N 原始量、有限 N 身份/归一化证据、外推及敏感性。每行至少附 `input_sha`、`analysis_revision`、`state_key`、`operator_convention`、`status`；不支持的量留空并写原因。

## 7. 后续新任务从哪一步开始

| 新需求 | 复用 | 需要新增 |
|---|---|---|
| 同一 N11/model 点的新谱诊断 | Job 2946 | 小规模后处理；如需全体宇称则另建宇称任务 |
| 同一已保存态的新 Γ² 通道 | 原谱、84 边目录、已验相位 | 态身份/小矩阵收缩和通道归一化 |
| 新的局域算符 | 原谱、基底 | 新算符低 N 校验、所需边 matvec、独立验收 |
| N11 的 L2 完整 KK | 原 L2 **源态** | 按相同 C2 的降能需求补 L3 **目标态**，必要时扩充 L2 目标窗，再算 L2→L1/2/3 |
| 扩大同一 N 的低能窗 | 已验输入和可复用基底 | 新窗本征态及审计，依赖其 SHA 的 KK/OPE 重新建立 |
| 换 N 或 g | 已验算法与约定 | 新模型输入、必要的调耦合、维数/资源评估、谱生产和整条下游链 |

N10 已完成 L3 的方案可以作参考，但 N11 不能直接复用 N10 的目标 index、能窗、标定系数或提交脚本。N12 也不能只把当前入口里的 `11` 改成 `12`：新谱和资源条件尚需单独确认。

每个新配置采用新的输出根，至少记录 N、g、谱提交、后端提交、输入 SHA、算符约定和目的。只改变分析阈值时优先复用原始重叠矩阵并另写 summary；改变生成元/目标窗时检查所有依赖，不能仅改目录名字继续用旧 summary。

当前后续顺序：读取 Job 3043 完成收据 → 编写并验证 N11 独立适配器 → 导出态身份/投影系数表 → 接入既有 OPE 与逐 N 表 → 按仍然缺失的具体表示、宇称或目标能窗决定增量计算。

## 8. 依据文件

- 冻结谱：[SO5_N11_GSTAR_FULL_2946.md](../../trees/ZhouN11EPYC_v0.0.1/Zhou_v0.0.1/SO5_N11_GSTAR_FULL_2946.md)。
- KK 接口与约定：[README.md](../../trees/ZhouKKBackend/Zhou_v0.0.1/kk_backend/README.md)、`run_zhou_kk.jl`、`run_zhou_spin1_kk.jl`、两份 validator。
- 完整 Γ² 目录：[REPORT_N11_FULL_ATLAS.md](../../trees/ZhouN11FullDensityAtlas_v0.0.1/Zhou_v0.0.1/ope_full_atlas/REPORT_N11_FULL_ATLAS.md)。
- 四通道与奇 N 宇称：[N11_GSTAR_REPORT_20260924.md](../ope_route/N11_GSTAR_REPORT_20260924.md)。
- singlet/tensor：[N11_SINGLET_FULL_20260924.md](../ope_n11_singlet_route/N11_SINGLET_FULL_20260924.md)、[REPORT_20260924.md](../ope_tensor_n11/REPORT_20260924.md)。
- 谱外推：[REPORT.md](../../../26-spectroscopy/analysis/so5_spectrum_extrapolation_20260925/REPORT.md)。

# cluster-example：N=8 q00 raw240 与 Atlas 独立回归

这两个 Slurm 入口是**两个独立作业和两个独立物理门槛**，不会互相依赖，也不会把各自的成功状态合并为 overall N=8 通过：

1. [`cluster_n8/n8_q00_raw240.sbatch`](../cluster_n8/n8_q00_raw240.sbatch) 调用 `n8_legacy_regression.jl LEGACY240.csv OUTPUT_ROOT`，对照 pre-Kimi raw240 参考表。它覆盖 q=(0,0) 的 20 个物理 tuple、每 tuple 12 行（240 行），并计算允许的 exact-L branches。
2. [`cluster_n8/n8_q00_atlas.sbatch`](../cluster_n8/n8_q00_atlas.sbatch) 调用 `n8_atlas_regression.jl ATLAS_DIR OUTPUT_ROOT`，对照 Atlas v6 的 20×72=1,440 态参考窗及 multiplicity membership。

raw240 CSV 与 Atlas 三表都必须从固定的只读基线位置读取。传给 wrapper 的 `OUTPUT_BASE` 必须同时位于冻结 `DEPLOY` 和对应只读输入根目录之外；wrapper 会先用 `realpath -m` 检查 candidate，再创建输出根、用 `realpath -e` 重新检查实际路径，任一落入 `DEPLOY` 都会在创建作业目录或打开日志前失败。提交时也应从部署目录之外的 `OUTPUT_BASE/scheduler/` 运行 `sbatch`，避免 Slurm 的 `.out/.err` 写入部署目录。两个 runner 各自在 output root 下创建包含 Slurm job ID 和时间戳的唯一子目录；wrapper 也会先创建 `OUTPUT_BASE/n8_q00_GATE_JOBID/`，已存在时直接失败，不清理或覆盖旧结果。Atlas runner 会校验内嵌的三表 SHA-256；本轮部署的预期值为：

| Atlas 文件 | SHA-256 |
|---|---|
| `physical_multiplet_membership.csv` | `3c8be9a1694cb4d8ba48ab137f70f3bef653400486bd81c0767aa39d1903888b` |
| `spectrum_sector_states.csv` | `607f5da87e622d83639a1e58e81afe6432135e7aeb833269623130b9edbdd1f0` |
| `spectrum_normalized.csv` | `c0ad89b130be3ab8f81bb7b62c7cf843bc00b0cbbe6370cee28164ac9286b353` |

本轮 Atlas 三表已上传到 cluster-example 固定只读目录 `/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt/`；远端 SHA-256 与下表逐项一致。raw240 原始档案仍位于 `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/full_spectrum_inputs_20260905_v1/n8_spectrum_sector_states.csv`，本轮保持原文件不变。因检查发现原档案对所有者可写，现已在 `/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv` 建立专用冻结副本；副本与原档案逐字节一致，SHA-256 为 `2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838`，目录权限为 555、文件权限为 444，且无符号链接和写权限位。副本恰有 240 行，`zero_weight_multiplicity=1` 覆盖全部行。raw240 wrapper 会再次把输入哈希写入本次作业输出，供结果追溯。

## Slurm 资源和可复现环境

| 门槛 | task / 核数 | `--mem` | `--time` | 资源选择依据 |
|---|---:|---:|---:|---|
| raw240 | 1 task / 8 核 | 64G | 12 h | 项目 N=8 DQCP 历史作业使用 8 核、32 GiB、4 h；raw240 要串行处理 20 tuple 的全部允许 L。64G 与 12 h 是保守初始申请，尚无该 runner 的实测峰值/用时。 |
| Atlas | 1 task / 8 核 | 128G | 1 day | Atlas 每 tuple 需要 72 个状态并遍历相同 exact-L branches，明显大于 raw240 的 12 态窗口。128G / 1 day 是保守初始申请，不是已测内存或时间预测。 |

两个作业均使用 `normal` 分区、单节点单 task、`--hint=nomultithread`、`--threads-per-core=1`，不请求独占节点。8 核配置沿用项目 N=8 集群记录；分支按 tuple/L 串行处理，Julia 线程数等于 Slurm 实际分配。项目的 `docs/raw-submit.md`（原路径 `raw-submit.md`） 记载了 `normal` 与 `long` 分区可接受 1 天作业；Atlas 的 1 day 申请据此设置。历史运行见 `docs/exact-l-n8-report.md`（原路径 `exact-l-n8-report.md`） 和 [`docs/verification-n8-compressed-20260917.md`](../../gemini_clean_repo/docs/verification-n8-compressed-20260917.md)。

wrapper 固定 `/cluster/releases/current/software/julia/1.11.7/bin/julia`，设置 Julia threads=`$SLURM_CPUS_PER_TASK`，OpenBLAS/OMP/MKL 各 1 线程，并用 `srun --cpu-bind=cores` 配合 `cluster/measure.py --bind-physical` 绑定和记录物理核。`samples.csv` 与 `resources.json` 分别记录进程级采样和阶段资源汇总。当前 deployment 的 depot 排在 job 私有 depot 之后，Julia 项目预编译关闭、compiled modules 关闭，baseline 始终作为输入读取。求解器环境固定为 `tol=1e-8`、`atol=1e-7`、`maxiter=1200`、`N8_MAX_STATES=160`；raw240 从 `N8_INITIAL_NEV=14` 开始，Atlas 从 80 开始（其每 exact-L 目标为 72 态，至少需 74 的状态预算）。窗口/简并簇需要时会自适应扩展至上限；达到预算仍证据不足时 gate 应失败，不能把执行完成当作物理通过。

两份 wrapper 都要求 Slurm job ID、精确 8 核 task，并核验 Slurm 集群身份。`cluster-example` 是 SSH 登录别名及项目 canonical marker，不是 Slurm 集群名。运维总册确认唯一实际 Slurm `ClusterName` 为 `BootstrapCluster`，环境变量形式为小写 `bootstrapcluster`。wrapper 用 `scontrol show config` 读取实际名，并要求 Slurm 注入的 `SLURM_CLUSTER_NAME` 已存在且与其大小写无关地匹配；它保留该运行时变量，不会设置或改写它。wrapper 只另行设置 canonical `N8_CLUSTER_NAME=cluster-example` 和捕获值 `N8_SLURM_CONFIG_CLUSTER=bootstrapcluster`。runner 要求存在 `SLURM_JOB_ID`，要求 `N8_CLUSTER_NAME` 精确为 canonical 名，并验证运行时 `SLURM_CLUSTER_NAME` 与 wrapper 捕获值大小写归一后相等且均为 `bootstrapcluster`。`cluster-example`、未知名、缺值及相互冲突的值都会 fail closed。`node.txt` 记录 canonical 名、运行时实际名和捕获名；runner manifest 和 summary 同样保留这三项。`srun`/`measure.py`/Julia 的失败码会经 `pipefail` 和 `tee` 原样传给作业；`status.tsv` 记录阶段和 job 退出状态。Slurm `.out/.err` 文件名含 job ID。

## 提交方式

在 cluster-example 上替换部署、raw240 和 Atlas 三表所在的真实路径。Atlas 表需先上传并确认 SHA-256。分别创建结果根和 scheduler 子目录；下面是独立提交示例：

```bash
DEPLOY=/cluster/path/to/frozen-gemini-gpt-deployment
LEGACY240=/cluster/path/to/read-only/pre-kimi/LEGACY240.csv
ATLAS_DIR=/cluster/path/to/read-only/atlas-v6-nm8
RESULTS_ROOT=/nfs/work/path/to/results

RAW_STAMP=$(date -u +%Y%m%dT%H%M%SZ)
RAW_OUTPUT_BASE="$RESULTS_ROOT/n8_q00_raw240_$RAW_STAMP"
mkdir -p "$RAW_OUTPUT_BASE/scheduler"
cd "$RAW_OUTPUT_BASE/scheduler"
sbatch "$DEPLOY/cluster_n8/n8_q00_raw240.sbatch" \
  "$DEPLOY" "$LEGACY240" "$RAW_OUTPUT_BASE"

ATLAS_STAMP=$(date -u +%Y%m%dT%H%M%SZ)
ATLAS_OUTPUT_BASE="$RESULTS_ROOT/n8_q00_atlas_$ATLAS_STAMP"
mkdir -p "$ATLAS_OUTPUT_BASE/scheduler"
cd "$ATLAS_OUTPUT_BASE/scheduler"
sbatch "$DEPLOY/cluster_n8/n8_q00_atlas.sbatch" \
  "$DEPLOY" "$ATLAS_DIR" "$ATLAS_OUTPUT_BASE"
```

每个 `OUTPUT_BASE/scheduler/` 保存含 `%j` 的 Slurm `.out/.err`；每个 `OUTPUT_BASE/n8_q00_GATE_JOBID/` 保存 `job.log`、`node.txt`、`status.tsv`、输入哈希清单、阶段日志、`telemetry/regression/{samples.csv,resources.json}` 和 runner 结果。留存 runner 的 `summary.toml`、`run_manifest.toml`、exact-L branch records/manifest、物理行匹配 CSV 和 Atlas multiplet 匹配 CSV。

## 物理结果状态

raw240 成功只表示其 `raw240_gate_status` 通过 20×12 的 q00 对照。Atlas 成功只表示其 `atlas_gate_status` 通过 20×72 的 q00 Atlas 全谱窗口、exact-L 窗口证据、multiplicity 与 parity 检查。raw240 PASS 不代表 Atlas 20×72 PASS；Atlas PASS 也不代表 raw240 PASS。查看对应 run 目录中的 summary/manifest 和匹配表；Slurm exit code 只反映各自 gate 进程的返回码，不能合并为整体物理结论。

这些窄谱 gate 比较精确-L `L2=ell*(ell+1)` 标签，但当前 N=8 runner 没有将态映射到独立的原始 M=0 Fock 基底测量 `L2` action residual。summary 必须记录 `physics_acceptance_L2_action_status=not_measured` 与 `physics_acceptance_full_gate_status=blocked_missing_independent_L2_action_witness`。窄谱 gate 可单独报告通过，完整 N=8 物理验收和 N=10 readiness 仍被该 L2 witness 阻断。

q11 的八个全局 q=(1,1) sector、132 个 exact-L branches 与 320 个旧源码重建 levels 是独立补充门槛；这 320 行来自哈希锁定的 Kimi 介入前源码重算，并非历史归档逐态表。它不同于旧 K/OPE 流水线记录的四个 L=0/1 请求；q11 的 K/OPE channel、J、stress 及其它物理验收仍是额外门槛，不会由本 runner 或这两个 q00 作业满足。所有要求的独立门完成前，overall N=8 状态保持 incomplete。Atlas 和 raw240 runner 都不声称覆盖完整 Hilbert 谱。

## N=8 到 N=10 的谱验收顺序

先在 cluster-example 完成 code regression，再分别运行 q00 raw240、q00 Atlas 和 q11 八扇区全局谱回归。三个谱门均通过只表示其各自旧谱对照成功；启动 N=10 前还必须补齐并通过覆盖保留态的独立原始基底 L2 action witness。L2 witness 未测、任一 N=8 谱门失败或物理标签、能量簇、简并度不一致时，必须停止 N=10，并记录本轮部署身份、作业与资源遥测、失败分支、匹配行和可复现原因。N=8 的 K/OPE 派生量、独立 J/stress holdout 与跨基底本征子空间比较仍单独标注；它们不是上述三项离散能谱逐态/簇对照的替代证据。

N=10 只运行已存在的 pre-Kimi Atlas q00 参考范围，并明确报告旧参考中 L²/C² 残差 telemetry 缺失以及没有同等覆盖的 q11 归档谱；不得把有限参考窗写成完整 N=10 DQCP 扇区谱认证。N=10 作业的资源规格应在 N=8 三个 cluster-example 作业的实测 `resources.json`/`samples.csv` 和当前 Slurm 状态基础上确定。

## 冻结部署身份

三个 N8 wrapper 在启动 runner 前都要求部署根含有一次冻结快照生成的 `deployment_identity.toml` 与 `deployment_sources.sha256`。本仓库不预置或在作业中改写这两个文件；应在最终唯一上传快照冻结后生成。身份 TOML 使用三个唯一的顶层字符串键：

```toml
deployment_id = "n8-gemini-gpt-<snapshot-id>"
base_commit = "<7-64 位十六进制 Git commit>"
source_manifest_sha256 = "<deployment_sources.sha256 的 SHA-256>"
```

来源清单必须是从部署根执行以下排序命令得到的标准 `sha256sum` 输出。两个身份文件自身不进入来源根清单，以避免自引用；wrapper 会重算完整文件名与哈希清单并逐字节比较，再逐文件验证哈希，最后核对清单文件自身与 TOML 中的 SHA-256。最终部署根、身份文件及来源根必须不可写；来源根和身份文件中不允许符号链接。wrapper 会在启动计算前拒绝可写内容或符号链接，避免校验后目标文件被替换：

```bash
cd "$DEPLOY"
find Project.toml Manifest.toml test models packages experiments scripts cluster cluster_n8 \
  -type f -print0 | LC_ALL=C sort -z | xargs -0 -r sha256sum \
  > deployment_sources.sha256
sha256sum deployment_sources.sha256
```

作业会将 `deployment_id`、`source_manifest_sha256` 与 `base_commit` 导出给 runner，并写入 `node.txt`、`status.tsv` 以及 q00/q11 runner 的 `summary.toml`、`run_manifest.toml`。来源根中的文件增删或内容变化都会在计算前 fail closed。

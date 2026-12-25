# cluster-example：N=8 q11 两阶段回归作业

`cluster_n8/n8_q11_two_stage.sbatch` 顺序执行两个 cluster-example Slurm 阶段：

1. 以固定的 pre-Kimi SO5DQCP 快照运行 `legacy_n8_q11_export.jl`，校验五个源文件的 SHA256，并只读导出旧 q11 基线。
2. 以当前冻结部署运行 `n8_q11_global_regression.jl`，对照旧导出计算全部八个全局离散扇区、`ell=0:32` 的 132 个 exact-L branches 与至少 320 个旧源 levels（每扇区至少 40 个，并保留完整边界简并簇）。

Exporter 使用 schema `legacy-n8-q11-export/v4`；其 manifest 与向量 payload 同时记录 canonical `cluster_name`、运行时 `SLURM_CLUSTER_NAME` 和 wrapper 从 `scontrol` 捕获的 `N8_SLURM_CONFIG_CLUSTER`。当前 runner 会校验两种实际名一致并属于已审核映射。

## 固定只读快照

cluster-example 上的原始 source root `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project` 是可写旧目录。保留该目录原样；不要把它作为 `LEGACY_ROOT`，也不要在其中运行 Julia、`Pkg.instantiate` 或写入结果。本作业只使用另行创建的只读快照：

`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920`

在提交作业前，从原始 source root 只复制下列五个文件到快照，确认 SHA256，再移除快照内所有写权限。快照目标必须尚不存在，以避免覆盖已有基线：

|相对路径|SHA256|
|---|---|
|`Project.toml`|`906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514`|
|`Manifest.toml`|`228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d`|
|`dqcp_k_projection/dqcp_k_projection.jl`|`93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf`|
|`dqcp_analysis/so5_dqcp_ope_block.jl`|`f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038`|
|`dqcp_analysis/so5_dqcp_ope.jl`|`d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f`|

该只读快照已创建在上述路径。五个源文件的 `sha256sum --check`、清单自身的 SHA256 校验和写权限/符号链接扫描均通过后，快照以同一文件系统内的原子 rename 发布。`source_manifest.sha256` 按上表五个文件顺序记录 SHA256，清单本身的 SHA256 为 `28bbd14c40e6ade13b56c48b0fd1740ad2c5bafeac66d6da3bcbefd1149869d0`。原始 source root 保持不变；快照中该清单是额外的身份记录，不属于五个 Julia/项目输入文件。

以下命令记录了创建新快照的流程。它只在目标快照和临时目录均不存在时创建副本；当前固定快照已存在，因此不要对当前路径重跑：

```bash
set -euo pipefail
SOURCE_ROOT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
SNAPSHOT_PARENT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines
LEGACY_ROOT="$SNAPSHOT_PARENT/pre_kimi_q11_snapshot_20260920"
STAGE_ROOT="$SNAPSHOT_PARENT/.pre_kimi_q11_snapshot_20260920.stage.$$"
test ! -e "$LEGACY_ROOT" || { echo "snapshot already exists: $LEGACY_ROOT" >&2; exit 2; }
test ! -e "$STAGE_ROOT" || { echo "staging path already exists: $STAGE_ROOT" >&2; exit 2; }
mkdir -p "$STAGE_ROOT/dqcp_analysis" "$STAGE_ROOT/dqcp_k_projection"
install -m 0444 "$SOURCE_ROOT/Project.toml" "$STAGE_ROOT/Project.toml"
install -m 0444 "$SOURCE_ROOT/Manifest.toml" "$STAGE_ROOT/Manifest.toml"
install -m 0444 "$SOURCE_ROOT/dqcp_k_projection/dqcp_k_projection.jl" "$STAGE_ROOT/dqcp_k_projection/dqcp_k_projection.jl"
install -m 0444 "$SOURCE_ROOT/dqcp_analysis/so5_dqcp_ope_block.jl" "$STAGE_ROOT/dqcp_analysis/so5_dqcp_ope_block.jl"
install -m 0444 "$SOURCE_ROOT/dqcp_analysis/so5_dqcp_ope.jl" "$STAGE_ROOT/dqcp_analysis/so5_dqcp_ope.jl"
(
  cd "$STAGE_ROOT"
  sha256sum -- Project.toml Manifest.toml dqcp_k_projection/dqcp_k_projection.jl \
    dqcp_analysis/so5_dqcp_ope_block.jl dqcp_analysis/so5_dqcp_ope.jl > source_manifest.sha256
  sha256sum --check -- source_manifest.sha256
  printf '%s  source_manifest.sha256\n' \
    28bbd14c40e6ade13b56c48b0fd1740ad2c5bafeac66d6da3bcbefd1149869d0 | sha256sum --check -
)
chmod -R a-w "$STAGE_ROOT"
UNSAFE_PATH="$(find "$STAGE_ROOT" \( -type l -o -perm /222 -o -writable \) -print -quit)"
test -z "$UNSAFE_PATH" || { echo "snapshot contains a writable path or symlink: $UNSAFE_PATH" >&2; exit 2; }
mv -T -- "$STAGE_ROOT" "$LEGACY_ROOT"
(
  cd "$LEGACY_ROOT"
  sha256sum --check -- source_manifest.sha256
  printf '%s  source_manifest.sha256\n' \
    28bbd14c40e6ade13b56c48b0fd1740ad2c5bafeac66d6da3bcbefd1149869d0 | sha256sum --check -
)
UNSAFE_PATH="$(find "$LEGACY_ROOT" \( -type l -o -perm /222 -o -writable \) -print -quit)"
test -z "$UNSAFE_PATH" || { echo "snapshot contains a writable path or symlink: $UNSAFE_PATH" >&2; exit 2; }
```

wrapper 要求 `LEGACY_ROOT` 精确等于上述快照路径，并在创建作业输出前遍历检查快照内没有符号链接、写权限位或当前用户可写路径；传入原始 source root、可写副本或带符号链接的快照都会 fail closed。导出器继续逐文件校验五个固定 SHA256，并把 sector contract 与间接 include 的路径和哈希写入 payload、manifest；当前 runner 也会再次核验这些 provenance 字段。原始目录不是 Git 工作树，因此这五个 SHA256 是快照身份依据；`source_commit` 只标识 projection 源码的已审计来源。

八个旧离散字符按 frozen `WEIGHT11_SECTORS` 顺序重建：

|序号|PH|X|Ry|基底维数|旧源能级|exact-L branches|
|---:|---:|---:|---:|---:|---:|---:|
|1|+|+|+|261498|40|17|
|2|+|+|−|261498|40|16|
|3|+|−|+|258638|40|17|
|4|+|−|−|258638|40|16|
|5|−|+|+|258638|40|17|
|6|−|+|−|258638|40|16|
|7|−|−|+|261498|40|17|
|8|−|−|−|261498|40|16|

旧 `build_workspace` 只命名其中四个 sector。sidecar exporter 从冻结 workspace 的 `cfs11`、`qnf11`、Hamiltonian/L2/C2 terms 按该清单构造八个 `Basis`，调用冻结旧 `diagonalize_sector` 重新计算每组 40 态；这是对冻结旧代码的重建结果，不是从历史八扇区逐态归档 CSV 读取。此前看到的两个 Z11 cache 为 exit=1/NOT_RUN，不用作基线。CSV 和向量 payload 按物理 sector 标签及能量簇/`(ell,C2)` 多重集比较，旧 state index 只保留为来源索引。

## 资源与运行方式

作业请求 `long` 分区、单节点单 task、8 个物理核、128 GiB 内存和 2 天时限，不启用独占节点；wrapper 还会拒绝非 8 核分配。Julia 固定使用 `/cluster/releases/current/software/julia/1.11.7/bin/julia`，线程数等于 `SLURM_CPUS_PER_TASK`；OpenBLAS、OMP、MKL 各 1 线程。两个阶段使用同一固定求解配置：每个 exact-L 分支以 `N8_INITIAL_NEV=42`（40 态目标加两个 guard）起步，最多扩展到 `N8_MAX_STATES=160`，`tol=1e-8`、`atol=1e-7`、`maxiter=1200`；若边界簇或 guards 不足，现有 runner 仍会自适应扩展。summary/manifest 记录实际配置。两个阶段依次运行，并各自通过 `cluster/measure.py --bind-physical` 保存逐秒进程树 RSS/CPU 采样及 `resources.json`。

集群身份使用与 q00 runner 相同的 fail-closed 契约：运维总册确认唯一实际 Slurm `ClusterName` 为 `BootstrapCluster`，其环境变量值为小写 `bootstrapcluster`；`cluster-example` 仅是 SSH 登录别名和项目 canonical marker。wrapper 用 `scontrol show config` 读取实际名，并要求 Slurm 注入的 `SLURM_CLUSTER_NAME` 已存在且与其大小写无关地匹配；wrapper 保留该运行时变量，不会设置或改写它。wrapper 只另行设置 `N8_CLUSTER_NAME=cluster-example` 和捕获值 `N8_SLURM_CONFIG_CLUSTER=bootstrapcluster`。两个 Julia 阶段都要求存在 Slurm job ID、canonical 名精确为 `cluster-example`，且运行时 `SLURM_CLUSTER_NAME` 与 wrapper 捕获值大小写归一后一致并为 `bootstrapcluster`。未知 Slurm 名、将 `cluster-example` 当作 Slurm 名、缺值或两者冲突都会 fail closed。summary/manifest 同时保留 canonical 名、实际 Slurm 名和捕获值。

8 核、128 GiB、48 小时是覆盖 8 个旧源 sector 导出、至少 320 个旧参考态和 132 个 exact-L branch 的保守申请，并非本工作负载的实测峰值或耗时预测。仓库中可查到早期八扇区 N=8 资源记录，但本次每扇区至少 40 态并保留边界整簇的导出和 132-branch 当前回归尚无 cluster-example 实测；作业结束后应根据两阶段的 `resources.json` 决定后续资源申请。48 小时超过 `normal` 的已记录时限，因此指定 `long` 分区；该申请不使用独占节点。

在 cluster-example 上使用真实的不可变部署路径和结果根路径；`LEGACY_ROOT` 必须使用上文已创建并校验的只读快照路径，不能使用可写 source root。该命令只提交作业；最终工件与进程级遥测由脚本写入新建的作业目录。

```bash
DEPLOY=/cluster/path/to/frozen-gemini-gpt-deployment
LEGACY_ROOT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920
RESULTS_ROOT=/nfs/work/path/to/results
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
OUTPUT_BASE="$RESULTS_ROOT/n8_q11_two_stage_$STAMP"
mkdir -p "$OUTPUT_BASE/scheduler"
cd "$OUTPUT_BASE/scheduler"
sbatch "$DEPLOY/cluster_n8/n8_q11_two_stage.sbatch" \
  "$DEPLOY" "$LEGACY_ROOT" "$OUTPUT_BASE"
```

脚本会拒绝落在冻结 `DEPLOY` 或固定只读 `LEGACY_ROOT` 内的输出根：先对 candidate 执行 `realpath -m` 并在任何 `mkdir` 前检查，再创建输出根并以 `realpath -e` 检查实际路径；生成的 `RUN_DIR` 也会在创建前检查。路径不合规时会在创建作业目录或打开 `job.log` 前 fail closed。提交时应从部署目录之外的 `OUTPUT_BASE/scheduler/` 运行 `sbatch`，使 Slurm 的 `.out/.err` 也留在部署外。脚本还会拒绝已有同 job ID 的输出目录、验证输入路径和 Slurm allocation，并将非零阶段退出码传给 Slurm。`n8-q11-%j.out/.err` 保存在提交工作目录 `OUTPUT_BASE/scheduler/`；`OUTPUT_BASE/n8_q11_JOBID/` 保存 `job.log`、`node.txt`、阶段日志、`status.tsv`、两阶段遥测、旧导出和当前回归输出。当前回归会在 `current_q11_regression/` 下自行创建带 cluster/job ID 的 run 子目录。

## 结果范围与留存

当前 q11 runner 的成功状态是 N=8 物理比对的补充谱门：它验证各 exact-L 窗口及 H/C2 完整作用，并按物理 sector 标签、能量簇和 multiplicity 对比旧谱；不按 state index 匹配。新态 L2 只使用 exact-L 标签，独立原始 M=0 基底 L2 action witness 状态为 `not_measured`。因此即便 q11 窄谱门通过，完整 N=8 物理验收和 N=10 readiness 仍被 L2 witness 阻断。它没有跨基底 isometry，因此不能声称向量简并子空间重叠已验证。旧导出 `manifest.tsv` 会给出每 sector 的维数、实际发布态数、H/L2/C2 最大残差、最大 norm 偏差和 Gram 偏差；逐态 CSV 与向量 payload 各自有 SHA256。仔细检查 runner 的 `summary.toml`、`run_manifest.toml`、`exact_L_branch_manifest.csv`、`q11_global_state_match.csv` 和 `q11_global_energy_clusters.csv`，确认 8 组、132 分支、至少 320 个旧态及窗口/残差门的实际状态。

该 q11 runner 不计算四个 `L=0/1` K/OPE channel 请求，也不覆盖 `q=0` 对照门；既有四个 K/OPE 诊断仍只代表原先请求的 channel，不因八个全局谱扇区重算而扩展或通过。q00 raw240 的 `20×12=240` 态与 Atlas `20×72=1440` 态是两个独立门槛；raw240 通过不代表 Atlas 全谱窗通过。K/OPE、Atlas、向量子空间以及其他交付门完成前，overall N=8 状态仍应记录为 incomplete。

需将提交时部署版本/校验值、旧项目冻结哈希、Slurm job ID、Slurm `.out/.err`、`status.tsv`、`node.txt`、两阶段 `logs/` 与 `telemetry/`、导出的 CSV/vector/manifest，以及当前回归目录中的所有 summary、manifest、branch records 和 match CSV 一并留存。不要只保存脚本的 exit code；科学门状态以 runner 生成的 summary/manifest 为准。

三类 N8 Slurm wrapper 共用的冻结部署身份格式、来源根列表、清单生成命令及 runner/作业产物字段，见 `n8-q00-cluster-example-submit.md` 的“冻结部署身份”小节（原路径 `n8-q00-cluster-example-submit.md`）。所有 wrapper 都拒绝将结果根解析到 `DEPLOY` 内；q11 wrapper 同样在两个阶段开始前先验证唯一冻结快照。wrapper 源码属于冻结来源清单，改动后必须随最终快照重新生成部署身份文件；作业不会改写部署目录。


v6边界规则：40是最低发布态数。先求48态，发布到包含第40态的完整边界簇末端，并要求簇后至少2个已复核guard。若不足，每次增加16态，最高160态；到上限仍不完整则明确报告未闭合。CSV、payload与manifest记录各扇区实际发布/求解数，总行数为各扇区实际数之和。

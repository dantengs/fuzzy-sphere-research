# ResearchCluster 可复用运行环境

运维核对：2026-12-21（UTC+8）。角色已暴露，仅核对依赖和提交入口；不是科学设计/审查。已阅读当前 USER_SCOPE。没有读取事件正文或本轮结果，没有执行科学 import、测试或作业，没有修改远程依赖及 MC/ED 工作树。

## 已现场核实的路径

通过 `ssh ResearchCluster` 读取文件元数据、配置文本，以及两个解释器的 `--version`；未导入 NumPy、SciPy 或 FuzzifiED。

| 项目 | 复用路径 / 版本 |
|---|---|
| Python | `/scratch/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python`，3.9.25 |
| Python 依赖目录 | `/scratch/researcher/venv_dqcp_v2/lib/python3.9/site-packages` |
| NumPy / SciPy | 读取上述目录的 `METADATA`：2.0.2 / 1.13.1 |
| Julia | `/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified/runtime/julia-1.11.7/bin/julia`，1.11.7 |
| Julia project | `/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified/project-r4` |
| Project.toml | 上述目录中，存在且只读；声明 FuzzifiED UUID `b45b6d2d-92f2-400f-a7df-d2d897927e5f` |
| Manifest.toml | 同目录，存在且只读；FuzzifiED 2.0.1、`pinned = true` |
| Julia depot | `/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified/depot-r4`，现有只读目录 |
| FuzzifiED 包 | `depot-r4/packages/FuzzifiED/Ikpxj/Project.toml` 存在，版本 2.0.1 |
| Slurm 入口 | `/usr/bin/sbatch`、`/usr/bin/srun` 存在 |

Python 环境的 `pyvenv.cfg` 为 `include-system-site-packages = true`；其 `lib/python3.9/site-packages/ising_af_gk_dependencies.pth` 指向上述共享依赖目录。不要误认此 runtime 内没有 NumPy/SciPy，亦不需现场 pip 安装。`-E -s` 沿用旧入口，仍使用该环境的现有 `.pth`。

Julia 沿用离线、禁自动预编译及 `--compiled-modules=no` 的旧入口，避免修改只读 depot。此处只确认文件和版本可复用，不宣称本轮模块导入或物理测试已通过；这些必须按本轮阶段在 epyc9755 计算节点执行。

## 普通单任务 sbatch 模板

以下只是待协调者按已审查阶段使用的入口模板，未创建远程脚本、目录或提交任务。MC 与 ED 分别使用各自的新源码/输出/日志目录。不要沿用旧数组、旧样本数或旧任务表。

```bash
#!/bin/bash
#SBATCH --job-name=ising-onegap
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --open-mode=append
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1
export JULIA_NUM_THREADS=1
EDBASE=/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified
export JULIA_DEPOT_PATH="$EDBASE/depot-r4" JULIA_LOAD_PATH="@:@stdlib"
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
exec "$@"
```

由协调者在提交参数中给出本阶段需要的 `--time`、`--mem`、`--chdir`，以及独立日志路径，例如 `--output="$RUN/logs/%j.out" --error="$RUN/logs/%j.err"`。`RUN` 应指向本轮某一角色/某一阶段的新目录；提交前建立 mode 700 的日志目录并设 `umask 077`，让 Slurm 打开的 stdout/stderr 也保持私有。不要在运行中读取其中可能包含的科学输出；仅查询允许的状态字段。日志完整保留，不用它们向干净作者传递结果。

可传给模板的解释器前缀如下；其后的脚本、参数完全采用本轮作者交付并已审查的 CLI，不从旧实验推断：

```bash
# MC / Python 预检：其后接本轮已审查脚本的绝对路径及参数
/scratch/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s

# ED / Julia 预检：其后接本轮已审查脚本的绝对路径及参数
/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified/runtime/julia-1.11.7/bin/julia \
  --startup-file=no --history-file=no --compiled-modules=no --threads=1 \
  --project=/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified/project-r4
```

单任务批处理分配后直接 `exec` 与原入口一致，无需另造调度层。提交前仍由协调者现场查询 `epyc9755` 资源；本次没有核实即时空闲情况，也没有将环境复用核对视为任何科学阶段 PASS。

## 核对来源

- `.coordination/ising-ground-statistics-20261220/mc_n5.sbatch`：Python 绝对路径、单线程环境变量、`-B -E -s`；只复用环境，不复用其数组、任务数和科学运行参数。
- `.coordination/ising-ground-pqmc-20261220/preflight.sbatch`：相同 Python 环境的计算节点预检入口。
- `.worktrees/ising-ground-fuzzified/experiments/ising_fuzzified_benchmark/n5_ground.sbatch`：Julia runtime、Project、depot 和离线参数。
- 远程现场读取：上述解释器/环境文件存在性、版本文本、`.pth`、Python 包 `METADATA`、Julia Project/Manifest 与 FuzzifiED 自身 Project。没有科学运行验证。

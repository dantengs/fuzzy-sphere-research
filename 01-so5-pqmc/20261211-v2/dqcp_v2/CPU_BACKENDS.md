# CPU 后端与集群整链对照

## 在生产点选择后端

以下设置用于 `quadrature_strang2` 传播层和 v2 的 QR 计算。Stage-1 的 Slurm 入口继承这些环境变量。传播子实例的 `backend` 属性给出实际选择。

| 环境变量 | 取值 | 默认行为 |
|---|---|---|
| `DQCP_V2_LAYER_BACKEND` | `auto`、`cpp`、`numba`、`numpy` | `auto` 优先加载已构建的 C++ 库，其次选 Numba，再选 NumPy |
| `DQCP_V2_LAYER_LIB` | 计算节点可读的共享库绝对路径 | 在 `dqcp_v2/native/` 查找平台库 |
| `DQCP_V2_SAMPLER_BACKEND` | `auto`、`cpp`、`python` | 有计算库时，高斯逐片 pCN 选 C++ |
| `DQCP_V2_MEASUREMENT_BACKEND` | `auto`、`cpp`、`python` | 有计算库时，多端点 Green 的 QR 历史、全多重态及单独的电流测量选 C++ |
| `DQCP_V2_COMPUTE_LIB` | 计算节点可读的共享库绝对路径 | 查找 `dqcp_v2/native/libdqcp_v2_compute.so` |
| `DQCP_V2_TENSOR_MODE` | `guarded`、`plain` | 默认开启 `guarded`。仅在 C++ 全通道测量中生效，`plain` 用于消融对照 |
| `DQCP_V2_BRIDGE_QR` | `shared`、`reference` | `shared` 复用中点两侧的 QR |
| `DQCP_V2_GREEN_QR` | `cached`、`reference` | `cached` 复用前向区间的三角因子 |

生产点 `dqcp_v2.so5_pqmc`、电流 `dqcp_v2.current_campaign` 和 Stage-1 `dqcp_v2.cluster_stage1_campaign` 均接受以下三个独立选项。命令行或 Python 显式参数优先于环境变量。若默认目录没有库，`auto` 使用已有后端。指定了错误的库路径、ABI 不兼容或显式请求不可用的 C++ 时会报错。

| 组合 | 附加命令行参数 |
|---|---|
| 本轮快速路径 | `--layer-backend cpp --sampler-backend cpp --measurement-backend cpp` |
| 仅替换采样 | `--layer-backend cpp --sampler-backend cpp --measurement-backend python` |
| 本轮参考 | `--layer-backend cpp --sampler-backend python --measurement-backend python` |
| Numba 传播对照 | `--layer-backend numba --sampler-backend python --measurement-backend python` |

Python 的 `run_singlet_chains` 和 `run_resumable_point` 可传 `propagator_kwargs={"backend":"cpp"}, sampler_backend="cpp", measurement_backend="cpp"`。直接使用 `SlicePCNSampler` 时传 `sampler_backend`，调用 `measure_spin_all`、`measure_spin_current`、`measure_spin_singlets` 或单对及多对 Green 函数时传 `measurement_backend`。整路径 pCN 和离散三点场更新仍由 Python 实现，N=1 多重态也保留原实现。以上情形使用 `auto` 或 `python`。

新增的 `execution_backend` 位于每批 checkpoint 的 JSON 记录中，保留实际后端、计算库与传播库路径及 SHA-256、OpenBLAS 路径和运行计数。原始 NPZ 键和链号不变。新后端不会改写已完成批次，电流程序继续校验源码哈希。旧电流任务请用对应源码续跑或在新目录启动。

### 在登录节点构建一次

本集群的 EPYC7J13 计算节点没有 g++。在登录节点使用 GCC 11，从待运行的源码目录构建到共享文件系统，随后将同一库路径导出给各 worker。下面的 `run` 应指向本轮独立目录，`src` 指向其中候选代码的根目录。

```bash
src="$run/candidate"
export DQCP_V2_LAYER_LIB="$run/lib/libdqcp_v2_layer_znver3.so"
export DQCP_V2_COMPUTE_LIB="$run/lib/libdqcp_v2_compute_znver3.so"
g++ --version
make -C "$src/dqcp_v2/native" CXX=g++ ARCH_FLAGS=-march=znver3 \
    OUTPUT="$DQCP_V2_LAYER_LIB" COMPUTE_OUTPUT="$DQCP_V2_COMPUTE_LIB"
sha256sum "$DQCP_V2_LAYER_LIB" "$DQCP_V2_COMPUTE_LIB"
export DQCP_V2_LAYER_BACKEND=cpp DQCP_V2_BRIDGE_QR=shared DQCP_V2_GREEN_QR=cached
export DQCP_V2_SAMPLER_BACKEND=cpp DQCP_V2_MEASUREMENT_BACKEND=cpp DQCP_V2_TENSOR_MODE=guarded
```

上述目标适用于这次指定的 Zen 3 节点。混合 x86-64 节点可用 `ARCH_FLAGS=-march=x86-64`，并为该库指定另一输出文件名。独立命名也避免 `make` 因已有文件而跳过架构变更。传入 `DQCP_V2_LAYER_LIB` 后，基准作业直接加载该文件。[构建规则](native/Makefile) · [作业脚本](cluster_native_chain.sbatch)

## 采样和测量的数值保护

高斯增量和均匀随机数沿用每条链原有的 NumPy 随机流。C++ 按时间片顺序计算三个分支的新旧行列式权重和接受位。Python 负责提出集体零模更新、混合它的桥权重和热身调步。逐片和集体更新均比较 `log(u) < new - old`。若差距不超过 `64 * eps64 * slices * (1 + |new| + |old|)`，丢弃该批的整次临时扫描，恢复场、步长、目标权重和各链 RNG，按原 Python 顺序重算一次。C++ 数值检查失败也走这条路径。若原实现也失败，保留扫描前状态并上报异常。`reference_replays` 按批次扫描计数，`near_replays` 是其中由临界决定触发的次数。该阈值是保守的经验判据。

测量端复用同一批粒子和对偶 QR 历史。区间求解、逐链 DD 升精度、投影残差复查、单态 Wick 及等时量沿用原路径。C++ 计算逐个 M 的分量。对每个端点对和链，若 `||G||_F^4 > 4096 * max(1, min(|T|, |dT_-1|, |dT_0|, |dT_1|, |mean dT|))`，用至少 64 位有效尾数的 `long double` 重算四项，并在降回双精度前完成 dT 平均。`tensor_refinements` 每次按端点对和链计一次。张量保护只处理收缩抵消，Green 输入精度仍取决于原有 QR 和 DD 门槛。`UNRESOLVED_LONG_PRODUCT_CERTIFICATE` 保持不变。

## 本轮采样、测量和回放的集群复算

在独立目录 `$run` 下准备 `frozen/dqcp_v2`（本次接入前）和 `candidate/dqcp_v2`（接入后）。两份源码使用同一传播库。脚本从指定快照读取计算库。每阶段、每批使用同一任务名、根种子、链号及锚点。为便于复算，脚本把冻结版本的驱动单独放在根目录。

```bash
set -euo pipefail
cd "$run"
src="$run/candidate/dqcp_v2"
cp "$src/benchmark_compute.py" "$run/benchmark_compute.py"
make -C "$src/native" CXX=g++ ARCH_FLAGS=-march=znver3 \
    OUTPUT="$run/libdqcp_v2_layer.so" COMPUTE_OUTPUT="$run/candidate/libdqcp_v2_compute.so"
node=epyc7j13-256-1
sbatch -w "$node" "$src/cluster_compute.sbatch" "$run" candidate tests
for stage in frozen python sampler green spin guarded replay
do
    snap=candidate
    if [[ $stage == frozen ]]; then snap=frozen; fi
    sbatch --array=0-3 -w "$node" -o "$stage-%A_%a.log" \
        "$src/cluster_compute.sbatch" "$run" "$snap" "$stage" full
done
# After all tasks finish, run on the downloaded files or in a Slurm step.
python "$src/verify_compute.py" --out "$run/full"
```

顺序为冻结基线、保留的 Python 实现、C++ 采样、再加 C++ Green 历史、再加普通双精度多重态、开启张量保护、强制回退。只有 `green` 和 `replay` 在驱动内隔离或注入测试行为。最后一项分别在热身期和生产期开头触发逐片与集体回放。计时在预热后开始，包含初始化、热身、全部测量和轨迹记录，不含写盘。额外的 `extra.npz` 保存 22 个逐 M 分量、集体决定、逐扫重权、局部步长和随机状态摘要。逐阶段及首尾比较见 `comparison.json`。[驱动](benchmark_compute.py) · [核对程序](verify_compute.py) · [集群脚本](cluster_compute.sbatch)

## 上轮传播层和 QR 缓存的分步对照

每轮使用新的共享目录。保留改造前的实际 Python 源码，包括当时已有的工作树修改。在 `reference/` 和 `layer-only/` 各放一份该包。仅在 `layer-only/dqcp_v2/` 更新 `propagator.py` 并加入 `native/`。`candidate/` 放本轮完整代码，三个目录各自包含 `dqcp_v2/__init__.py`。把候选版本的 `benchmark_native_chain.py` 复制到 `$run/benchmark_native_chain.py`，由同一个驱动分别导入三个源码快照。

| 阶段 | 源码目录 | 传播层 | 桥 QR | 多端点 Green QR |
|---|---|---|---|---|
| `baseline` | `reference` | Numba | 旧顺序 | 旧顺序 |
| `layer` | `layer-only` | C++ | 旧顺序 | 旧顺序 |
| `bridge` | `candidate` | C++ | shared | reference |
| `greens` | `candidate` | C++ | shared | cached |

**提交示例。** `node` 应指定能运行已编译库的同一台节点。数组索引 0、2 对应两组独立的 $N=8$ 双链批次，1、3 对应两组 $N=12$ 单链批次。各阶段取相同链号、种子、锚点、步长与测量计划。下面按阶段设置 Slurm 依赖，最后的 `compare` 会核对三个相邻阶段和首尾阶段。本次节点为 `epyc7j13-256-1`，归档根目录为 `/nfs/work/researcher/dqcp_v2_native_bench_20261211.F99AKB`。

```bash
set -euo pipefail
node=epyc7j13-256-1
job="$src/dqcp_v2/cluster_native_chain.sbatch"
dep=()
for stage in baseline layer bridge greens compare
do
    id=$(sbatch --parsable --array=0-3 --nodelist="$node" --export=ALL \
        "${dep[@]}" "$job" "$run" "$stage" full)
    dep=(--dependency="afterok:${id%%;*}")
done
```

`full` 使用 Stage-1 的完整链长。在当前主组，每条链热身 800 次（$N=8$）或 1000 次（$N=12$），随后做 720 次 sweep、360 次全通道测量，依次进入 B1/B2/B3。`short` 将热身及每块的测量数各缩短为 1，可先用于核对环境。每个 worker 绑定一核，BLAS 单线程。[基准驱动](benchmark_native_chain.py) · [Stage-1 配置](cluster_stage1_campaign.py)

## 读取结果

- `$run/full/N{n}_r{replica}/{stage}/timing.json` 记录实际后端、种子、CPU 亲和性、源码及库的 SHA-256、DD 计数和 `elapsed_s`。同一组链的加速比取 `baseline.elapsed_s / greens.elapsed_s`。计时覆盖采样器初始化、全部 sweep、测量及原始轨迹采集。JIT 预热和写盘在计时区间之外。
- 同目录的 `checkpoint.npz` 保存最终场、链号、三块累计原始分子与权重。`trace.npz` 保存逐片接受位图、每扫对数目标、测量中的 DD 标志及原始关联函数。
- `$run/full/N{n}_r{replica}/comparison.json` 给出各对比的 `passed`、各数组的 `max_abs`、`max_scaled`，以及接受位图的差异位数。比较先核实输入文件 SHA-256、同节点与链配置。整数、布尔值、最终场和步长必须相同。其余原始量逐元素要求 `abs(x-y) / max(1, abs(x), abs(y)) <= 1e-9`。浮点诊断最大值的选场记录 `worst_*` 单列保存在原始文件中，不参与这个判据。[比较实现](benchmark_native_chain.py)

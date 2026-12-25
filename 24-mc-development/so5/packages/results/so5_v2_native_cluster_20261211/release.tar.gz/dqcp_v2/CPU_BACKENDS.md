# CPU 后端与集群整链对照

## 在生产点选择后端

以下设置用于 `quadrature_strang2` 传播层和 v2 的 QR 计算。Stage-1 的 Slurm 入口继承这些环境变量。传播子实例的 `backend` 属性给出实际选择。

| 环境变量 | 取值 | 默认行为 |
|---|---|---|
| `DQCP_V2_LAYER_BACKEND` | `auto`、`cpp`、`numba`、`numpy` | `auto` 优先加载已构建的 C++ 库，其次选 Numba，再选 NumPy |
| `DQCP_V2_LAYER_LIB` | 计算节点可读的共享库绝对路径 | 在 `dqcp_v2/native/` 查找平台库 |
| `DQCP_V2_BRIDGE_QR` | `shared`、`reference` | `shared` 复用中点两侧的 QR |
| `DQCP_V2_GREEN_QR` | `cached`、`reference` | `cached` 复用前向区间的三角因子 |

生产点入口 `python -m dqcp_v2.so5_pqmc` 和电流入口 `python -m dqcp_v2.current_campaign`可通过 `--layer-backend cpp` 或 `--layer-backend numba` 显式选择。Python 调用可传 `make_propagator(..., backend="cpp")` 或向 `run_singlet_chains` 传 `propagator_kwargs={"backend":"cpp"}`。显式指定 C++ 时加载器校验 ABI，失败会报错。传播子 (`propagator.py`) · 动态库加载 (`__init__.py`)

### 在登录节点构建一次

本集群的 EPYC7J13 计算节点没有 g++。在登录节点使用 GCC 11，从待运行的源码目录构建到共享文件系统，随后将同一库路径导出给各 worker。下面的 `run` 应指向本轮独立目录，`src` 指向其中候选代码的根目录。

```bash
src="$run/candidate"
export DQCP_V2_LAYER_LIB="$run/lib/libdqcp_v2_layer_znver3.so"
g++ --version
make -C "$src/dqcp_v2/native" CXX=g++ ARCH_FLAGS=-march=znver3 OUTPUT="$DQCP_V2_LAYER_LIB"
sha256sum "$DQCP_V2_LAYER_LIB"
export DQCP_V2_LAYER_BACKEND=cpp DQCP_V2_BRIDGE_QR=shared DQCP_V2_GREEN_QR=cached
```

上述目标适用于这次指定的 Zen 3 节点。混合 x86-64 节点可用 `ARCH_FLAGS=-march=x86-64`，并为该库指定另一输出文件名。独立命名也避免 `make` 因已有文件而跳过架构变更。传入 `DQCP_V2_LAYER_LIB` 后，基准作业直接加载该文件。构建规则 (`Makefile`) · [作业脚本](cluster_native_chain.sbatch)

## 冻结基线并提交分步对照

每轮使用新的共享目录。保留改造前的实际 Python 源码，包括当时已有的工作树修改。在 `reference/` 和 `layer-only/` 各放一份该包。仅在 `layer-only/dqcp_v2/` 更新 `propagator.py` 并加入 `native/`。`candidate/` 放本轮完整代码，三个目录各自包含 `dqcp_v2/__init__.py`。把候选版本的 `benchmark_native_chain.py` 复制到 `$run/benchmark_native_chain.py`，由同一个驱动分别导入三个源码快照。

| 阶段 | 源码目录 | 传播层 | 桥 QR | 多端点 Green QR |
|---|---|---|---|---|
| `baseline` | `reference` | Numba | 旧顺序 | 旧顺序 |
| `layer` | `layer-only` | C++ | 旧顺序 | 旧顺序 |
| `bridge` | `candidate` | C++ | shared | reference |
| `greens` | `candidate` | C++ | shared | cached |

**提交示例。** `node` 应指定能运行已编译库的同一台节点。数组索引 0、2 对应两组独立的 $N=8$ 双链批次，1、3 对应两组 $N=12$ 单链批次。各阶段取相同链号、种子、锚点、步长与测量计划。下面按阶段设置 Slurm 依赖，最后的 `compare` 会核对三个相邻阶段和首尾阶段。本次节点为 `epyc7j13-256-1`，归档根目录为 `/scratch/researcher/dqcp_v2_native_bench_20261211.F99AKB`。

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

`full` 使用 Stage-1 的完整链长。在当前主组，每条链热身 800 次（$N=8$）或 1000 次（$N=12$），随后做 720 次 sweep、360 次全通道测量，依次进入 B1/B2/B3。`short` 将热身及每块的测量数各缩短为 1，可先用于核对环境。每个 worker 绑定一核，BLAS 单线程。[基准驱动](benchmark_native_chain.py) · Stage-1 配置 (`cluster_stage1_campaign.py`)

## 读取结果

- `$run/full/N{n}_r{replica}/{stage}/timing.json` 记录实际后端、种子、CPU 亲和性、源码及库的 SHA-256、DD 计数和 `elapsed_s`。同一组链的加速比取 `baseline.elapsed_s / greens.elapsed_s`。计时覆盖采样器初始化、全部 sweep、测量及原始轨迹采集。JIT 预热和写盘在计时区间之外。
- 同目录的 `checkpoint.npz` 保存最终场、链号、三块累计原始分子与权重。`trace.npz` 保存逐片接受位图、每扫对数目标、测量中的 DD 标志及原始关联函数。
- `$run/full/N{n}_r{replica}/comparison.json` 给出各对比的 `passed`、各数组的 `max_abs`、`max_scaled`，以及接受位图的差异位数。比较先核实输入文件 SHA-256、同节点与链配置。整数、布尔值、最终场和步长必须相同。其余原始量逐元素要求 `abs(x-y) / max(1, abs(x), abs(y)) <= 1e-9`。浮点诊断最大值的选场记录 `worst_*` 单列保存在原始文件中，不参与这个判据。[比较实现](benchmark_native_chain.py)

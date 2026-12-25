# 新耦合下真空与 S 两扫的环境计时

分支 `feature/dqcp-dmrg-local-eigs-1223` 从 `3387989` 开出。最初任务名保留了局部本征求解，读过真实切口计时后，开发重点移到预扩充与环境构造。[物理约定和取舍](../../docs/双根定标环境优化.md)另列。所有实验都在 research-cluster 上新增的 `/work/example/dqcp_dmrg/v0.4.0/envprofile-1223` 下。只使用本轮生成的冷启动态。

## 证据范围

每个子目录包括提交标识、输入文件摘要、源归档摘要、Slurm 任务记录、日志、实验参数、每扫检查点清单及两扫汇总。检查点的 `state.npz` 留在实验目录，只在仓库保存其摘要。全部本地证据由 `receipts.sha256` 逐个核对。求解器只读的 5ad1f49 来源为本地 Git 对象，未从运行中的定标目录提取脚本或波函数。

| 组 | 数值源 | 节点 | 作业与目的 |
|---|---|---|---|
| a1（原附件 jobs） | `47adbac` | epyc7j13-256-2 | 44546 验证保留两端的共享环境，44547 拆分 N=8 首扫及回扫耗时。probe 额外逐次计时，不作为加速基线 |
| a2（原附件 jobs） | `3e8d1e6` | epyc7j13-256-2 | 44550 N=6 单项，44559 N=8 六组消融，检验系数缓存与复用已有 C++ 投影器 |
| a3（原附件 jobs） | `669325a` 与 `5ad1f49` | example-node-384-3 | 44563 N=6，44564 N=8，44567 N=10。冻结源包和外挂模块同节点、同作业、独立进程 |
| a4（原附件 jobs） | `eba91ba` 与 `5ad1f49` | example-node-384-3 | 44571 N=10 独立复测 32 MiB 并与 96 MiB 对照，要求逐位一致 |
| a5（原附件 jobs） | `e844ec7` 和 extension（原附件 bundle.sha256） | epyc7j13-256-2 | 44578 两个冻结源各运行 N=4 两扫，另验错误摘要和错误角色会提前退出 |

从 v0.4.0 运行以下命令即可重建表格，不读取波函数或重新求解。

```bash
python -I -S -B experiments/split_roots/audit/env_profile/audit.py results_cluster/env_profile/a1 results_cluster/env_profile/a2 results_cluster/env_profile/a3 results_cluster/env_profile/a4 results_cluster/env_profile/a5
```

程序重验每份收据、两代清单摘要、输入、方向、每刀残差、总作用次数、辅助能重构、两端读数和阶段计时。参照组优先按 frozen、batch、combined 的顺序选择，单组 probe 无对照。每列秒数以 `result.json` 的原值为准。峰值 MiB 来自每个独立进程的 Linux `ru_maxrss`。两扫结束前额外的两个边界读数计入该峰值，读数秒数单列。最终峰值还含读数、小 N 的整链检查和换 g 检查。

## 独立双根插件

旧作业的源码、输入与启动环境以各组原始清单为准。由[新仓库导出工具](../../experiments/split_roots/package.py) 在 v0.4.0 目录下组装同一份 12 文件清单（原附件 bundle.sha256）。入口、加载器、Views、八个数值模块和历史来源（原附件 source.commit） 的 SHA-256 均需匹配。该操作不读取旧仓库、动态库或态文件。

~~~bash
python -B experiments/split_roots/package.py pair pair-check
~~~

下例只说明历史接入方式，须先核实目标程序的入口、版本和小尺寸结果。只适用于独立新点的 pair 分支。保留原任务的 venv、PYTHONPATH、Slurm 核数、原输入与 pilot 逐项校验、读数和输出位置。原校验全部成功后，原有 timed.py 的求解参数前插入 worker.py。不修改原输入。外挂摘要和预算须另存进新点的来源记录，日志首行 PAIR_EXTENSION 也会记录加载来源。

```bash
EXT="$PWD/experiments/split_roots/.local/pair-check"
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
export DQCP_ENV_MIB=96
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
test "$role" = pair
(cd "$EXT" && echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" | sha256sum -c - && sha256sum --quiet -c bundle.sha256)
python -Bu scripts/calibration/timed.py solve "$EXT/worker.py" scripts/cal14/solve14.py "$phase" pair
```

未指定 DQCP_ENV_MIB 时取 32。只在新 Python 进程、任何 spin_dmrg 子模块导入前附加。原生投影与矩阵乘由原环境提供，CPython 3.9、MKL 与现有共享库必须匹配。原 s14 边界版入口若是 `readout/solve14.py`，上例保留这个实际路径并保持原 `$PWD/readout` 搜索优先级。s12 则保持本身的 `scripts/cal12`、`scripts/calibration_speed`、`scripts/cal14` 等路径、拟合来源和解题许可。不能把整个实验包的 v0.4.0 加入路径覆盖该来源。

| 原包 | 原 channels.py SHA256 |
|---|---|
| `5ad1f49d24f00cacc137f6dce883fbbb32772403` | `9065397d222d7d04c44f1d1a20097bdd691d9a7a58768cacd274cc693b48e7fc` |
| `dcd71dc178a1a7fc2e6f9505d7c06d1139dc6b47` | `d92464c1ae4a5fb5fbb3212e9751be08f26ccbcfec3a73222a892ebb62f7b66e` |

两版 spin_dmrg 只差 channels.py 内的可用尺寸。实际加载的文件摘要各自与表中一致。N=4 的 44578（原附件 env-44578.out） 验证两端、预算、原模块来源和入口防护。日志末尾预期出现两次拒绝，分别对应错误摘要和错误角色，正常参数下两次均完成了往返。真实定标任务还要按来源分别走完小 N 的计划检查、初态或换耦合检查及双读数验证。N=10 的对照通过 activate 接口直接加载了相同八个数值模块。没有运行 N=12 或 N=14 以验证外挂。

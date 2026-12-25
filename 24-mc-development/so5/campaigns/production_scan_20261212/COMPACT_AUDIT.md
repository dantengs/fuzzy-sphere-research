# 逐次观测完整归档核验

2026-12-12，在 ResearchCluster 使用本轮冻结源码 `release/src` 和 `/scratch/researcher/venv_dqcp_v2/bin/python`。这是两个短链的归档检查，不是对所有参数、生产规模或归档备份的验收；原始链没有删除或修改。

集群工作根目录 `D=/scratch/researcher/dqcp_production_20261212.oCWNFh`：

| 配置 | 原始链，相对 D | 新归档，相对 D | 原目录逻辑字节 | 归档目录逻辑字节 |
|---|---|---|---:|---:|
| N=8、g=1 | `timing/timing_N8_g1p0/chain-0` | `compact_fullobs_N8_20261212` | 10,976,756 | 2,511,145 |
| N=20、g=0.5 | `timing/timing_N20_g0p5/chain-0` | `compact_fullobs_N20_g0p5_20261212` | 51,828,247 | 4,186,898 |

两链都是 `trace=1`、100 扫、30 次测量。字节数是递归文件逻辑长度总和，不是磁盘物理占用或完整写入流量；单链、短测的压缩比例不能外推至长生产链、其他 N 和 g 或共享存储并发。原始数据分别属于 run ID `f340da02bf7654926a4709ee1dba00532a471b0431f7a0a77623863a06d84625` 和 `f72323526f9df80468583ed50ec8752cf6104068c9f11da6855ede70cdea657c`。

归档时对这两条链均使用 `--top-k 30`，即全部测量数。例如 N=8：

```bash
export PYTHONPATH="$D/release/src" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/scratch/researcher/venv_dqcp_v2/bin/python -B -m frontend.compact \
  "$D/timing/timing_N8_g1p0/chain-0" "$D/compact_fullobs_N8_20261212" --top-k 30
```

每条链除 compact 自带的回读验证外，另从 `archive.generation` 读取原链与归档并逐项检查：

- `sample_indices` 恰为 0 到 29；`singlet_one`、`singlet_two`、`components`、`spin`、`spin_one` 和 `structure` 六类逐次数组，分别与归档的 `sample_` 数组比较 dtype、shape 和全部字节，均相同。
- 45 个同名保留数组逐字节一致，包括逐次能量、m²、权重、诊断、每扫随机状态字、三块原始加权和与计数。压缩的局部接受位解压后与原数组逐值一致。
- `input.bin`、`input.json` 和各启动日志逐文件 SHA-256 相同，receipt 相同；`analyze([chain], 30)` 与 `analyze([archive], 30)` 完全一致。原数组逐项 SHA-256 均与 `summary.json` 登记值一致。
- N=8 另用冻结的 `release/build/dqcp_cpu_fields` 和 `validation.replay --top-k 30` 重建，30 次测量场摘要和终场摘要通过，证据在 `compact_fullobs_N8_replay_20261212/replay.json`。N=20 没有执行场重放。

默认 `compact` 仅保存有限个逐次关联观测，**并不保留全部逐次观测**。本例通过把 `top-k` 设为测量总数，使影响排序覆盖每次测量，从而保留上述六类全部轨迹。生产配置若保持每块 120 次、共三块，则须使用 `--top-k 360`，并对每条链核验 `sample_indices` 和逐数组内容；此推论尚未在 360 次生产链上实测。`trace=0` 原本没有完整逐次关联数组，不能通过压缩补出。

归档省略 `_params`、`_rng`、最终 `fields` 和可恢复的 checkpoint 世代及段布局，只保存原数组摘要，不支持续算。逐扫 PCG64 字、接受位和步长等可用于兼容版本的场重放，但重放能力不等于可续算。活跃或可能需要续跑的链，必须保留完整的原链目录及共享的全部 segments。`input.bin` 和日志虽在本次逐文件核对，归档自身的 summary 校验不覆盖整目录的外部信任根；若要长期保存，还需要独立保存整包逐文件摘要并另行验证备份。本次没有进行任何清理或备份。

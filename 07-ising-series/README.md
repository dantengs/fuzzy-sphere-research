# 两味 Ising · 随机级数和边界抽样

标量、向量和原生后端。native 的 ops/use_cc_v3.sh 也被后续单粒子实验使用。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-12-21 01:09 | [随机阶数投影](20261221-0109-orders/) | [mc/experiments/ising_mc_benchmark/series.py](20261221-0109-orders/mc/experiments/ising_mc_benchmark/series.py) | 63 |  |
| 2026-12-21 01:38 | [标量边界标签](20261221-0138-boundary/) | [mc/experiments/ising_mc_benchmark/boundary.py](20261221-0138-boundary/mc/experiments/ising_mc_benchmark/boundary.py) | 88 |  |
| 2026-12-21 01:57 | [向量通道与能隙比](20261221-0157-vector/) | [mc/experiments/ising_mc_benchmark/vector.py](20261221-0157-vector/mc/experiments/ising_mc_benchmark/vector.py) | 134 |  |
| 2026-12-21 10:56 | [C++17 扩展首版](20261221-1056-cpp/) | [mc/experiments/ising_mc_benchmark/native/module.cpp](20261221-1056-cpp/mc/experiments/ising_mc_benchmark/native/module.cpp) | 53 |  |
| 2026-12-21 11:16 | [C++17 独立程序与一致性检查](20261221-1116-standalone/) | [mc/experiments/ising_mc_benchmark/native/standalone/runner.cpp](20261221-1116-standalone/mc/experiments/ising_mc_benchmark/native/standalone/runner.cpp) | 127 |  |
| 2026-12-21 11:33 | [时间与峰值内存对照](20261221-1133-timing/) | [coordination/ops/rss.sbatch](20261221-1133-timing/coordination/ops/rss.sbatch) | 6 |  |

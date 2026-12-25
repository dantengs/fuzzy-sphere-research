# 两味 Ising · 辅助场 G/K

G 是投影后的重叠矩阵，K 是插入哈密顿量后的矩阵。分开保存抽样、精确参考和比较程序。网格版包含未提交的实现。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-12-20 14:48 | [原始辅助场与扇区检查](20261220-1448-v1/) | [mc/experiments/ising_af_gk/estimator.py](20261220-1448-v1/mc/experiments/ising_af_gk/estimator.py) | 80 |  |
| 2026-12-20 16:35 | [扇区计数与重放核验](20261220-1635-v2/) | [mc/experiments/ising_af_gk/spectrum.py](20261220-1635-v2/mc/experiments/ising_af_gk/spectrum.py) | 121 |  |
| 2026-12-20 17:05 | [三轨道、六扇区与余子式](20261220-1705-n3/) | [mc/experiments/ising_af_gk/estimator.py](20261220-1705-n3/mc/experiments/ising_af_gk/estimator.py) | 31 |  |
| 2026-12-20 17:14 | [双尺寸网格试验](20261220-1714-grid/) | [mc/experiments/ising_af_grid/cell.py](20261220-1714-grid/mc/experiments/ising_af_grid/cell.py) | 58 |  |
| 2026-12-20 17:25 | [FuzzifiED 独立基准](20261220-1725-v3/) | [mc/experiments/ising_af_gk/supervisor.py](20261220-1725-v3/mc/experiments/ising_af_gk/supervisor.py) | 73 |  |
| 2026-12-20 18:08 | [四扇区矩阵与物理基准](20261220-1808-benchmark/) | [mc/experiments/ising_mc_benchmark/physics.py](20261220-1808-benchmark/mc/experiments/ising_mc_benchmark/physics.py) | 45 |  |
| 2026-12-20 18:34 | [多投影时间与 QR 稳定化](20261220-1834-convergence/) | [mc/experiments/ising_mc_benchmark/convergence.py](20261220-1834-convergence/mc/experiments/ising_mc_benchmark/convergence.py) | 51 |  |

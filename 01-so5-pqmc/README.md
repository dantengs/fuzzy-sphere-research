# SO(5) DQCP · 投影蒙特卡洛

从球面模型、辅助场采样到 CPU、CUDA 和独立 C++ 实现。保留旧谱学分析和后来的审查入口，旧能隙提取不宜作为基准。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-11-30 | [早期 SO(5) 集群基线](20261130-cluster/) | [so5_sphere_qmc/afqmc.py](20261130-cluster/so5_sphere_qmc/afqmc.py) | 27 | 按旧测量审查锁核实 7 个源文件。日期取自原部署目录。 |
| 2026-11-30 | [原型与小体系对照](20261130-prototype/) | [so5_sphere_qmc/ed.py](20261130-prototype/so5_sphere_qmc/ed.py) | 20 |  |
| 2026-12-01 21:41 | [Python 模型和 ED 检验](20261201-2141-python/) | [so5_sphere_qmc/](20261201-2141-python/so5_sphere_qmc/) | 44 |  |
| 2026-12-02 12:33 | [PyTorch GPU 后端](20261202-1233-torch/) | [so5_sphere_qmc/](20261202-1233-torch/so5_sphere_qmc/) | 48 |  |
| 2026-12-03 21:25 | [CUDA 多卡与分块传播](20261203-2125-cuda/) | [so5_sphere_qmc/](20261203-2125-cuda/so5_sphere_qmc/) | 87 |  |
| 2026-12-04 11:41 | [CUDA 算符、定标和三点函数](20261204-1141-operators/) | [so5_sphere_qmc/](20261204-1141-operators/so5_sphere_qmc/) | 103 |  |
| 2026-12-08 17:26 | [v1 冻结版，含 C++ CPU 和 CUDA 实现](20261208-1726-v1/) | [so5_sphere_qmc/](20261208-1726-v1/so5_sphere_qmc/) | 239 |  |
| 2026-12-11 | [第二代模型、传播、观测和谱学分析](20261211-v2/) | [dqcp_v2/so5_pqmc.py](20261211-v2/dqcp_v2/so5_pqmc.py) | 129 |  |
| 2026-12-12 | [旧版大规模扫描、有限尺寸与独立审查](20261212-production/) | [campaigns/production_scan_20261212/singlet_gevp.py](20261212-production/campaigns/production_scan_20261212/singlet_gevp.py) | 421 |  |

# 模糊球 ED · 最初复现和共同模块

ED 指精确对角化。最初代码在固定磁量子数 Lz 的扇区工作。zw 版本是本地归档编号，时间按已有部署索引。后续发展出共享物理模块和 GPU 试验。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-09-01 | [SO(5) 早期复现与角动量、算符乘积分析](20260901-dqcp/) | [dqcp_reproduction/src/so5_dqcp_spectrum.jl](20260901-dqcp/dqcp_reproduction/src/so5_dqcp_spectrum.jl) | 272 | 含同目录后续扩展。起始时间取历史项目提交。 |
| 2026-09-04 10:40:59 | [固定 Lz 历史版 zw_v0.0.1](20260904-104059-zw_v0.0.1/) | [project/dqcp_analysis/](20260904-104059-zw_v0.0.1/project/dqcp_analysis/) | 12 |  |
| 2026-09-05 12:09:09 | [固定 Lz 历史版 zw_v0.0.2](20260905-120909-zw_v0.0.2/) | [project/dqcp_analysis/](20260905-120909-zw_v0.0.2/project/dqcp_analysis/) | 25 |  |
| 2026-09-05 16:16:09 | [固定 Lz 历史版 zw_v0.0.3](20260905-161609-zw_v0.0.3/) | [project/dqcp_analysis/](20260905-161609-zw_v0.0.3/project/dqcp_analysis/) | 36 |  |
| 2026-09-10 | [GPU 矩阵作用及 O(5) 小尺寸试验](20260910-gpu/) | [src/](20260910-gpu/src/) | 95 |  |
| 2026-09-14 22:22:10 | [共用物理核心与两个模型](20260914-222210-core/) | [packages/FuzzySphereCore/](20260914-222210-core/packages/FuzzySphereCore/) | 38 |  |

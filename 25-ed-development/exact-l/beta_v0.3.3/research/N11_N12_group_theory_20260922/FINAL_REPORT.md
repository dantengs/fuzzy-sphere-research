# N11/N12 群论基础交付

N11、N12 的局部 SU(2) 系数、四个扇区的未截断根因子、结构化 C/X 中间基均完成。三个 singlet 扇区的根 Frobenius 迹通过独立 Kostant/Casimir 整数和核验。**没有构建最终完整 SO(5) 基、H、全局 Casimir 或能谱。**

“目标维数”是精确群论副本空间维数；“C/X 中间维数”是本轮实际构建并核验的局部 SO(4) 中间空间，尚须施加剩余 SO(5) 根约束，二者不可混用。

| 扇区 | N11 目标维数 | N11 C/X 中间维数 | N12 目标维数 | N12 C/X 中间维数 |
|---|---:|---:|---:|---:|
| scalar | 56,848 | 322,628 | 424,272 | 2,712,406 |
| descendant | 165,446 | 948,840 | 1,253,763 | 8,044,632 |
| stress | 273,866 | 1,561,374 | 2,073,455 | 13,269,989 |
| vector | 162,694 | 824,249 | 1,263,533 | 7,159,701 |

精确目标计数复用已有全 SO(5) 表：14 个现存归档文件 SHA256 全部匹配，并以独立局部占据枚举/Kostant 分支核验八个扇区。旧归档中的 `mathematica.log`、`fresh_characters/DIMENSIONS_COMPLETE` 未随快照保存；实际计数及 Mathematica 交叉核验 JSON/CSV 均在，不凭旧完成标记判定本轮结果。

| 验证及运行量 | N11 | N12 |
|---|---:|---:|
| 成功计算任务 | 2713 | 2716 |
| 成功 driver 时间 | 247.84 s | 1,901.38 s |
| 局部 Q 块数 | 663 | 857 |
| 最大局部输入维数 | 827 | 2,542 |
| 最大局部根残差 | 3.98e-14 | 9.66e-14 |
| 最大局部 Gram 误差 | 2.00e-14 | 3.51e-14 |
| 最大 C/X 作用/往返残差 | 6.33e-15 | 6.28e-15 |
| 独立 singlet 根迹最大相对误差 | 5.27e-14 | 1.02e-13 |

每次基础计算分配 32 核、128 GiB、45 分钟上限；时间为成功 driver 实测，未合并 N12 初次失败任务 2714。该次 `gesdd` 报 `LAPACKException(1)`；2716 仅对有限元素矩阵采用 QRIteration SVD 回退，共 9 次，键与大小逐项保存在报告中。rank cutoff 1e-10、局部根/Gram 阈值 2e-8 均未放宽。独立根迹审计任务为 2717、2718；迹核验不替代逐元素 CAR/相位核验或根核完备性证明。

## 后续稠密数组载荷估计

令 n 为上表 C/X 中间维数、r 为目标维数。Float64 单份显式 W 需 **8nr** 字节，Hd、Hp 各需 **8r²** 字节。以下仅为理论数据载荷，**未分配、未实测**；不含 guard、随机草图、正交化副本、算符作用缓存或其他工作区。

| 扇区 | N11：W / Hd+Hp | N12：W / Hd+Hp |
|---|---|---|
| scalar | 136.649 GiB / 48.156 GiB | 8.373 TiB / 2.619 TiB |
| descendant | 1.142 TiB / 407.880 GiB | 73.386 TiB / 22.874 TiB |
| stress | 3.111 TiB / 1.091 TiB | 200.196 TiB / 62.562 TiB |
| vector | 999.126 GiB / 394.424 GiB | 65.822 TiB / 23.232 TiB |

精确字节数及 Hd、Hp 分别载荷见 `dense_storage_estimates.csv`。本轮完成的因子化/结构化群论基础，不等于未来可负担显式稠密 W 提取或 Hd/Hp 装配。

## 产物与来源

集群根目录：`/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/group_n11_n12`。N11 使用 `N11/`，N12 成功产物使用 `N12_retry1/`；失败的 `N12/` 与 2714 日志保留。每个成功目录有 `coefficients/`、`root_factors/`、`characters/`；单个 N 的完整可复用 payload 为 10 个 JLS 文件。大数据留在集群，不覆盖已有 N10 产物。

本地 `N11_reports/`、`N12_reports/` 保存成功 summary、日志、独立迹审计；两份 `artifacts.sha256` 均完成全部 10 个 payload，配对 tower/Q/根因子/字符，防止混用不同 SVD gauge。独立审计的三个 singlet 因子 SHA256 与完整 manifest 逐一匹配，两次运行的系数源码 SHA256 也与本地源码匹配。哈希任务为 2730、2731。

完整实际部署 Julia 源快照指纹在 `source_snapshot.sha256`；本目录源码 SHA256 还位于 `submission.json` 与各 `foundation_summary.toml`。完整数字表、源码、回退证据与复现入口均保存在本目录。

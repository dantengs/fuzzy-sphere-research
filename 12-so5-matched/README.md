# SO(5) · 同窗对照与精确参考

基态投影、相同虚时间窗的精确演化、独立 FuzzifiED、固定场复查及旧分析重放。这里的 N 表示轨道数。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-12-21 20:34 | [随实验冻结的求解器基础包](20261221-2034-core/) | [core/Makefile](20261221-2034-core/core/Makefile) | 98 |  |
| 2026-12-21 20:36 | [相同投影窗下的演化与离散化](20261221-2036-projection/) | [exact/continuous.py](20261221-2036-projection/exact/continuous.py) | 93 |  |
| 2026-12-21 20:54 | [固定场与采样器检查](20261221-2054-field/) | [audit/fixed.py](20261221-2054-field/audit/fixed.py) | 14 |  |
| 2026-12-21 20:58 | [第二阶段提取与检查](20261221-2058-second/) | [blind2/extract.py](20261221-2058-second/blind2/extract.py) | 16 |  |
| 2026-12-21 21:00 | [轨道几何与条件核](20261221-2100-orbit/) | [orbit/kernel.cpp](20261221-2100-orbit/orbit/kernel.cpp) | 42 |  |
| 2026-12-21 21:27 | [独立能谱、谱权与稀疏参考](20261221-2127-fuzz/) | [fuzz/solve.jl](20261221-2127-fuzz/fuzz/solve.jl) | 23 |  |
| 2026-12-21 21:40 | [独立确认、排名和资源对照](20261221-2140-confirm/) | [score/flow.py](20261221-2140-confirm/score/flow.py) | 28 |  |
| 2026-12-21 21:52 | [更高轨道数的连续演化与阶段计划](20261221-2152-continuous/) | [cont_general/continuous.cpp](20261221-2152-continuous/cont_general/continuous.cpp) | 10 |  |
| 2026-12-21 22:00 | [离散传递、稳定化及投影诊断](20261221-2200-transfer/) | [transfer_general/discrete.py](20261221-2200-transfer/transfer_general/discrete.py) | 23 |  |
| 2026-12-21 22:27 | [同宇称分支的精确与稀疏参考](20261221-2227-even-reference/) | [even7_cont/continuous.cpp](20261221-2227-even-reference/even7_cont/continuous.cpp) | 18 |  |
| 2026-12-21 23:04 | [旧版同窗分析和固定场审查](20261221-2304-legacy/) | [legacy12/replay.py](20261221-2304-legacy/legacy12/replay.py) | 12 |  |

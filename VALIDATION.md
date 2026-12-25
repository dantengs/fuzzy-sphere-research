# 公开版核验记录

2026-12-25 · [导航](README.md) · [文件校验与恢复](ARCHIVE.md) · [引用](ACKNOWLEDGMENTS.md)

本次检查覆盖源码一致性、归档恢复、小体系数值测试和选定数据表的复算。大尺寸求解、完整随机链、全部历史编译目标和论文结论没有在本次发布中重跑。旧文档中的“通过”或“冻结”只描述相应历史阶段。

## 可在普通工作站复算的项目

本次使用 Windows、CPython 3.14.6、NumPy 2.4.6、SciPy 1.18.1、SymPy 1.14.0、mpmath 1.3.0 和 PyPDF2 3.0.1。单元测试沿用各历史模块的断言。请使用独立环境并关闭 Python 的 `-O` 优化，以保留检查。

| 命令或模块 | 核验内容 | 此次结果 |
|---|---|---|
| `python -B tools/check_models.py` | 三组模块的快速子集 | 13 项通过，已包含在下列 35 项中 |
| [SO(5) 基础测试](01-so5-pqmc/20261211-v2/dqcp_v2/tests/test_foundation.py) | 角动量系数、顶角重建、传播子、小球 ED、有限投影与正交化 | 21 项通过 |
| [四味 Ising](03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/tests/test_fuzzy_ising_3d.py) | Fock 空间、不同时间的格林函数、小球采样与 ED 的对照 | 6 项通过 |
| [单锥 GNY](03-ising-sphere/20261210-gny/ising_sphere_v2/tests/test_ising_sphere.py) | 球谐积分、精确对角化、固定路径高精度对照、两种采样器和并行随机流 | 8 项通过 |
| [DMRG 定标](23-dmrg-development/main/v0.4.0/tests/test_calibration.py) | 已知根、避免外推、能量整体平移、并发计数 | 4 个合成测试通过，不涉及张量网络求解 |
| [表格复算](tools/replay_tables.py) | 从已收录数据核对下列派生量 | 10 张表通过，另通过蒙特卡洛输入的协方差与合成算例检查 |

在仓库根目录执行下列命令。`check_models.py` 自动将相应目录和 `dqcp_v2` 放到独立子进程的模块搜索路径，避免混用本机其他版本。它只调用上表的三个测试模块，未扫描运行整个归档。

```sh
python -B tools/check_models.py --full
python -B tools/replay_tables.py
python -B 23-dmrg-development/main/v0.4.0/tests/test_calibration.py CalibrationTest.test_no_extrapolation_or_turning_curve CalibrationTest.test_known_root_and_attribution CalibrationTest.test_common_vacuum_and_energy_offset CalibrationTest.test_concurrent_workers
```

## 复算从哪里开始

[Ising 共形微扰](26-spectroscopy/analysis/ising_cpt_public/)从已恢复的图 10、图 11、谱和 OPE 数字表开始。复算截距、曲线、图 10 耦合、图 8 耦合、图 11 零点，分别为 15、60、4、16、18 行。未重取论文图，也未重跑所有拟合窗口。

[SO(5) 关联比和维数](26-spectroscopy/analysis/so5_corr_1224/)从含 211 个点的基态表、固定和逐尺寸定标的谱表开始。复算交点、修正量、固定耦合比较、模型扫描和局部幂次扣除，分别为 56、8、40、1,100、5 行。交点表重新计算后作为下一步输入。表格比较保持列名和行序，数字使用绝对和相对容差各 $10^{-10}$。这是复算容差，不能作为物理误差。

[论文 MC 图数据](27-mc-reanalysis/so5/flow_source_v2/direct/)检查 128 行四列输入、共享端点引起的协方差以及若干构造模型下的导数和根。结论仅涉及检查过的程序路径。图中统计量不能代替原始链。

## 文件和来源

- [两份来源清单](index/)覆盖 19,600 项。另有 11,367 条 [ED 路径对应](25-ed-development/paths.csv)和 58 份 [DMRG 工作树映射](23-dmrg-development/snapshots.tsv)。对历史部署执行全量恢复，回读 1,456 个目标文件。DMRG 逐份检查映射，抽取 `branches/spin5-j` 试恢复并回读 617 个文件。
- 检查 Python 文件的语法及 JSON 的可解析性。TOML 中有 17 份 `coverage_template.toml` 和 2 份 `N12_ab_cluster.toml` 使用模板占位符。必须按相应流程给出实际的尺寸或耦合。未自动填入示例数值。
- 上游 Julia 库和本地补丁保留原始许可。Colab 笔记本内嵌的 36 个源文件与展开副本逐一对照。未运行笔记本中的 GPU 任务。公开文件经过凭据扫描及命中复核，历史路径作了匿名化处理。
- [历史快照的限制](ARCHIVE.md)包括外部数据、工具链、未归档的原始证据和旧路径。请勿直接执行整树作业脚本，亦不宜从文件哈希推断数值收敛。

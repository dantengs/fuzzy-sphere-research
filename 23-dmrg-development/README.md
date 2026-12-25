# SO(5) 退禁闭量子临界点的密度矩阵重整化群（DMRG）

[四态计算流程与实现](main/v0.4.0/docs/README.md) · [算法组件](main/v0.4.0/docs/components/README.md) · [物理预研](theory/README.md) · [早期版本](../16-dmrg/) · [致谢与参考文献](../ACKNOWLEDGMENTS.md)

想在模糊球上求一组低能级，可以先读[模型和对称性](main/v0.3.0/fsdmrg/model.py)，再看[两根共享基底的整扫](main/v0.4.0/spin_dmrg/sweep.py)、[单根与双根的分工](main/v0.4.0/scripts/cal14/solve14.py)和[从能量到定标点](main/v0.4.0/scripts/calibration/match.py)。v0.4.0 仍使用同级 v0.3.0 的模型、算符与计算内核，复现时保留两个目录。

## 定标问题

$N$ 个轨道、每个轨道四个费米子模式，半填充共 $2N$ 个粒子。固定作用强度 $U$，用 $g=V/U$ 调配对强度。物理哈密顿量为 $H=H_d-g H_p$，两项分别给出密度与配对作用。真空和标量 $S$ 在同一内部单态扇区取最低两根。守恒流 $J$ 和应力张量 $T$ 各做一次单根求解。求解过程中可以加罚项选态，读数时要回到物理哈密顿量。

用流的维数 2 固定能标，令 $D=E_J-E_0>0$。在同一 $g$ 下计算 $R=2(E_T-E_0)/D-3$，寻找 $R=0$ 的耦合，再独立读出 $\Delta_S=2(E_S-E_0)/D$。插值得到的候选点仍需直接计算。小写 $t$ 指 SO(5) 内部对称无迹张量，和轨道自旋 2 的应力张量 $T$ 有不同的态标签。

| 研究问题 | 从哪里读 | 值得检查的地方 |
|---|---|---|
| Julia 原型能否优于精确对角化（ED） | [v0.0.1 试验与负结果](older/pre-split/v0.0.1/docs/dqcp_dmrg_v001_conversation_report_zh.md)、[v0.0.2 文献与设计](older/pre-split/v0.0.2/docs/dmrg_literature_and_v010_plan_zh.md) | N=8 真空未收敛，避免做同精度比较 |
| 单根 block2 方案如何处理对称性 | [v0.1.0](main/v0.1.0/)、[v0.2.0 双 SU(2)](main/v0.2.0/docs/v020_build_record_zh.md)、[算符导出和部署副本](deployment/) | 使用 ED 能标的历史比较依赖参考数据 |
| 双根求解为何要监督对称性分块 | [v0.3.0 组件与验证](main/v0.3.0/docs/components/README.md)、[双根实现](main/v0.3.0/fsdmrg/paired.py) | 对读首次 N=5 失败、修正与 N=8 全态残差问题 |
| 单态共享基底可以省多少计算 | [v0.4.0 计算流程](main/v0.4.0/docs/计算流程与代码结构.md)、[缩减扩充试验](main/v0.4.0/results_cluster/pair_support/README.md) | 三项 N=10 试验都曾节省时间，均未通过逐态精度检查 |
| 哪些近似足以辨认定标点 | [停扫与文献](main/v0.4.0/docs/谱学精度与停扫.md)、[N=12 定标](main/v0.4.0/results_cluster/calibration_n12/README.md)、[跨档与错误选态](main/v0.4.0/results_cluster/spectral_control/README.md) | 分开报告同键维迭代漂移、增大键维后的变化以及重新定标引入的偏差。这里的 N=16 反例仅用于检验拒绝条件 |
| 哪些分支值得重试 | [严格联合约化](main/v0.4.0/docs/joint_kernel.md)、[拆分双根](branches/split-roots/v0.4.0/results_cluster/split_roots/README.md)、[Spin(5) 流](branches/spin5-j/v0.4.0/results_cluster/spin5_j/README.md)、[J/T 局部操作](branches/jt-local/v0.4.0/results_cluster/jt_local/README.md)、[N=14/16 实验](branches/cal1416-1224/v0.4.0/scripts/cal1416/README.md) | 功能分支含未合入的试验，计划和外推请与实测分开阅读 |

## 一次不需要集群的检查

在本目录使用 Python 3.11 或更新版本、NumPy 和 SciPy 运行以下四个合成测试。它们检验插值限制、已知根、共同能量平移和并发内存计数，均不启动求解器。

```sh
python -B main/v0.4.0/tests/test_calibration.py CalibrationTest.test_no_extrapolation_or_turning_curve CalibrationTest.test_known_root_and_attribution CalibrationTest.test_common_vacuum_and_energy_offset CalibrationTest.test_concurrent_workers
```

[校验代码](main/v0.4.0/tests/test_calibration.py)中其他测试可能依赖旧日志。完整计算还涉及 block2、编译后的数值内核和作业调度配置。早期 Julia 代码使用 FuzzifiED、ITensors 等库。[独立 ED 参考](main/v0.3.0/scripts/reference.jl)保留周正与 FuzzifiED.jl 贡献者的 MIT 声明，模型和扇区改编来源见文件头。不要将公开历史记录用作新的盲测输入。

## 恢复分支

[快照表](snapshots.tsv)记录 58 份工作目录的筛选范围与提交基线，含主线、功能分支、旧版本和审查快照。以主线 `6fa17b4` 为浏览入口。工作目录可能包含未提交变更，基线提交只用于定位历史。对相同相对路径、统一换行后内容相同的文件只保留一份。[差异表](changes.tsv)逐项指定每份快照复用哪个文件，减号表示从该快照移除。不要直接运行零散分支文件。

```sh
python restore.py
python restore.py branches/spin5-j ../restored-spin5-j
```

第一条检查目录清单并列出全部快照，第二条在尚不存在的目录中恢复所选分支并回读核对。只需 Python 标准库。主线和各历史分支仅恢复入选源码、配置、说明与部分汇总表。理论文档与部署补充单独保存。文档链接以此归档中的路径为准。旧校验值对应原环境，集群路径已替换成示例。带“原附件”标记的文件未随报告提供。没有打包计算环境、完整日志、原始作业回执、检查点或 Git 历史。移植前先审查路径、权限和输出位置。


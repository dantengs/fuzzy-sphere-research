# 单根守恒流 J 的 Spin(5) 与双 SU(2) 对照

原始目录为 `research-cluster:/work/example/dqcp_dmrg/v0.4.0/spin5j-1223`。本目录保留作业明细、输入清单、结果和检查点指纹，不分发二进制波函数或动态链接库。测试限定公开 N=6、8、10，未运行 ED。先看[物理约定和实测](../../docs/Spin5守恒流实测.md)，再看[复核方法](../../scripts/spin5_j/README.md)。

| 文件或目录 | 内容 |
|---|---|
| submissions（原附件 submissions）、logs（原附件 ） | 按提交顺序的作业号。每个作业有 `<job>.start`、`<job>.final` 和原始标准输出。Slurm 使用 UTC+8 |
| runs（原附件 ） | 冷启动的 `solve.json` 含逐扫及逐切口明细，`check.json` 含独立物理检查。重放作业只含检查，`identity.job` 是原求解编号。`checkpoints/generation_00000001` 中只保留 `manifest.json` 和 `COMPLETE`。`44699/terminal.json` 为独立末站恒等式测试 |
| 收据（原附件 receipts.sha256）及七位提交号的 `.sha256` | 前者核验导出文件，不含后生成的 CSV 和说明。各快照清单记录运行时源文件与动态库指纹。`native.sha256`、`parent.sha256` 记录复用的原生模块与绑定来源 |
| [summary.csv](summary.csv) | 每行一次测量，`kind=solve` 为求解后核验，`kind=replay` 为独立重放。`passes` 只针对[提前登记的窗口](../../scripts/spin5_j/PLAN.md)。`extra` 为中央切口每侧可加方向预算。`timed_s` 对早期试验不含未做的斜率，对重放只含核验与斜率。空字段代表未采集或不适用 |
| [comparisons.csv](comparisons.csv) | 含固定态斜率的正式冷启动对照。同尺寸使用同点参考、相同随机种子整数和物理核数。差按候选减对照，比例按候选除以对照。`both_pass` 与时间比分开。未通过不能称为同精度收益 |
| [centers.csv](centers.csv) | 每次单向扫的中央切口明细。`other_cuts_s` 为整扫时间减中央切口时间，含少量计时边界开销。`support_loss_max` 为输入左右支撑丢弃范数平方的较大者，`residual_weight_fraction` 为新两侧空间保留的局部正交残差权重比，未计物理空间外的残差 |
| [复核脚本](../../scripts/spin5_j/summarize.py) | Python 标准库只读检查。验证文件指纹、作业终态、核绑定、检查点与求解历史的一致性，复算上述三张表。只使用保存结果，不重载大张量 |

每个版本的完整提交号和输入对应关系如下。所有运行时源码与原 Git 字节逐项比对，包括 `73fcbad` 的 `pin.py`、`ec670f4` 的 `native_gemm.py`，合计 257 项。同一输入文件在不同版本中分别计数。4 份 `join.so` 快照和 `_native_gemm.so` 按已知构建散列核对，不将二进制当作源码比对。

| 提交 | 用途 |
|---|---|
| `4d7639c1bf1b2f0860313cb5a4bd948ce63c0403` | 首次小尺寸对照 |
| `2bac90585ad0af7e38b27323ea2ed872679a9dd7` | 分组复用 AB 环境 |
| `775c83792c3deeb83d6d8521256ccdd4d7d7a3ac` | N=8 对照和窗口 |
| `3731f69d9b799fec55d4a66e8a646b7311abafe4` | 换用两列终端核验，加入物理漂移与斜率 |
| `418db341169d5fefc747ee95ddf394cde4767989` | N=10 基准 |
| `1b715c5f968df42d51c0e6870ffd1414071b3e54` | 显式末站恒等式 |
| `4dc7ecebbcbcef9e6b454c7d3e10ca576846c58f` | 增加中央切口的残差扩充对照 |

## 计时和归档覆盖范围

2026-12-23 当地时间 20:05:40 到 20:40:46，跨度 35 分 06 秒。24 个作业全部正常结束，调度运行秒数之和 2688，分配物理核秒合计 38617，约 10.73 核时。各作业交叠和中间检查的时间都包含在起止跨度中。N=10 三个作业合计 2162 秒、9.61 物理核时，44671、44672 同时起跑，44702 单独进行。

共 19 个冷启动、4 次既有小尺寸态重放、1 次末站局部张量检查。冷启动 44636 没达到物理窗口，仍保留原始文件。导出包 `report-j.tgz` 的 SHA-256 为 `c5cdc2190ae3941e49ed1d9f0b7620909264a45885b8a73da56ac4b863b6d31c`，包含 163 个原始记录和一份对应的校验清单。

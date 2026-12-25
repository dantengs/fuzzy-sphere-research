# PP1 物理算符实测材料

2026-12-13 本机运行。代码仓库为 `../../dqcp_standalone`，分支 `codex/feature-so5-physical-probes`。
结果提交为 `62217cd8054875bf15272306e31a9edd8053498d`。原始采样前的代码提交为 `8793713bd276ac73cd74f0c4f2652045640562f4`。
先看 [研究报告](../../dqcp_standalone/docs/physical_results.md) 和
[44 行全表](../../dqcp_standalone/docs/physical_methods.md)，再看 [统计登记](../../dqcp_standalone/docs/physical_protocol.md)
及 [独立核验与失败记录](../../dqcp_standalone/docs/physical_audit.md)。

本包是基于全新数据的有限时间估计器比较，不能作为物理能隙的确认性盲验收。
两个尺寸均为 384 条独立链，每条 288 个同场测量。图中蓝色和深色的 ∂J 中心曲线重合。
仅 N=12 的中点同场 ∂J 信噪改善通过两项预定对照。T 的晚窗误差反而增大。

## 阅读顺序

- 图 (`curves.png`)、PDF (`curves.pdf`)、绘图表 (`curves.csv`) 只展示预定三行。
  全表 (`summary.csv`) 含各消融组合及反例。条件信噪比和重抽信噪比的标准误含义不同。
- 计划 (`plan.json`) 记录初始分组、流、程序环境和输入摘要。数据封存 (`seal.json`) 绑定所有链、尝试与重放包。
  结果摘要 (`report.json`) 绑定计算表格及全部重抽输出。`results/` 保持原样。
- `study.tar` 内有完整输入、逐扫接受历史、检查点、原始场哈希、逐场矩阵和封存文件。
  `runtime/execution.tar` 内有固定的 Makefile、源码、登记和 C++ 可执行程序。
  `runtime/review.tar` 是另存的结果文档、验证脚本及新增测试，可在本地解到上述归档恢复的 src 下面。
  复核代码与原运行代码分别存放，未把补充诊断倒签为采样前方案。
  不包含整个虚拟环境。抽样和重放需满足计划中的环境、工具位置和库摘要。
- 逐场核查 (`field_checks.json`)、独立统计核查 (`stats_checks_2.json`)、旧入口复核 (`checks.json`)
  和 仅供解释的补充诊断 (`supplement.json`) 与主结果独立存放。
  `legacy/` 的重复重放不计入样本数。分块数据和重抽向量的轴序见 [程序文档](../../dqcp_standalone/docs/physical.md)。
- 初次统计检查失败 (`stats_checks.err`) 源于无效子空间中未用坐标的填充值。原始定位输出见
  diagnose_v.log。定位程序须使用出错时版本 67a2799 的独立检查器，且设置 D 为 WSL 实验父目录。
  `unittest-*.log` 为初次未加顶层参数的发现错误，`suite-*.log` 为修正后各阶段的回归。
  工程编译尝试保存在 `runtime/build*.log`。初始静态版本未用于本次运行。
- 恢复复算记录 (`restore.json`) 列出的 15 个文件与首次分析逐字节相同。
  表格核对 (`table_checks.json`) 记录报告和图表的数据核验范围。
  `release-wsl.log` 与 `release-win.log` 是最终全套回归日志。
  归档内测试 (`restore-tests.log`) 仅用恢复后的执行与复核代码运行，18 项新增测试全部通过。

## 只从本包复算主结果

在本机 Ubuntu-24.04、Python 3.12.3、NumPy 2.5.5、SciPy 1.18.1 下执行。无需使用任何历史能级文件。
以下输出目录应当不存在，其父目录应预留约 18 GB 临时空间。不要在证据包内新建结果。

~~~bash
cd E:/research/DQCP_PQMC/dqcp_data/so5_pp1_20261213
export PATH="$HOME/.dqcp_bench_venv/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
python -B verify_restore.py "$HOME/pp1-independent-copy"
python -B verify_tables.py ../../dqcp_standalone
~~~

`verify_restore.py` 独立核验两个归档的固定摘要，在全新的临时目录解包，
执行冻结的 analyze，并逐个比对新旧结果文件 SHA-256。`verify_tables.py`
按结果包检查仓库主报告中的比较、成本、全部 44 行以及 174 个绘图点。
如需重新做实场解码和独立统计算法复算，请用 [模块文档](../../dqcp_standalone/docs/physical.md) 中的命令。
原 WSL 工作目录为 `/home/researcher/dqcp_so5_pp1_20261213`。

## 关键 SHA-256

- 计划 `1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1`
- 数据封存 `9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f`
- 结果报告 `fb514674995e07224fe67e39ce7a99a73b149140e488b7e3023594e5775cfc0b`
- 原始归档 `26ad323f536767b954de3ba023f9fca36005515b478aa0bda9dbcd3beb22e202`
- 运行源码和程序 `3cc1effeda86c098edea245b82cf558be96d32b6e58d1cf9cf3d371402cee351`

哈希仅用于核对完整性。请同时交叉核对仓库 [执行锁](../../dqcp_standalone/docs/physical_lock.md) 中的版本关系。

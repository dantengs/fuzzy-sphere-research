# S1 单态关联函数与桥采样审查

2026-12-13。本地资料，独立仓库 ../../dqcp_standalone，分支 codex/feature-singlet-bridge-audit。先读[完整报告](../../dqcp_standalone/docs/singlet_results.md)及[预登记](../../dqcp_standalone/docs/singlet_protocol.md)。所有行均保留。不据此拟合能隙或调参。

- calibration.tar 为新采样全部六组，含 384 条链和日志。plan.json、seal.json 为其中两份清单的副本。start、end 和 run.* 为采样执行记录。bin 存三个原生工具副本。共享库和环境仍使用计划中 Ubuntu-24.04 的原路径和摘要。
- runtime.tar 为采样源码 7072f37。review.tar 为首次测量、校准和大系统诊断源码 163cc32。followup.tar 为补充核验源码 cc31d04。原始大系统链分别见相邻 so5_pp1_20261213/study.tar 和 lq1_20261213/depth.tar，未重复归档。
- 小系统全表 (`compare.csv`) 包含 1,254 项。observed 为比对前的复数样本、整链删一副本和实部逐点表。各目录 report.json 绑定文件，COMPLETE 与相应 *.sha 记录摘要。只读包在 Ubuntu 内从 calibration.tar 与 followup.tar 解包实际重建过 observed 与 compare，两个 CSV 和两份报告摘要均完全一致。
- 所有尺寸完整矩阵 (`matrix.csv`)、对角元 (`points.csv`)、逐层贡献 (`bands.csv`)、组摘要 (`arms.csv`)、分层计数 (`counts.csv`)。补充描述见 分层误差与偏差 (`balance.csv`)、大系统重放 (`overlaps.csv`)、小系统多体重放 (`paths.csv`) 与 解析帧反例 (`frames.json`)。前述分层的断开部分分配等于 weighted_two 减 contribution，依赖中心化约定。
- 图 (`singlet.png`)、矢量图 (`singlet.pdf`) 与 图表数据 (`singlet.csv`) 仅摘出 k=0 系列，原表覆盖全部 k。小系统上排显示测量减离散参考。
- final-linux.log、final-win.log 为全套回归。Ubuntu 从本目录运行 `sha256sum -c SHA256SUMS` 核对文件，`python -B verify.py` 脱离仓库程序复算小系统 306 项并与既往大系统审查比较。后者要保留相邻 pp1_singlet_audit_20261213，使用支持扩展精度的 NumPy，不加 -O。输出示例见 verification.log。执行细节和限制见仓库报告。

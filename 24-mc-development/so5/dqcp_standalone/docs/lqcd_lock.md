# LQ1 本机执行锁

2026-12-13。先提交 [方案](lqcd_protocol.md) 06b3372，再按合成测试增加统一续算预算与原始矩阵诊断。最终执行版本 e3ed4fe8fd903def5cc5a3fdf2b86c5222771655，含两项补充。Ubuntu-24.04 的独立源码导出包 execution.tar SHA-256 为 c225928409fc06c68741484c228869be061151996f040b0eda38ffc731833fd6。只包含 Makefile、backend、frontend、tests/fields.cpp、tests/spot.cpp、tests/test_lqcd*.py 及两份协议。17 个新测试全部通过，含独立 N=3 重放和合成边界反例。

旧数据入口限定 PP1 封存分块及身份校验。旧数据报告 SHA-256 为 52432c4ed6476a1a0510fcd628fbdd19fccee6563083aa96f15253a478ec12d8。两个尺寸均未通过主判据，N=8 晚半有一次删组缺失。保留失败，不修改新实验或拟合规则。

新采样尚未开始。plan.json 在旧数据拟合前生成，SHA-256 为 440cff7f089190df1c04fd5201ec6ca137650a5f71fd8e4d27c8c39c7443f1eb，固定两个尺寸共 32 条独立流、源码、环境及与 PP1 相同的三个程序和 BLAS。16 个本机工作进程，单线程 BLAS。外层数据目录 dqcp_data/lq1_20261213，WSL 目录 ~/dqcp_lq1_20261213。

## 采样完成，分析前封存

12:19:06（UTC+8）完成短投影封存。两个尺寸各 16 次尝试全部成功，共 9216 个不同测量场，32 条独立流与旧组无重叠。seal.json 的 SHA-256 为 967e52395dc16388bc61f193b43d31bf331e36d0bb7c808b3fa24106a94bf421，绑定上述计划。未换流、未补样。此时尚未导出短投影观测或进行长短对比。执行目录仍为 e3ed4fe 的原始快照。

## 分析与独立复算

0568385 记录封存，12:19:31（UTC+8）打开。Windows 结果保存在相邻 dqcp_data/lq1_20261213，重要文件的 SHA-256 如下。

| 文件 | SHA-256 |
|---|---|
| results/report.json，独立短投影分块及诊断 | b9bb768f4120ec41c2ae6debd66637a81f635661a26511033317b9eee2d6668c |
| depth.tar，32 条短投影链、重放、导出和日志 | 44f0a319772792a6c53c971466f60410be06812a63c017a5048eb04fb8696ba2 |
| both/report.json，长短联合拟合 | c4c4d1805cfecae0af4e1d1f47bf034aed2b74534cb55b2d84bb47348f0dd240 |
| synthetic/summary.json，独立合成压力检验 | dfc1d792fb623a8a771c6ad76f6c5254dbd070789db50d88c21c00e5658a1a72 |
| SHA256SUMS，93 个文件全部回读核对 | 1d829487bd76c8f3d4e3791f6e83485edba981702e54d852ed1cc69a9cc40ee1 |

- 从 execution.tar 与 depth.tar 在全新目录解包重算。报告、两尺寸明细及完成标记逐字节相同。旧长投影中心、删组、收缩敏感性结果与联合拟合中对应字段完全相同。独立从分块和重建留出均值、残差、训练权重、区间和矩阵对比，核对 8262 条拟合、294 项统计和 204 项原始分量对照。见 restore.log、audit_both.log、all_models.csv。复算过程未修改采样、估计器或协议。
- Ubuntu-24.04 使用原生工具完整回归 190 项通过，Windows 175 项通过、15 项依赖 Linux 原生入口而跳过。最终套件对应 d596802，见 final-linux.log 和 final-win.log。图请使用 figures_checked/overview.pdf 及 CSV，初版 figures 中 N=8 短投影三态的零标准误为边界锁定，修正版显式标明。

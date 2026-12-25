# N9 L4 新谱重算：Job3407

提交时间：2026-10-12 10:46:20（Asia/Shanghai）。提交回执为 PENDING / Priority；具体节点尚未分配。此状态不是运行完成或物理通过。

- 资源：normal 分区，`constraint=epyc9755`，1节点/1任务，64 CPU、`hint=nomultithread`、85G内存、24小时时限。非整节点独占；程序另核对并绑定64个不同物理核。
- 计算：N=9，L=4，六个整数段组合；对角块两种交换宇称都算，初始共1741态。末端簇未闭合时允许追加保护态。
- 参数：g=0.9149510000000001，不重新调优；只复用原段基底，SHA为795f78a1cb6c8fe8ab39e2b0ba3837ebf4d17f8672590ebbeb7df84aa8e2fbdf。
- 实现：冻结Tcc_v0.1.15（6e2f75e，完整树b68f728…）加独立重算驱动。旧源态向量不导入。
- 修正：新求谱后做同宇称内C2/H Rayleigh–Ritz分辨并重新计算原H/C2残差，避免仅修targets而保留坏source。
- 门槛：两种子分别检查H/C2残差、范数、正交性和交换残差≤1e-6；各扇区末端闭合、最高态位于Δ8 cutoff之外；两个完整最低窗口能量差≤1e-7、子空间最小奇异值≥1−1e-5；旧1741态能量/C2/交换标签全映射。
- 保护：80GiB进程树RSS硬guard、原子发布整块eig/result/验收回执、输入/程序/依赖/基底哈希绑定。实际收敛计数保留。

程序先跑N4/N6同算法smoke；全部门禁通过后才产生N9的`L4_ALL_PASS`。目前只做过静态审查、部署哈希和Julia语法预检，运行测试尚未开始。

远端独立根：`/nfs/work/researcher/Tcc_N9_L4_Recompute_20261012`。

- 新谱与验收：`results/N9/summary.tsv`、`results/N9/acceptance.toml`、`results/N9/blocks/`。
- 调度日志：`logs/n9l4-3407.out`。
- 实际计算日志：`logs/N9-3407.log`。
- CPU/内存：`telemetry/N9/samples.tsv`、`latest.json`、`final.json`。

原N9结果保留。本任务产出新的L4源谱；旧KK/OPE不会因此自动换用新向量，相关KK接入仍需后续按新producer/规范更新。

提交收据（原路径 `submission_receipt_3407.json`） · 静态审查（原路径 `static_review.json`） · 固定输入（原路径 `N9.toml`）

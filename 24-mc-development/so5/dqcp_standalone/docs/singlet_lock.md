# S1 运行锁

登记 778b2bd。采样源码 7072f37。冻结目录 ~/dqcp_s1_20261213/calibration。原封不动使用 PP1 的 C++ 可执行文件和数学库。Ubuntu-24.04，16 个低优先级进程，各用单线程。

| 文件 | SHA-256 |
|---|---|
| runtime.tar | 52bf273a0e4b7a4e9e403bcd1ae53a6ca3c17efae373ee815901a80c53451794 |
| plan.json | 4c5ca0bf595504c2ec67a5a89177e906203184ea2760841fd58a9940ca9d6aa8 |
| dqcp_cpu | 4dea633be4e2a6ffc4b135b1c271e988b0c6e597e621c8639ffdc8cdf572b7ce |
| BLAS | 2a5b4c1a6311873c59132b2ceaaf3c26258a17350b7cd27ea8782a47e3322981 |

基准各长度 N=2 各 32 条、N=3 各 96 条，N=3 长侧另有强桥与关桥各 64 条，共 384 条。计划已核对。登记后参考实现开发中已计算确定性离散误差诊断，不据此变更任何规则。

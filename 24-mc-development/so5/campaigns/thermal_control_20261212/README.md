# N=8 长热化控制

这四组只用于对比原 pilot 中出现冷热差异的两个参数点。选点发生在查看旧结果之后，属于探索性复核，不是盲分析或正式生产数据。逐点保留原始 Δτ、Θ、测量端点、bridge、数值门限与单态基；热化从 1600 增至 3200 扫，生产仍为三块各 120 次测量、每两扫测量一次、trace=1。

- N=8、g=0.5、Θ=18.40：高斯和零场各 16 条新链。
- N=8、g=1.0、Θ=13.76：高斯和零场各 16 条新链。

完整比较和局限事先登记于 `registration.json`；`plan.json` 与 `configs/` 为实际配置。64 个新 PCG 初态与本轮原 5120 个初态互不相同。两个热化长度的链使用独立随机流，也存在不同的步长适应历史，不能作为同轨迹配对数据。

集群根目录：`/scratch/researcher/dqcp_thermal3200_20261212.on2_qi48`。隔离快照 freeze SHA-256 为 `3b95e4315409bc5dbbe3285459b66ec179e4aba306f048cff2d1c18cd05a977d`；核心二进制 SHA-256 为 `bfc7c5f49397f8648b236089e660215ed09b44b549770131984440f8dbd330ec`，BLAS SHA-256 为 `06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b`，均与原 pilot 相同。

标准 benchmark 25640 成功，独立预检成功；四个数组 25658–25661 每个包含链号 0–15，64 条链均已完成，并在分析时逐链核验完整终代、写出终代的 attempt 和 audit exit=0。数据位于上述根目录的 `production/`。提交记录、固定计划、预检和 benchmark 审计见 `receipts/`；运行计划 `campaign.json` SHA-256 为 `2c03634253a710a407c53550d064c68793f8e097676e5379ca06d4ec359d99c4`。两个参数点的探索性分析见 [REPORT.md](REPORT.md)。


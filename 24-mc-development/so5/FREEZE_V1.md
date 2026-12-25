# v1 冻结记录

- 冻结分支：`freeze/v1-20261208`
- 冻结提交：`583dad8aecb17c1e9b36aa743ac7f318fefff663`
- 附注标签：`v1-frozen-20261208`
- 附注标签对象：`5abdee88b816dbebaa4e2b5ad9d6ac2df794c449`
- 旧 `main`：`8b83825c3d4d8a2f815c3c64a94bea4791ef2f42`
- 工作分支：`v2/redesign`

`FROZEN_V1_MANIFEST.json` 给出提交中所有文件的 Git blob SHA-256 和当前磁盘 SHA-256。Git 的换行规范化使部分 blob 与现有工作区字节不同；这并不表示两者字节一致。冻结目录中被忽略的文件（例如已有二进制和字节码）也列有磁盘哈希，但未纳入冻结提交。

原有已跟踪结果保留，另收录 `results/tcc_reference/`、`results/n5_12_ed_benchmark/`、campaign 计划和部分 smoke 验证元数据。其他未跟踪的大型运行结果、检查点、依赖和临时缓存不纳入 Git；它们保留在磁盘上，并通过 `.git/info/exclude` 排除。exclude 是仓库本地配置，不包含在提交中；标签也可被强制移动，需核对上面的两个对象 ID 和清单。

冻结原因：N=12 单态估计未通过同 g ED；固定早索引拟合造成物理时间窗口变化；后代间隔 GLS 模型不相容且条件误差不能覆盖模型误差；有限投影、Trotter、相关误差与底台尚未充分控制。v2 应使用独立代码和 fail-closed 诊断，不能以冻结本身视为验证。

交付前补充 smoke 计划与验证元数据时，本地标签由早期对象 `292d1a00cc529e7cf1e5dc99c35aaf156a360f07`（指向 `813379f6bda21b61473245bc3caf1569a522e1db`）更新为上列最终对象；无远程推送。

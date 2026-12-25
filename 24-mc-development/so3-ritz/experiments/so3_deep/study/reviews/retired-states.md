# 完整状态的保留例外及删后复核

2026-12-14 依用户清理检查点、只保留核心小文件的要求，在专用工作树及其专用集群目录内，对已结束的确定性试验作以下例外处理。本记录取代先前要求永久保留这五组全向量的安排，包括 [extension](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/extension/plan.md) 的旧安排。采样数据、原始 MC、活动作业、生产目录、代码、密钥和旧失败记录均不在删除范围内。

| 步骤 | 对象 | 本机分配字节 | 集群分配字节 |
| --- | --- | ---: | ---: |
| 1 | 集群已拆包的冗余传输归档 199 件 | 0 | 1,745,293,312 |
| 2 | 五个本机 sealed.tar 和 14 个集群 sealed.bin | 1,668,329,472 | 1,668,202,496 |

按分配块合计 5,081,825,280 字节。共享盘实际可用空间还受并发写入影响。第一步删除前有本机同哈希副本及 2,495 个一致成员，删后也复查了成员。第二步生效后，第一步回执中的恢复说明**不再适用于这五个大归档**。自动审批拒绝了非检查点的 PDF 验证环境清理，未改动该环境。

## 影响与保留范围

仅涉及 `control/cm1,cl1`、`filtered/fm1,fl1`、`extension/fx2` 的 7 个试探和 7 个参考计算。删除前检查冻结链、任务、审核记录和原件哈希。独立审查指出仅有清单不足以证明压缩包可用，不能丢失系数小数组。实际执行前以[独立校验程序](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/verify_compact.py)检查压缩包本身，另将基底坐标中的小数组单独取出并按预期集合逐项检查。第一次提取 31136 因旧 control 将双方均设为 reference 而退出，未删除任何文件。后续按各阶段约定核对角色、任务、入口、文件集与结果哈希，31137、31138、31139、31141、31142 完成。

- 核心清单 (`core1.json`)对应本机 `scratch/so3_deep/core1/state-summaries.zip` 的 86 个成员，含独立索引、14 组原始结果及运行信息和 57 个原始回执成员。保留原始状态的哈希、长度和数组清单。
- 坐标清单 (`coordinates1.json`)对应同目录 `projected-coordinates.zip` 中 420 个 frame 和 Ritz 小数组。每个文件的原始字节及长度均经核验。
- 两地核心副本 (`retained1.json`)各 14 个文件，共 7,140,947 字节，含审查输出、结果表、报告和凭据。压缩包按私有数据管理。集群目录权限 700，文件 600。实际存放路径以镜像凭据为准。
- 不保留 42 个大数组，包括 basis、参考 modes、试探 S、J、T 的完整向量。需要逐分量重验或再次作用哈密顿量时，须按冻结条件另起标识重算。未证明可逐位再生。原始哈希没有恢复数据的能力。依赖这五组密文的旧 live、offline、顺序复算及重新导出流程不能从原路径再执行。已完成的核验记录按当时有效的证据保留。
- 删除后独立再核验核心、坐标、两地镜像、完整回执及最终 25 个报告归档成员。下列命令均通过。最后一项复核的是归档数据与衍生报告，不能替代原始向量复算。

```powershell
python -I -B -S experiments/so3_deep/study/compact_states.py verify
python -I -B -S experiments/so3_deep/study/compact_coordinates.py verify
python -I -B -S experiments/so3_deep/study/verify_compact.py
python -I -B -S experiments/so3_deep/study/copy_core.py verify
python -I -B -S experiments/so3_deep/study/verify_final.py final1
```

## 本机删除凭据

位于专用工作树 `scratch/so3_storage_cleanup_20261214/`。只固化 SHA-256，避免在仓库中传播私有路径清单。

| 文件 | SHA-256 |
| --- | --- |
| cluster.manifest.jsonl | 359ac9b23c700b04ae1e0652200f954f0279729041e3dbb6e3128b2ed8502bea |
| cluster.receipt.json | ee9ea9d106ddb6ff416f26d06b071854a14af59ace0f4b733cd5fa0111d3d63c |
| deterministic-stage2.manifest.json | 8a417fee801a1de077c696b5ded9ee138ae9dc925a16c2a03e2043aa95dbd322 |
| deterministic-stage2.receipt.json | c328ef2ae824d2b84a2ac54aa7b0690b2b7cba9b4b46310818eaf99f484e9192 |

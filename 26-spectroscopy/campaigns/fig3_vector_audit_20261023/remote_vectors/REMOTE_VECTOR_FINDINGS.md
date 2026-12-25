# ResearchCluster 逐点向量库存

检查覆盖原 58 个保存调谐点（N5–12），每点的当前路径、文件存在性、字节数、g、基底收据及验证级别见 `REMOTE_VECTOR_POINT_INVENTORY.csv/.json`。检查时间、远端主机和原始 stat/元数据见 `REMOTE_VECTOR_RAW_INVENTORY.json`。没有提交作业、生成本征态、施加 Hamiltonian 或计算矩阵元。

| 本分支远端分类 | 点数 | 后续动作 |
|---|---:|---|
| N5–8 的最终调优点，两态同一完整窗口，已安全读取 | 4 | 验证序参量算符/基底加载后收缩；无需补本征态 |
| N12 的最终调优点，两态完整窗口及分片基底实际存在 | 1 | 做安全验证/抽列 pilot；未加载 4.15 GB 窗口，不能直接称收缩已认证 |
| N5–8 的其他点，只有选中 ground 向量 | 33 | 验证同一基底后只补 phi |
| N9/N10 ground 向量存在，但原基底路径无载荷 | 8 | 先找回或证明匹配基底；缺 phi，不能仅因基底未解决就认定 ground 必须重算 |
| N11 的历史 g 扫描只保存摘要，未找到两态载荷 | 4 | 合并本机库存后判断补两态；历史目录的 index 不是向量 |
| N12 非最终点，选中 ground 的 raw 文件已经不存在 | 8 | 合并本机库存后判断补两态；元数据和 SHA 不能替代 raw 向量 |

这是**远端**分类，必须与本机分支合并。已知本机另外有 N6/N8 在 g=0.9 的独立 TCC 基准物理向量来源；它们不属于本报告发现的旧 Zhou g=0.9437 窗口，不得混淆。

## 实际读取与验证级别

- N5–9 调参 ground 的 48 份修订缓存（43 个不同点）用 Julia 标准库 `Serialization` 有界读取。均为 `Vector{Float64}`，g、C2、选中 index、向量长度、范数和向量字节 SHA 已记录；最大范数误差为 `1.12e-15`。没有施加 H 或复算 C2。
- 调参 `tune_state` 只保存被选中 ground/current/stress 的一个向量；返回的全部 energy/C2 数组不代表保存了其他态。原 tune payload 不嵌入 basis SHA，故非最终点仍需验证其与 run basis 的绑定。
- N5–8 最终完整 L0 窗口已安全读取，物理矩阵形状分别为 `36×36,123×80,586×120,3298×160`。ground/phi 均取同一窗口前两列；这两列 SHA 与 eig 载荷中原始列 SHA 一致。eig 的 basis SHA 与该 run 基底收据一致。没有把旧调参 ground 与新窗口 phi 拼接。
- N5–8 的 phi 还通过冻结 `parity.csv` 的 window/block/index、能量、C2、L 对应到 P=-1；冻结 parity 文件 SHA 与 `SOURCES.tsv` 相同。这里只复用已有 PH 收据，没有新算 PH。

## N12 最终点的存活来源

g=`1.0092383457693275`，Tcc v0.2.7，commit `232da369f399e6ec09574dc5f1a67df1e6352a6a`。

完整 L0 两态载荷：

`/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12/blocks/s0_s0_L0/eig.ckpt/payload.jls`

当前字节数 `4,149,755,648`。保存逻辑与谱表指示物理矩阵形状 `10,806,640×48`，最低 singlet/lowest vector 对应前两列。由于没有加载大载荷，shape 与内嵌 basis SHA 的一致性仍待验证。谱表 X=-1 不能单独代替 PH=-1。

同 run 的基底实际存在：

- `segment_split/bases/payload.jls`：`14,219,936` B。
- `segment_split/space_0/payload.jls`：`13,656,689,720` B。
- space_1/2 也存在，但 L0 两个 s0 段收缩不应无理由全部加载。

与这些相反，旧 Zhou N12 `k24_pair00` 的 eig 目录当前只有 index 和摘要，不应作为两态来源；9 个调谐 g 的所有 `vector.f64` 也均缺失。后者的 `payload.jls` 只是元数据。

## 索引、清理和归档核对

微小 N11/N12 index 已用 Julia 标准库读取，仅含 meta、energy、dim、vector_shape、vector_type 等字段，没有物理 V 或外部 V 路径。其生产代码 `checked_eig_index` 明确要求独立 `payload.jls`；这些不是将 V 外移的替代格式。

`REMOTE_VECTOR_SUPPLEMENT.json` 保存与相关路径匹配的清理记录，包括 `cleanup_20261014/outside_deleted.tsv` 和 `z1112_deleted.tsv`。对已知 xfer 目录内 8 个不大于 3 MB 的 tgz 仅列成员元数据，未找到 `.jls/.f64` 向量成员，未展开大归档。替代源搜索仅限已记录的 Tcc results 与 Zhou checkpoint/input glob；没有声称穷尽所有备份。

额外发现 N6 与 N8 的 g=0.9437 小完整窗口和基底，已读取验证、列在 `FINAL_WINDOW_VALIDATION.json`；它们不在本次 58 点清单内，可作为额外固定 g 的数据。其旧包指纹与 Tcc 新 run 不同，必须整套复用匹配基底，不能跨来源拼列。

## 边界

`ready_for_operator_validation` 表示已有真实同源向量足以进入验证步骤，不表示已认证 m 的算符规范化或已完成收缩。N6 宽扫原 283 点的 A/B/C2 矩阵是另一类低成本重建来源，不等同于保存了每个点的物理向量。

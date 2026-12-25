# 独立审查：58 点向量库存与补算资源

本审查仅读取本机已有文本、CSV、TOML、JSON 与小型源码，进行元数据和存储量算术检查；没有提交任务、生成本征态、读取大型向量或重新访问集群。审查脚本 `verify_metadata.py` 只写本目录的 `metadata_checks.json`。

当前结论：最终有条件验收通过。已核查的库存原始证据与资源模型没有发现实质数值错误。远端与本地最终 58 点库存、主线程 POINT_ACTIONS/BATCH_PLAN 的数值和路径汇总已独立核验通过；本地升级行来源说明字段问题已修复并复核关闭。不能把 58 个点动作或 8 个 N 组称为 58/8 个已确定求解作业。

## 已独立核验

- 点域恰为 58 个互异 point_id，N5–12 数量依次为 11、11、9、6、6、2、4、9。每点 g 的文本、浮点 hex 和二进制位完全一致；原始远端库存恰好覆盖同一组 `(N,g)`。
- 小型 ground 反序列化补充收据有 48 条文件记录，覆盖 **43 个独立 `(N,g)` 点**，全为 N5–9。原始向量 SHA 有 45 个不同值；因此“43 个点的基态已验证存在”比“43 个独立 payload”更精确。所有收据 norm 与 1 的最大偏差 1.11e−15。H/C2 残差来自原 payload 字段，本审查没有重新做 matvec 验证。
- g=.885、.895、.900、.905 均在 N5–9 五个尺寸严格以同一浮点值存在，合计 20 点，每点都对应已反序列化 ground 记录。共同 g 是真实保存点覆盖，不是从各 N 最终 tuned g 拼成的序列。
- N12 有 9 个点、12 个 solver/revision 缓存记录，所有明确记录的 `vector.f64` 当前 stat 都是缺失。约 1.4 KB 的 `payload.jls`、能量和 index 不构成向量存在证据。
- N12 替代 Tcc 最终 L0 payload 在两个目录各记录 4,149,755,648 bytes；stat 证明这些路径有大文件，但不能单独证明完整列、g、基底、内容 SHA、可加载性或 ground/phi 身份，两个目录也不自动构成独立物理副本。
- 本地 N6/N8、g=.9 的小型验证收据包含 full vectors、列号、列 SHA、basis SHA、norm、ground–phi 正交性和先前身份核对；两态在相同本地 payload 内，不能把其中的 phi 单独与远端不同 producer 的 ground 直接拼接。
- 资源证据的 14 个小型来源/公式源码 SHA 与当前文件一致。32 条资源行的 D=D+ +D−、Float64 向量字节数、m18 Krylov 量级和 GiB 换算均通过。N5–10 选择阶段时间和两交换分量求解时间均从所列原始行重新求和一致。
- DRAFT_TASK_MANIFEST 的 58 个点与 POINT_SCOPE 一一对应，均不要求补 J/stress；当前仍使用 `JOIN_VECTOR_AUDIT_BEFORE_FINALIZE`，没有伪装成可直接执行清单。

## 物理及资源模型

源码支持在已读 Tcc 的相同 A/B convention 下 `Q2=NeA−NeB`、`m2_operator=Q2/N`，以及 `gamma2_terms(N,0)=m2_operator/sqrt(4π)`。`CompSpace` sector 范围与粒子数标签可用于对角收缩；这一证明仍须绑定到实际 producer 和排序 metadata，并用已有低 N 算符做回归。

`||m_i|0>||²` 只需要 ground；`|<phi_i|m_i|0>|` 需要 ground 与 phi。两者均不需要为了能量定标另算 current/stress。总 SO(5) 二阶矩采用五倍单分量值，必须保留 singlet、分量归一化/各向同性的验证条件。X± 约化列需正确展开或使用明确的跨 X 算符；交换对称 X 与 PH/P 不能混同。

4 CPU / 8 GiB / 30 min 是选定列和精确排序/交换映射 metadata 已导出时的试运行请求，尚无收缩 benchmark；它不覆盖任意 monolithic payload 反序列化。N12 96 CPU / 192 GiB / 6 h 是最多九个旧 g 的有条件 pilot/批次包络，不是一次六小时完成的保证；无法限制 split-s0 加载时，256 GiB 回退有明确复制风险依据。从零重建缺失基底的成本未测，应另做 basis pilot。

## 需要最终表严格保持的边界

1. **P1：区分缺向量与缺 metadata/basis。** N9/N10 ground 路径存在而 canonical basis 缺失时，应先标“向量在，排序/基底待恢复验证”，不能直接升级为重求 ground。可恢复精确 sector metadata 时，对角路线本身不需要重建密集基底。
2. **P1：index/能量不可抵充向量。** N12 原始 raw vectors 全缺，最终替代大文件仅可先列候选来源。未验证 final Tcc 的列/耦合/producer 前不能列为 A-ready，也不能把它推广到其它八个 g。
3. **P1：不混 g、基底和 producer。** 本地 `.9` 两态可整套使用；Fock `confs` basis 与 Tcc `CompSpace` 不能逐元素混合。ULP 级 alias 应保留源 g 与对应差值，作为独立自洽来源使用；不能默改 g，也无需仅因 1–数 ULP 文本差异强制重复昂贵求解。
4. **P2：共同 g 的 20 点是优先输入覆盖，不等于 20 点已可立即收缩。** N9 的 basis/order 恢复仍是先决条件。对每 N 批处理也需按 producer/basis fingerprint 拆分加载组。
5. **P2：任务数必须区分点动作、状态求解数与 Slurm allocation 数。** 资源草案 8 个 N 组不自动等于最终 8 个作业；多个类别可在同一 allocation 内顺序处理，但不同来源组不能省略验证。A/A2 类不应计入新增本征求解。

以上为验收条件；当前资源报告已明确保留这些条件。

## 最终库存合并复核

对 `REMOTE_VECTOR_POINT_INVENTORY.csv` 与 `local_58_point_status.csv`，按 `(N,g)` 在 1e−13 容差内唯一匹配 POINT_SCOPE；实际所有 58 个表值均与 POINT_SCOPE 的 Float64 完全相等，无需容差修正。远端分类是 4 个小窗两态已验、33 个 ground 在而 phi 缺、8 个 ground 在而 basis 未决且 phi 缺、4 个 N11 两态缺、8 个非末点 N12 两态缺、1 个 N12 末点大窗待验。

本地仅有 N6/g=.9 和 N8/g=.9 两点满足 exact-g、同 payload 两列、已加载、列身份及 basis SHA 核对，故从 33 点中升级两点。N5/6/7 Fock 末点 alias 保留在替代来源附录，不重复计数、不与 Tcc basis 拼接。

| 合并后的动作类别 | 点数 |
|---|---:|
| 两态可复用，仍需算符/ordering验证后收缩 | 6 |
| ground 在，验证后只补 phi | 31 |
| ground 在，先恢复/验证 basis，再补 phi | 8 |
| 在已审计来源中两态缺失，需补两态 | 12 |
| N12 末点替代大窗存在，先加载/身份验收 | 1 |
| 总计 | 58 |

四个远端 small-final ready 点的 PH receipt 文件 SHA 均独立复核通过，PH residual 均小于1e−10；same-window 与 basis-binding 字段均为真。这里的 ready 只表示无需重新求态即可进入算符验证流程，不表示裸矩阵元已经算好。N12 大窗点仍不升级为 ready。

以上类别恰对应 **51 个有缺态动作的点**（31+8+12），如所有恢复和同源验证通过，则需补 39 个 phi 单态及12组 ground+phi，共63个目标态；这不是63个Slurm作业，也不包括大窗预检失败后的条件增量。主线程可据基底/producer分组规划批次。

## 最终提交计划汇总核验

已检查 `POINT_ACTIONS.csv`、`READY_PAIRS.csv`、`MISSING_STATE_ACTIONS.csv`、`BATCH_PLAN.csv`、`SUBMISSION_PLAN.json`、`INTEGRATION_QA.json` 和集成脚本。

- 58 个 point_id、N、精确 g 和分类全部等于独立合并；每行 ground/phi/basis 三个路径均整体来自该行选择的同一库存来源，没有把本地 phi 拼到远端 ground/basis。
- ready 子集6行、缺态动作子集51行均恰好筛选正确；目标 ground=12、phi=51，总63个条件目标态。
- 优先共同 g 表为20点，其中18点缺phi；所有ground均有实际payload记录，N9仍明确需要basis恢复。
- 8条 N 资源行逐项与资源证据请求一致，分组点无遗漏或重复；JSON 明确 `not_a_Slurm_job_count=true`、`submit=false`。
- N12最终大窗点只列预检，不默认重求；其余8点明确进入两态缺失类别。
- `SUBMISSION_REQUIREMENTS.md` 正确要求输出裸 Q、Aphi=|Q|/N、完整向量范数给出的m²、算符/排序/PH验证、实际g和持久化向量；快速对角路线保留metadata/映射先决条件。无新增J/stress或调g要求。

**P2来源字段修复请求：** 两个本地升级的N6/N8、g=.9行虽已正确切换全部路径与validation_level，但最初 `source_version` 仍继承远端 `0.1.14`，`notes` 仍描述“单个selected cache，无嵌入basis SHA”。这不是跨基底数值拼接，但会误导后续按producer分组。应将这些字段改为本地producer/来源（未确证版本则明确待核），并把原说明移入独立的 `remote_source_version`/`remote_notes`。该修复不改变点数、资源或科学任务。

**P2已关闭：** 重新检查集成结果，两行的selected `source_version` 已改为诚实的本地native producer引用，详细版本未在合并字段中伪造；notes使用本地验证说明。原远端0.1.14及其说明保留在显式 `remote_source_version`、`remote_notes`。重新核对8组汇总仍为58点、12个ground、51个phi、合计63个条件目标态。没有剩余阻止本轮“库存检查与待提交计划”交付的问题；算符回归、基底恢复、大窗加载验收及实际求解均仍属于未来任务，未被当作本轮已完成结果。

# SO(5) DQCP：DMRG 方法与 ED 对照

> block2 双非阿贝尔实现已有 N8 九目标、N10 六个终态及十通道 OPE 的实算成果。N10 仍有三个目标未完成；N12 仅 vacuum/stress 终态，其精度和内存问题尚未解决。

## 方法、版本与计算合同

研究的是同一个四味、半填充 DQCP 模型，H=Hden−gHpair；不是独立新模型。v0.0.x 为 ITensor 尝试，v0.1.0 转 block2，v0.2.0 使用 SU(2)A×SU(2)B 两个非阿贝尔量子数，并保留 Lz 阿贝尔量子数，`scheme=su2xsu2`。每进程计算一个目标，OPE 流程测 24 个矩阵元、形成 10 个命名通道。

当前实现/结果提交 e12b7f2；分支 tip 19032b8 为后续文档提交。原始 JSON 在工作树 results_cluster（原路径 `results`），根目录源码副本不含该结果树。[当晚较新交接](../../../../23-dmrg-development/main/v0.2.0/docs/HANDOFF_20261023_zh.md)已经覆盖早期“没有 git 分支、仍在运行”的总表文字；本轮未实时查询队列。

## 各尺寸完成度

| N | runner 记录完成的目标 | 未完成或中间档 |
|---|---|---|
| 8，M=3000 | vacuum、S、phi00、T00、stress00、V、T14、current、stress，共九目标 | 此组无缺终态 |
| 10，M=6000 | vacuum、S、phi00、T00、stress00、stress，共六目标 | V、T14、current 仅 M4000 中间档，缺 computed/final_mps |
| 12，M=6000 | vacuum、stress | S/phi00 等仅中间档；其余 OOM/未完成；没有完整 N12 OPE |

computed 与 final_mps_dir 说明 runner 完成，仍不能证明 M→∞ 收敛。本地结果快照不包含 MPS；继续求解须确认远端 MPS、算符和配置。

N12 vacuum 比 ED 高约 0.0012493，stress 高约 0.0065688；L² 分别约 0.00413 和 6.02428。两态都仍有有限 M 误差，S 的 M4500 能量及 E_extrap 不能称最终接受谱。

## N10 十通道 OPE 对照

N10、g=.9437，五个 OPE 外态均 M6000。下表为原始 ope.json（原路径 `ope.json`），保留不同插入路线的有限 N 区别。

| 通道 | DMRG | Tcc reference | 差值 |
|---|---|---|---|
| φφS，Γ² | 0.191206535 | 0.191191004 | +0.000015531 |
| φφT14，Γ² | 1.186198718 | 1.186177087 | +0.000021631 |
| TTT trace | 2.644350451 | 2.644255188 | +0.000095262 |
| TTT isometric | 3.072457577 | 3.072346892 | +0.000110685 |
| STT，tensor insertion | 0.777638197 | 0.777605463 | +0.000032734 |
| φφS，O_S | 0.295115014 | 0.294849004 | +0.000266010 |
| SSS | 0.248731344 | 0.247738657 | +0.000992687 |
| STT，singlet insertion | 0.792397718 | 0.791736379 | +0.000661339 |
| stress_S_stress | −0.842167729 | −0.843687357 | +0.001519628 |
| φφstress，canonical | 0.253759584 | 0.253785748 | −0.000026164 |

N8 同类 OPE 的 Γ²/Q_G 最大绝对差约 1.46×10⁻⁶，O_S 最大约 6.39×10⁻⁵。N10 最大差来自 stress_S_stress，约 1.52×10⁻³。O_S 涉及大数消减，对精度较敏感；φφS 的 Γ² 与 O_S 两条路线本来就有有限 N 差异，不应强行合成一值。

## 可复用成果与继续研究

已沉淀模型导出、AB 算符耦合、逐目标 runner、OPE 工具、ED reference 与 difference 字段。已有交接记录部分目标相对 v0.1.0 提速，但不是大 N 全流程性能胜出证明。

低内存选项 dav_max_size=16、lowmem_noise、reinject_rand_dim 已写入代码，集群配置是否同步及大 N 效果尚待验收。建议先补 N10 未完成目标，并在 N12 对 OPE 所需五态做低内存 pilot；逐 M 保存能量、C₂/L²、正交性、截断误差和观测量收敛，再决定更大 N。ED/DMRG 的成本交叉点仍是估计。

返回总览（原路径 `index.html`） · 本方法详尽 AI 文档（原路径 `models/dqcp_dmrg/AI_HANDOFF.md`） · ED 主线（原路径 `models/so5_dqcp/report.html`）

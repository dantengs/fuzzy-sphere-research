# 本机58调参点的物理态向量库存

本分支只读核查本机，没有提交作业、构造新本征态或改写缓存。58行整合入口为 `local_58_point_status.csv`。本机没有复制不等于集群已经丢失，远端是否真实存在由另一分支逐文件核查。

## 可以直接复用的两个精确 g 点

| N | g | 物理向量数组 | ground / φ列（1起算） | 当前核验 |
|---|---:|---:|---:|---|
| 6 | 0.9 | 123×24 Float64 | 1 / 2 | 实际加载、列SHA、范数、基底SHA、既有C2/PH身份一致 |
| 8 | 0.9 | 3298×24 Float64 | 1 / 2 | 实际加载、列SHA、范数、基底SHA、既有C2/PH身份一致 |

来源是独立的 TCC 精确对角化对照 `dqcp_dmrg/v0.0.1/results/N{6,8}_tcc_ed/native/`，不是其他 g=0.9437 的 Zhou 历史包。两个 `eig.ckpt/payload.jls` 分别为26,892和636,492字节；包含真实 `vectors` 字段。ground=(C2=0,L0)，φ=(C2=2,L0,P−)。对应实际 `segment_spaces.ckpt/payload.jls` 都在，当前 SHA 与 eig 内 basis_sha 及既有物理宇称审计一致。

本轮用 Julia 1.11.7、Base Serialization/SHA 有界读取，重新计算两列SHA和范数，与先前对原保存列做的 C2/PH 核查逐列一致；两态内积均约10^-16。物理向量已证实可加载。自定义 segment 基底文件本轮只验证当前字节/SHA与既有加载审计一致，没有重新加载 FuzzifiED 基底对象。后续应在该相同保存基底构造 m_i 并收缩；本轮未执行该收缩。X交换符号与PH宇称分列，不能互相替代。

## 最终定标点的三个独立物理态别名

T4 算符工作目录的 `local_results/N5,N6,N7/states.jls` 实际保存 V、energies、names 和有序占据位串 confs，都是 Base 数组。它们是完整占据基底中的物理态，**不是 KK 系数**。保存大小为116,392、1,108,840、11,418,664字节；V 分别为2420×5、23096×5、237884×5。ground 列1、φ列3，名称明确为 vacuum、phi。

| N | 请求末点 g | 实际保存 g | 差值/请求g的ulp |
|---|---:|---:|---:|
| 5 | 0.8642902899515241 | 0.864290289951524 | −1 |
| 6 | 0.8614354464649371 | 0.861435446464937 | −1 |
| 7 | 0.8715829719358338 | 0.871582971935834 | +2 |

本轮已实际反序列化三包，验证有序 confs、两态范数、列名称、PH 纯度，并保存列/基底SHA。既有 `stage1_audit.toml` 锁定的 `stage1_report.toml` 当前 SHA 一致，先前C2/L2/H/SO4残差证据仍可追溯。当前PH复核采用已有占据位串映射，不做新对角化。

它们有真实的近g物理态和自包含基底，可在自己的 Fock 基底中进行后续测量；不能把 V 与 TCC CompSpace 系数或矩阵混合。由于实际 g 与正式末点差1–2ulp，本表没有冒称 bit-identical 参数。这个差异本身也不构成重求本征态的理由：可按已有~10^-11态残差与请求精度接受，或用 `|δg| ||H_pair v||` 的请求 g 残差界补证。该精度接受/残差界尚未在本分支数值认证，故与严格精确 g 两点分级列出。

已有 stage1 审查曾即时计算 Gamma 电荷矩阵的 φ-vacuum 元素，用作 vvt 比值的归一化；保存报告只留 vvt 比值，没有保留独立的绝对振幅数值。V/confs 在包内可重新做自洽的廉价收缩。

## 七个最终生产点的窗口映射

`final_g_production_state_mapping_N5_11.csv` 从正式冻结导出元数据给出各 N 的 g、block、列、能量、C2、PH、X、物理维数、窗口列数、预期原始eig SHA、basis SHA及原始远端路径。

N5–11 的目标都在 `s0_s0_L0`：ground 列1、最低 φ 列2。物理维数依次为36、123、586、3298、21928、160916、1280172；保存窗口列数依次为36、80、120、160、240、120、96。这里的完整物理数组大小是 D×m，不能把 m×m 的 KK 投影变换误认为它。

本机的 portable `kk_export`、`ope_export`、Stage B 二进制导出只保存矩阵元/Gram/投影坐标和身份元数据，不包含这七个原生产物理 V。N5–10 导出记录有 canonical eig SHA；N11 的 `eig_ckpt_sha` 是 null，边元数据另有曾用 source_sha。边 SHA 不证明当前原eig文件仍在，须由远端实际库存决定。此前已有七个 Z_phi 是矩阵元归一化记录，也不是态向量。

## 调参缓存为什么不能提供 φ

TCC `tuning.jl`：

- 第14–16行 TUNE_TARGETS 仅 ground/current/stress，φ不在目标列表。
- 第102–116行临时求一窗 E,V 并按 C2 选目标，只返回 `vector=W[:,chosen]`；`energies` 与 `c2_values` 数组虽保留，多余列向量不保留。
- 第139–149行将这个单目标对象写入 `tune/points/<Float64 bits>/<revision>/<target>.ckpt`。
- ground 对角块可使用 exchange-even 的 X+ 子空间；即使能量数组偶然包含别的C2，也不能推出 P− 的 φ列存在。

Zhou `sector_worker.jl` 也是只保存一个所选目标向量：第10行 TARGETS 不含φ，第37–45行将所选向量另存 `vector.f64`，payload只含身份/统计/向量SHA。N12 receipt的原始 ground路径已单列 `N12_remote_selected_ground_origin.json`；本机没有复制该 raw vector。

TCC 生产 `runner.jl` 第327行保留各列的能量排序，第340–352行加载/保存 `eig.ckpt` 中的真实 `vectors` 并绑定基底SHA。该契约与调参单目标缓存不同。导出脚本 `cluster/export_kk.jl` 第65–70行只输出result行和checkpoint SHA，第86–92行输出边矩阵元及窗口身份；它没有导出物理本征矢。

## N6宽扫矩阵与其他本地候选

本机 `N6_wide_tuning_20261023/export` 有完整123维 L0块的 A/B/C2，以及其他anchor块。12个小矩阵文件的长度与SHA均已实际核验。它们允许在授权后廉价重建所需g本征态，但矩阵导出本身没有保存新 V、匹配有序基底或 m_i 算符。本轮没有进行该对角化，不能把“容易补算”记作“已经有向量”。独立 g=0.9 的保存基底不能未经桥接就套入这些矩阵的坐标。

其他候选已区分：N6 g=0.95 的 spectrum smoke不在58点；phase_memory 的 psi 是确定性 Hψ/C2ψ基准输入，不是经认证本征态；早期 `runs/n6*/vector.jls` 属于O(5)模型，不能用于本任务DQCP；旧SO5研究 g=-0.8904 的约定/参数也不能直接套用。T4 stage1b/c路线明确不包含phi，且N8/9本机只留报告/窗口矩阵，没有复制 states.jls。

## 覆盖与限制

六个工作根的3591项候选二进制已做存在/长度库存，24个相关证据/导出归档已检查成员目录，未发现其中藏有原生产 eig/basis/selected-vector文件；未解压归档。少量不可读负测试/临时目录见 `inventory_errors.txt`，未据此声称全磁盘严格穷尽。其他与本模型无关的归档不在本次成员检查范围。

58点中，2点精确g本地ready、3点末点有已加载物理近g别名、其余53点在本地读取范围未复制匹配物理态。所有“未复制”只描述本机，不推出需要新求解。最终应与集群逐文件库存合并后再决定直接收缩、补φ、补ground或补两态。

细节：`small_vectors_load_validation.toml`、`fock_aliases_load_validation.toml` 是本轮实际加载检查；`read_source_hashes.json` 锁定本轮实际读取的小源文件；`candidate_binary_inventory.csv` 只stat大型候选，不对GB级文件做反序列化。

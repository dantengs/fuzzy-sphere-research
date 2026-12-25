# Fig3b/c 最小增量任务与资源建议

2026-10-23。只读取本机小型历史计时与源码，并做整数维数/存储计数；没有提交 Slurm、构建物理基底、生成新本征态或修改历史输入。逐点实际向量可用性由主审计表决定，本报告不能代替向量审计。

## 物理任务

固定旧有 N、g，令 Q_i=Σ c†Γ_i c，m_i=Q_i/N。

- Fig3b：A_phi=|<phi_i|m_i|0>|；需要同 g、同基底规范的 ground 与 phi。
- 单分量二阶矩：m2_component=||m_i|0>||²，只需 ground，不需要 phi，也不需要用有限激发谱补全恒等式。
- SO(5) 总二阶矩：m2_SO5sum=Σ_i||m_i|0>||²。只有 ground 是经验证的 SO(5) singlet、Γ_i 归一化一致且分量各向同性通过检查，才可用 5*m2_component。输出同时保留单分量与总和，避免把二者混在同一图中。
- Fig3c 是同一个 bare g 的多 N m² 有限尺寸标度。随 N 各自调优的 g*(N) 序列不能替代它；这里也不是能量 Δ 的有限尺寸拟合。

A 类：两态可用则直接收缩；A2 类：只有 ground 也立即算 m²。B 类：复用 ground，只补最低 phi=(C2=2,L=0,P−)；常见实现 phi 在 X−，X 是交换对称性，不等于物理 PH/P。C 类：只补 ground=(C2=0,L=0) 与 phi 两态。即使另有 ground 缺失而 phi 可用，也只补 ground。所有类别都不需要 J、stress、完整激发谱、KK 或重新调 g。只输出 raw m，因此不需要为了 alpha=2/(EJ−E0) 补求 current。

数值上不应把“只求 phi”理解为原始 H 的 nev=1：X− 内也可能有别的表示。可用已验证的 C2 投影/惩罚或很小自适应能窗，先 k=8，再按身份不足升到 12/24；只有必要时扩大。ground 同理。验收 H 残差、C2 期望/残差、态范数、X 与物理 P；能量列表中出现 phi 不能代替保存向量及列映射。

## A 类可用粒子数对角收缩，大幅减少内存

已检查的 Tcc 源码 `review/tcc_v0115_resume_20261012/code/Tcc_v0.0.1/src/edges.jl:12` 定义 gamma2_terms(N,rank) 为 A 段密度减 B 段密度，密度设置 R²=N。`FuzzifiED/src/models/sphere_obs.jl:252` 明确 `GetIntegral(obs)=obs.get_comp(0,0)*R²*sqrt(4π)`。因此 rank0 时：

    Q_2 = N_A − N_B
    m_2 = (N_A − N_B)/N
    gamma2_terms(N,0) = m_2/sqrt(4π)

在同一 A/B convention 下，Γ² 是 diag(+1,+1,−1,−1)。这条代数恒等式不需要 CFT 的 Z_phi，不应再除现有 OPE 的归一化常数。

`comp_space.jl` 的 `CompSpace.idsec[p,isec]` 指向 `sgsp[p].sec[:,idsec]`，`seg_space.jl` 与 `model.jl:8` 给出 `sec[1]` 为粒子数。`BuildCompSpace` 按 composite sector 排序，每 sector 的 `ptr_st[isec][1]:ptr_st[isec][end]-1` 是连续范围。因此：

    for sector:
        d = (neA − neB)/N
        image[sector_range] = d * ground[sector_range]
    Aphi = abs(dot(phi,image))
    m2_component = dot(image,image)

可直接按 sector 流式累计，连完整 image 都不必保存。只需导出 sector 起止/粒子数、向量排序身份和所需两列，运行时不用密集 SegSpace.sts、H、C2 或 CompOperator。若保存的是 X± 约半空间向量，则必须使用该版本精确 exchange 展开/相位映射，或在约化空间明确构造跨 X 的 Q；不能把两个不同长度的约化列直接逐元素相乘。PH 压缩向量亦必须遵守自己的映射。

这已经是源码级证明，仍需对每个 producer 验证相同约定/排序，并用已有低 N rank0 算符做一次相等性回归。还没有运行收缩基准。推荐优先实现该路径；之后 A/A2 每 N 一批可先用 **4 CPU、8 GiB、30 min** 做保守试运行，条件是已导出选定向量与小型 metadata。N12 一条全空间 Float64 向量仅约82.45 MiB；两条加 image 远小于1 GiB。这个请求不是对完整 monolithic checkpoint 反序列化的内存保证：若只能一次加载几 GiB 的全窗口矩阵或携带整个基底的 payload，应先按文件结构预检，使用后面的传统加载回退请求。不能在登录节点为取两列加载 TB 级全窗口。

## L0 的实际历史证据

| N | L0 全维数 | X+ / X− | 两个交换分量本征求解实测秒 | 已选 setup+L0 阶段合计秒 | 累积进程 HWM GiB |
|---|---:|---:|---:|---:|---:|
|5|36|18 / 18|0.0216|0.2942|1.52|
|6|123|71 / 52|0.0802|0.4724|1.72|
|7|586|293 / 293|0.4437|1.2944|1.78|
|8|3298|1716 / 1582|1.0130|2.5418|1.84|
|9|21928|10964 / 10964|5.0289|8.9427|2.99|
|10|160916|80990 / 79926|182.6931|240.7970|6.42|
|11|1280172|640086 / 640086|100.2624|477.7315|22.73|
|12|10806640|5408157 / 5398483|1324.6897|3722.4772|60.63|

N5–9 来自 corrected cov 保存的首个 L0 阶段，64 threads / BLAS16，逐 X 请求18、40、60、80、120。N10 hiscalar3334 为128 threads / BLAS16，X+ k200 而 X− k8，故182.7 s不能当成最小两态求解的实测值。N11 为64 threads / BLAS16、每 X k48；N12为96 threads / BLAS16、每 X k24。N11/N12的生产实现/窗宽/线程不同，不能据此拟合跨 N 的统一性能指数。

N12另有更贴近最小窗口的 Job3083 普通 ground 求解：全 L0 D=10806640，48物理核，k8，active Krylov32，139次 H callback，422.03 s；其中 callback332.21 s。它没有单独测 phi 求解，因此不能声称补 phi 就需要422 s。冻结 N11 Job2946 的全 L0 k40 求解55.02 s也支持 L0 相对便宜，但版本/硬件不同，仅作旁证。

表中所有时数是历史阶段或阶段算术和，**没有测过本次 A 收缩时间**。HWM 是进程累积水位，不是隔离 L0 增量内存，不能把它当严格峰值上界。

## 建议请求：每 N 一批，复用 setup

优先一份 N allocation 顺序处理所有需要的旧 g，basis、g 无关 H_den/H_pair/C2 与 Q metadata 只加载一次；在 g 点之间 set_g!，逐点保存。不同 producer/basis SHA 的点分开加载组，不能为省 setup 混用不同基底的态。下面是覆盖该 N 现有点的宽松**调度包络**，不是测得的运行时间或资源保证；先跑第一个点记时/峰值后再调整。

| N | 传统 A/A2 回退 CPU / GiB / h | B/C（补 phi 或两态）CPU / GiB / h | s0 密集系数 GiB |
|---|---|---|---:|
|5|4 / 8 / 0.5|8 / 8 / 1|0.000004|
|6|4 / 8 / 0.5|8 / 8 / 1|0.000024|
|7|4 / 8 / 0.5|8 / 8 / 1|0.000188|
|8|4 / 8 / 0.5|8 / 8 / 1|0.001509|
|9|8 / 16 / 1|16 / 16 / 2|0.013480|
|10|16 / 32 / 1|32 / 32 / 2|0.125729|
|11|32 / 64 / 2|64 / 64 / 3|1.243054|
|12|48 / 128 / 4|96 / 192 / 6|12.718777|

主推荐的对角 A 路径为4CPU/8GiB/0.5h，表中 A 是尚不能导出 metadata 或必须传统加载时的回退。B/C 不假设求两态的时间就是求一态两倍，也不按 nev 线性压缩历史时数；它们共用保守 allocation，用户不必为每个 g 都重复预留 setup。低 N 的4/8/16核建议是节省空转的调度选择，没有测得核数缩放率。N12六小时包络针对最多九个已有 g，先 pilot 再决定批量；若实际 phi 迭代明显更慢则从已保存点续算，不承诺一次六小时全部完成。

内存模型包含 basis、operators、编译/临时对象及 vector 空间的经验余量，不能只按18条 Krylov vector算内存。N12 m18约半空间 Krylov仅约0.73GiB，而 s0基底12.72GiB；两态/单 image不到0.3GiB。传统默认加载所有 s0/s1/s2 的N12原始基底已有45.95GiB，若还生成 split 副本会显著增大峰值：无法改成匹配的 split-s0-only runner 时建议 **256GiB** 回退；N11类似可用128GiB回退。这是避开加载复制风险的容量预留，不是 Fig3 L0本身必须这么大。

准备分三种：

1. **metadata+选定向量已导出**：对角收缩无需密集基底，读向量与小 metadata 即可。
2. **已有 matching split-s0 或已有原始 segment checkpoint**：仅加载/必要时拆分，setup可跨g复用。N12历史 segment load798s、split1349s、space0load40s、H00 66s、C2 35s；N11相应load116s、split233s、space0load3s、H00 7s、C2 2s。它们是相应生产作业的历史值，新的最小runner不必重复所有阶段。
3. **matching basis真正缺失，必须从零构造**：本次没有隔离实测 cold basis 构造时间/峰值，不能把第二类当作完整从零预算；先做对应N的 bounded basis pilot，再定生产请求。最小物理任务仍只需 s0；不因此增加J/stress或新调优。

I/O同样单列：N12现有完整 L0 k24+24 eig payload3.865GiB，原始全spin基底45.952GiB，splitspace0 12.719GiB。取两列输出远小于整窗；优先在计算节点有界提取并记录源SHA。若远端无有效SHA收据，首次流式校验每文件一次，合并读取与反序列化可少读一遍。NFS吞吐、实际完整窗口结构及hash时间未测，故不提供伪精确I/O秒数。

## 最先产出的共同 g 数据

实际58点receipt中 N5–9 共同存在 **g=0.885、0.895、0.900、0.905**，共20点。先拿这20点已存 ground 做 m²，再拟合同 g 的多N序列，可最便宜地补 Fig3c；不必等 phi 补算完成。g=0.900还覆盖N11，可作为扩展但缺N10/N12；g=0.915覆盖N5、6、7、9；g=0.9437只有N10、11；g=0.9753477137817606只有N11、12。没有覆盖N5–12的单一已存共同g。跨不同producer的数据需先核对物理模型、Γ和归一化一致性，不能仅凭g相同直接合并。

Fig3b先用各N最终生产g的两态已存点做A，再按实际缺项补phi。全范围A(g)曲线可在需要时逐步扩展现有g，当前无需新选g或填完整二维网格。

## 待提交清单的前置缺项

- 逐点向量路径/字节/SHA、stateID到列号、g的精确浮点文本、source code与FuzzifiED版本、basis/order fingerprint。
- full/X-reduced/PH-reduced表示及精确展开映射；ground与phi是否同一原始基底、混合/退简并是否已换列。
- 优先导出精确sector offsets、neA/neB以及选定向量，验证对角m与已有Gamma2 rank0一致。代数公式适用于已读Tcc源码，其他冻结producer逐项核对。
- 若只保存ground，m²先做；A另列phi缺项。若两态均缺，记录只补L0的两态；未决文件先不按缺失重复求解。
- 原始模式归一化：已读Tcc为 m=sqrt(4π)*nGamma2_00；如果另一个producer用R²=1或不同Γ/球谐 convention，重新推导转换，不能直接套用。
- 小N数值回归、H/C2残差门槛、physical P识别、SO5各向同性和m²定义；输出不把m²总和因子5隐藏。
- N11/N12首次点测量setup/eig/diagonal-contract/I/O及峰值；若需要从零basis，单列pilot缺项。

本报告生成时的主审计新发现（以最终主表为准）：N5–10多数旧调优点的ground payload仍在，但N9/10 canonical basis根目录缺失；这不是ground向量缺失，先寻找/恢复匹配basis或从同源导出ordering metadata，再决定是否需要重建。对角路径若能恢复精确metadata，并不需要重建密集基底。N12先前receipt所列rawvector.f64当前均未找到，不能按旧receipt认为ground可复用；若替代payload搜索仍无结果，该批点应走C类。canonical生产L0在N9–12缺失也不能直接升级为“所有替代向量都缺失”。这些库存分支必须合并最终本机/远端审计后才形成提交名单。

`DRAFT_TASK_MANIFEST.json` 保留58点及来源，以 `JOIN_VECTOR_AUDIT_BEFORE_FINALIZE` 标记待主审计合并；没有填造向量路径、没有sbatch脚本。`RESOURCE_ESTIMATES.csv`含每N四种分支32行、全/约半向量量级、m18 Krylov量级、传统/对角路线请求条件。可直接与主审计的类别和verified路径合并，删除不需要求解的动作。

## 可追溯性

`resource_evidence.json`记录本次直接读取的本机文件SHA、每条选取的L0原始计时、整数维数与basis系数计数及对角公式源码SHA。`build_resource_evidence.py`可复跑这些只读证据；它只做整数计数，未生成物理basis。

N11/N12远端历史计时SHA继承于已有 `N13_N14_vst_resource_estimate_20261023/runtime_evidence.json`：N12 stages.tsv SHA `1a4c98beff84ba20c8bbabee47769191581c19a78864adf81d3ecde7f0ed8098`；N11 stages.tsv SHA `fb62afe517aced88942f653bcd05e481f63cff7723524fdda84b318037f78cff`。这些不是本分支重新远端盘点/重hash的文件。旧JSON中个别本机路径出现编码损坏，因此本次可操作路径与SHA以新 evidence 的 `sources` 为准；远端源路径仍保留原记录。

## 2026-10-24实际补算更新（用户另行提交）

40点现已完成；历史资源请求是提交前包络。5363(N10两点)实际约1.1分钟/2GiB；5364(N11四点)约7.6分钟/31GiB、其中新建基底273秒；5365(N12九点)约1小时56分/59GiB、setup1318秒、每点约615秒。实际任务新求两态并测量原生Q/N与Gamma回归，不是纯向量收缩基准。优先共同20点已完成，不按旧DRAFT_TASK_MANIFEST重复提交。来源为fig3_m2_submit_20261023逐Nrun.toml、results.csv及日志。

# 成功 N=10 Exact-L DQCP 流程：内存优化研究

2026-09-22。仅只读审计和研究证据归档；未改计算代码、未启动求解、未提交或取消作业。gamma/SO(5)进一步细分仍暂停。

## 已确认的成功基线

本研究基线是 **alpha_0.2.0 forecast fresh 的 N10 生产流程**，不是最初 FourTower 小 N 实验，也不是 beta_v0.3.3。远端 `/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/results/n10` 当前仍有 `ANALYSIS_COMPLETE`、四扇区缓存及 `summary.toml`。任务为2672、2673、2682、2675–2681、2683–2687；最初stress2674不能当成功样本替代2682。

历史线程 `historical-run` 指明基础提交 `f8989f08c1c1cec4cee21716bfe2d090c53e6308`、预测增量 `1511a1d547da07c63ada6e744b3401c8ddc6117d`。本次从当前远端读取11份关键源码，全部与这两个Git提交相应文件逐文本吻合（换行正规化）；完整SHA和原样文本见 live_evidence.json（原路径 `live_evidence.json`） 与 `source/`。这证明被审计核心内容对应所述版本，不声称11文件已认证整个部署或所有历史时点。当前本地工作区HEAD已到29135b7，不能用当前HEAD给历史任务命名。

成功范围：保存的四扇区低能能窗、KK投影与一个有限N显微归一化OPE比值。`summary.toml`明确不是连续极限OPE，也不是全Hilbert谱认证。已有独立历史对照 `review/n10_physics_comparison_20260922/comparison.json`：匹配能量最大差5.542e-13；全空间H残差最大8.458e-12，C2残差2.499e-9；OPE为0.1911910041862301，与旧工作流差2.387e-14。扩展descendant34态中旧参考只能匹配13态，不能写全34态已与旧版逐态一致。本轮没有重算独立L²或全谱。

## 生产资源实测与限制

以下复核已保存 `review/n10_physics_comparison_20260922/resource_comparison.csv`，十进制GB。采样列为1秒聚合RSS；highwater为最大子进程峰值，二者不能替代并发节点总峰值。

|作业/阶段|墙时分钟|采样RSS GB|子进程highwater GB|
|---|---:|---:|---:|
|2672 basis|0.51|0.554|0.556|
|2673 scalar initial|13.17|31.682|31.698|
|2682 stress initial|173.30|65.446|65.613|
|2675 descendant initial|249.35|53.416|53.416|
|2676 vector initial|26.63|28.660|28.664|
|2677 scalar window|6.02|26.585|26.624|
|2678 stress window|7.92|53.386|53.386|
|2679 descendant window|33.00|43.892|44.024|
|2680 vector window|5.47|23.622|23.671|
|2681 analysis|63.78|38.177|38.424|
|2686 descendant predicted|547.55|45.658|45.742|

没有N10按对象分解的峰值证据，不能宣布65.6GB中的多少GB属于某项。不同作业的各自峰值不可相加当作实际同一时刻内存；应将时间戳对齐后求节点并发RSS。申请96/256核不等于实际使用核数。预取、失败、initial/window/predicted均应保留独立成本，不能选最快一项当端到端成本。

已保存求解器计时显示stress12态的H作用9210.8秒、正交54.8秒；descendant48态分别11347.7秒、2456.2秒。内存研究必须避免破坏现有作用吞吐，更不能因维数小就承诺提速。

## 已经做过的优化：不要重复报功

下列行号指本研究 `source/` 内从远端获取的源码。

|对象|生产实现|结论|
|---|---|---|
|装配跃迁表|`models/SO5DQCP/src/blocks.jl:167` 起清pair_scalar_cache，替换空transition tables|旧M01/M19已经落地，不应再建议“首次释放全部旧表”并沿用小N节省比例|
|family两分量工作区|`action.jl:208–242` 为只读DQCPComponent，实际action才分配工作区|M02已有；因子共享，不是两套完整H|
|反向因子转置|`action.jl:63–64` 用transpose view|M03已有，不能再算实体转置全复制|
|矩形算符持有布局|`tensors.jl:4–13` 的TensorLayout|M05已有，不再永久钉住源目标完整H|
|C2作用|`observables.jl:157` 起预分配intermediate/term_output|M07已有；并行root构造与顺序root作用是两件事|
|矩阵元|`packages/FuzzySphereCore/src/operators.jl` 的matrix_elements分列工作块|M10已有，非一次所有OVs|
|求解态/最终残差|`solvers.jl` StateSet copy_vectors=false、残差按列|M12/M13已有；入口另有残差临时分配，不能混为同一位置|
|后处理恢复|`experiments/dqcp_sector_pipeline.jl:225–228` 与raw_coordinates|descendant/vector从已存坐标恢复，不构完整H；scalar因后续RBM还准备完整family/C2|

原010台账的M01–M38不是38项全部完成：M04单位因子专用表示、M06流式C2、M15多参数淘汰等有明确延期。早期N8对象图少82MB不等于N10 RSS也按相同比例下降。

## 剩余优化：按优先顺序

|优先级与候选|生产源码证据与作用机制|不变量、风险、最小验证|
|---|---|---|
|P1 标签/验证共享H执行工作区|入口`dqcp_sector_pipeline.jl:69`先建fullH；`:76`又at(family,theta)建compact H。两者共享物理因子，但各自有X/Y和scratch；`action.jl:56–68`|只在串行消费者之间复用底层H workspace，compact lift/restrict保留各自必要buffer。不可让并发matvec共用可写scratch。先测同输入H作用/全残差，再匹配N10标签阶段峰值和用时；不删除残差|
|P1 残差缓冲复用|入口`:79–81`每态apply(U,v)、apply(fullH,x)-E*x、C2同形产生大短命向量|预分配x,Hx,Cx、原地axpy和norm；H/C2独立残差数值与阈值不变。主要降低分配流量/GC，不预言常驻RSS节省巨大|
|P1 普通窗跨扩窗的所有权|入口`:153–178`普通window保存后仍保留供末尾summary；scalar/descendant随后求扩窗|保存必要小标量后尽早结束大态矩阵生命周期；检查cache及返回对象共享关系。编译器可能已缩短活性，静态引用不是运行时峰值证明。需阶段RSS及联合对象图|
|P2 标签的V/HV/CV和并行簇临时量|`raw_helpers.jl:5` copy(V)、HV、CV；后续近简并簇旋转|不能直接删copy(V)：borrow_vectors会让输入是cache前缀视图，原地旋转将破坏cache。可做明确所有权移交、簇局部HV/CV流式与排序工作区复用；保持完整简并簇、C2标签、cache种子不变。任务并行度保持后测试峰值|
|P2 精确需求键预填leaf RME|`tower.jl:154–167`强制ranks为全0:2:2(N-1)，使用全局leaves_ready|按完整H及C2/张量依赖闭包先收集键，主线程预填后worker只读，避免动态Dict写竞争。不能只是删循环或保留错误leaves_ready。先比较消费键覆盖及因子，后N10阶段测量；这是需设计的候选，非两行安全补丁|
|P2 C2构造临时对象峰值|`observables.jl:189–212`先收集root jobs，再最多4路构造|目标是轻量sector，不是每个root完整H。可按最后使用点回收布局/装配暂存，最终term集合不变；降低并发仅是有吞吐代价的备选，不能称免费优化|
|P2 装配任务容器合并|`blocks.jl:162–166` pieces与三套最终task数组同时存活|精确预计数/offset填充最终数组，保持组顺序和worker独立写区；仅减少描述容器，R13/R24因子原本共享。不得把引用数组说成第二套因子载荷。收益需实测|
|P2 KK/OPE与RBM拆开生命周期|入口`:230–263`载入四sector、两个扩展窗和三次投影；`:266–275`接多参数RBM|先归档KK结果并结束大对象生命周期，再做RBM；scalar在前半段只需布局时可延迟建H/C2。O在尾部仍有用途，不能盲删。若用户只要单参数谱/OPE，RBM训练是独立需求裁剪，应显式说明输出范围变化，不能作为等价内存优化计收益|
|P3 多theta缓存淘汰|RBM training三点、holdouts两点；cache按theta持谱|当前单theta求谱不是无界增长问题；RBM按最后消费者归档/释放，保留最终交付和复用语义。磁盘文件数不是RAM驻留数|

## Krylov大数组不是首要删减对象

`solvers.jl:140–149`保存Q/AQ各d×m、Vwork/AVwork/Rwork各d×b；block正交还多一份d×b block_scratch。数组载荷约为 `8*d*(2*m+3*b)` 字节，block模式加 `8*d*b`，另加缓存/投影矩阵/返回态。初始预算12态时m=160，48态时m=416（入口`:119`）；这是已实施算法的工作集，不能把所有量都算不必要副本。删除AQ会增加H作用；缩m/guard/态数会改收敛或物理覆盖。本轮不建议先改这几项，更不承诺N11可解。

完整Exact-L稠密W或完整稠密Hd/Hp不是该N10生产路径的必要对象；本研究也不建议新增。目标为保留现有BlockLazy数学作用与成功低能结果，先治理所有权和并发暂存。

## 建议的最小落地顺序（尚未执行）

1. 在独立候选副本先实现“标签/验证H workspace复用＋残差缓冲”，保留原基线。小N仅做正确性；最终用同N10单sector、同已存坐标、同态数/阈值/机器/线程比较。分别记录prepare/solve/label/full residual的RSS和时间，不重算全DAG作为首测。
2. 若峰值实际在标签/扩窗，再处理V所有权和普通窗生命周期；若在prepare，则转向RME键集及C2/root装配暂存。不能凭静态报告预设最大项。
3. 再处理analysis的KK→RBM分阶段；保持现有输出范围时只能称生命周期优化。用户批准不做RBM后才可删除该支路。
4. 物理验收保持同能窗、同guard、同C2重数与近简并子空间、独立H/C2残差、K2投影和同一OPE约定；性能报告包括首次构造与缓存复用、实际CPU和同机并发内存。只有匹配N10实测后才能写节省GB或未观察到减速。

本研究确认 **成功N10 Exact-L仍有可研究的内存优化**；优先项是重复执行工作区、残差临时向量和阶段重叠。多数最早的transition/transpose/矩阵元大批量问题已修复，不能重新算功。N11是否受内存还是求解时间限制，需要另一研究按实际历史作业退出原因独立核对。

## 证据索引

- 本轮远端文本及11文件SHA/Git对照：live_evidence.json（原路径 `live_evidence.json`），采集脚本[collect.py](collect.py)；源码在[source](source)。该脚本只读SSH、只写本研究目录。
- 历史N10物理对照：`review/n10_physics_comparison_20260922/comparison.json`、`new/summary.toml`、`new/initial_solver_diagnosis.md`。
- 历史资源：同目录`resource_comparison.csv`，其中child_highwater、sampled_peak明确分列。
- 已有优化台账：`docs/alpha_0.2.0_内存退化来源逐项核查_20260921.md`，`review/alpha020_memory_ledger_20260921/issues.csv`。本报告将其候选重新锚定到实际N10部署核心，不将N8/N9单流程RSS差反向解释N10拆分DAG。
- 更早版本研究：`review/early_exactl_memory_research/REPORT.md`，只用于识别已演进优化，不作为N10成功证据。

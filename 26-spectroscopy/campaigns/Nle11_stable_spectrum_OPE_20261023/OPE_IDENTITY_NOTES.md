# OPE 身份候选审查说明（v0.3.4，N5–11）

本次只整理有限 N 身份与约定证据，不外推、不用拟合通过判定稳定。候选来自冻结 `blind_v0.3.4_20261023`。最终是否属于稳定单一 raw primary，应由 X、Z、插入场三条谱轨迹的严格 join 决定；投影 primary 模式本身不能替代这一 join。

## 产物与连接键

`ope_identity_candidates.json` 保存707条原曲线，对应448个有方向的物理通道键。其中259个通道同时有 integer 与 half 来源；这不是两倍独立尺寸数据。每条曲线唯一键是 `(source, route, rank, X_track, Z_track)`，保留原 `ope_curves.csv` 的一基CSV行号与零基curve索引。

- `curve_id`：含source的唯一键；`physical_route_key`：去source后的有方向比较键。
- `insertion_track`：phi→T0041，T→T0085，S→T0002；不是X或Z的默认别名。
- `rank`：插入算符的角动量；本批X为L0，Z的L等于rank。不是能量排序或SO(5)表示重数。
- `points[]`：逐N数值、有效相位、选中sector、原始行引用、收缩状态及截断界。
- `X_state`、`Z_state`、`insertion_state`：保留phys_id、Delta、sigma_Delta、dominant_index/weight等。不得仅凭track编号将投影模式自动视为单一raw态。
- `source_rows[]`：同N所有可发布副本的原始CSV行、符号、CG、归一化、宇称、源向量重叠与截断证据。
- `cross_source_duplicate_groups[]`：integer/half逐N比较，不平均；公共N的量级差、已报告截断界与数值roundoff检查分列。

707条曲线的全部逐N取值均成功重放，系数公式重放最大绝对差为0。输入CSV和所读代码均匹配冻结MANIFEST。此次没有重新读取/验算大型二进制矩阵，二进制完整性依赖上游已记录的验收。

## 控制通道与候选边界

35条曲线含真空/identity轨迹T0001，标记 `is_normalization_or_identity_control=true`，从独立OPE稳定候选中排除并保留审计。包括两点归一化、真空扣除和定标零条件；其平坦或接近0并不是新的三点系数稳定性证据。

其余672条仍只是候选。初步X、Z、插入三track均可连接raw严格P并通过projected续接审查的有246条curve；该数未排除表示不唯一，也未替代逐N raw_ids/frozen-track一致性检查。最终谱主表的38个表示唯一rawP范围应由主整合再取交集。没有因为某曲线“看起来平”而删除非真空曲线，也没有把 `iso_fit_status=ok`、SE、模型差或截距作为本步骤判据。

## 数值与归一化链

统一使用unitary SO(5) CG与canonical-I自旋因子：

`lambda_iso = c_l * me / (Z_used * CG_iso)`，`c_l = sqrt((2l+1)!!/l!)`。

`lambda_3j = sqrt(dim Z) * lambda_iso`是另一约定；不可直接混比。stress额外因子为1。

- phi/gamma2：`me=me1`，分母使用`abs(Z_phi)`。
- T/tensorG：`me=me1+(-1)^rank*me2`，分母使用`abs(Z_T)`。奇rank T在本批仍因global odd-l认证未开放而不进入发布曲线。
- S/singlet：先组合beta1、beta2两项，再减`vacuum_expectation*overlapZX`，并实施偶宇称选择；分母使用有符号`Z_S_raw`。

N5–11的`Z_S_raw`均为−1，phi/T分母为正。N11缺旧release rows时，代码从对应`ope3.toml`取得Z；有release rows的尺寸要求与toml在`1e-12*max(1,|Z|)`内一致。

## 相位证据与限制

曲线中679条为`magnitude_phase_not_fixed`，26条为`signed_diagonal_same_state`，另2条为`magnitude_non_zonal_sector`。

同态对角矩阵元中本征态整体±号自行相消；代码还将同态目标向量与源向量对齐。S的有符号分母与对角T的有符号CG保持现行约定。signed对角通道应保留正负号，不能逐N改相位或取绝对值来修平。例如SSS（S,r0,T0002→T0002）在N7约−0.0918811、N8约+0.0602782，而ZS始终−1。该过零不是ZS符号跳变造成的，但严格raw身份join完成前也不宣称其为某一稳定raw算符的物理过零。

非对角通道没有建立跨N共同signed gauge，现行曲线只用模长；这是一项明示限制，不应补造符号。integer fullQ生产回归比较的是`abs(me1),abs(me2)`，不能据此认证任意非对角共同相位；StageB回归在其导出源gauge中比较signed me，但仍未固定任意不同态的相对相位。

若某条原signed integer对角曲线有任一N只能从非zonal sector取值，upstream对整条曲线取模长；两条此类曲线均涉及T0139。候选JSON保留该有效规则和每N实际sector，不能把它们重标成signed。

本次没有对任何N自由重相位；未发现靠逐N重相位强行平滑的代码。这里也没有证明所有非对角的signed相位可比较。

## 精确收缩、副本和截断

integer优先s0_s0，其次其他sector，最后s1_s1_ext；同N记录副本模长差。`11ext`的388条可发布行在integer输出和StageB输出重复出现，本次仅使用integer文件中的一份。half只使用StageB的`half_exact_blind_vectors`；旧`half_production_vectors_energy_match`仅保留诊断引用，不参与当前曲线。

half rawtarget边在N5–11均接入，可发布half行1707条都是`exact_raw_window`。11ext可发布388行中345条为`exact_in_saved_span`、43条为`truncated_certified`。现有边界是源向量重叠严格大于`1−1e−8`、目标span平方残差≤`1e−8`，否则仅在已算算符image范数给出的相对截断界≤1%时作为certified。truncated_uncertified不进入发布曲线。原始窗精确收缩不等于精确CFT数据，也不等于外部态是单一raw本征态。

StageB到integer的phys_id映射采用相同(N,C2,L,P)内Hungarian能量匹配，阈值0.02；不是跨sector向量重叠证书。跨N预测匹配阈值为max_jump=0.3，歧义margin=0.05；原歧义旗标与本次严格谱身份审查均须保留。

upstream的跨sector OPE差异只是诊断，不是publishable门槛。259个integer/half双来源组中，只有21组在全部公共N的模长差落在已报告截断界加`1e−12*max(1,|lambda|)`roundoff检查内。此roundoff尺度继承现行Z一致性检查，仅作算术重放，不能当成物理副本误差模型；该组数也不是稳定通道数。不要将不同sector当独立数据平均。若严格谱join后仍有超界差异，应分列来源/保留差异，不能报告已验证的单一系数。

## 源码锚点

- `blindpd/run.py:153`：插入轨迹识别；`run.py:166`：Z一致性；`run.py:190`：integer回归；`run.py:243`：StageB copy映射；`run.py:295`：曲线副本取值和相位规则。
- `blindpd/ope_exact.py:66`：signed S分母；`ope_exact.py:99`以后：源gauge、同态对齐和fullQ收缩；`ope_exact.py:264`以后：StageB rawtarget、span/截断界与发布状态。
- `blindpd/ope.py:29`：旧half按能量身份匹配及歧义；`ope.py:63`：旧生产signed invariant。
- `blindpd/normalization.py`：归一化台账；`blindpd/tracking.py`：能量预测Hungarian追踪。

绝对源码根：`E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/`。具体SHA和所有CSV来源行保存在候选JSON的provenance及points中。

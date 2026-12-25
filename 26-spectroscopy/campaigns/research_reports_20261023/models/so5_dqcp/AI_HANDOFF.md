# SO(5) DQCP · ED / KK / OPE · AI 详尽交接

资料基线：2026-10-23；整理完成：2026-10-24（Asia/Shanghai）。文档版本：research-register/1.0。
本文件由主代理综合本地原始报告与 Astra 6 high 证据审计形成；只整理既有研究，不代表新执行物理计算或实时集群查询。

本分支人类报告（历史目录） · AI 总交接（历史目录） · 证据哈希清单（历史目录）

## 接手目标与结论边界

四味、Ne=2N，Tcc v0.2.7 为当前 ED 生产内核；blindpd v0.3.4 为下游冻结分析。优先用115谱/76OPE目录和其后146条系统外推，保留raw与mode区别。N12a已有新原始诊断，但未完成盲P/D/OPE身份链。stress主lambda_iso正确，旧paper匹配字段另有sqrt2标签事项。

证据等级以各审计开头的定义为准：直接读到结果/源码与重跑数值计算是两件事；有保存态、solver 完成、有限窗完整、物理身份与连续极限分别报告。后续任务的实际执行范围由用户授权确定，本报告中的建议不会自行触发新作业。

下文嵌入可独立阅读的详细审计，保留公式、来源、模型/扫描方案、版本、失败、复跑入口与待办。原始绝对路径优先；若复制到别的设备，请先映射项目根目录。

# 当前计算事务：研究成果、数据结构和接手路线

日期：2026-10-23（北京时间）。主代理直接读取本地专题报告、关键 JSON/CSV 与审查材料后整理。没有重新运行物理求谱、拟合、矩阵元收缩、绘图或远程查询。引用的上游验收数字保留原范围；后面的路径和清单检查属于本轮直接核查。

## 1. 有限 N 目录：来源与身份链

权威输入为 blind v0.3.4（历史目录）。下游 稳定目录报告（历史目录）、REVIEW（历史目录）与 OPE 身份说明（历史目录）详细定义口径。

- 核心窗口 N7–11，按 (C2,L,parity) 分组，正/反向 × 1/N 与 1/√N 四种预测续接须选择相同 raw ID；残差<.3，禁止边后的完整指派代价差>.05。
- N11 329个raw能级；50四方案不一致、40替代指派近、17核心窗口不足，保留222轨迹。其P41/D77/U104中3条P表示不唯一，进待定；最终115主谱、107待定。
- 主表115=P38+D77，含vac/J/stress三对照，独立非对照112；保留连续semantic suffix（N5–11、N6–11或N7–11），不把早期展示点自动纳入。
- 77条D的父primary均另行审查通过，但不是严格CFT身份证明。跨N没有波函数/算符重叠，不同Hilbert空间中的能量追踪仍有混合风险。
- OPE从707source曲线、448有方向通道开始，排35真空/归一化控制；246条source曲线连到155物理通道，再做逐N raw/mode/插入场与副本审查得76。
- 主OPE选定点为精确收缩、截断界0；投影模式有限N混合、归一化和身份误差仍在。79个连接通过但副本不一致通道不进主表，不等于身份否定。
- 25通道核心N7–11全副本覆盖、10仅N7、41无独立副本；9通道采用有号规则，其余依来源常为模长。每条固定单一source，integer/half不平均。
- 主筛选pairwise：`abs(abs(lambda_i)-abs(lambda_j)) <= bound_i+bound_j+tau*max(1,abs(lambda_i),abs(lambda_j))`，tau=1e−6。它不是置信区间或浮点前向误差。
- 112非对照谱近期行为：80差分缩小、18增大、11转折、3未稳；76 OPE为66/1/4/5。差分缩小只是下一步输入筛选。

上游独立核查：10,051次最优指派、8,085替代边；1,403谱值、509 OPE值；707source曲线全重放；工作簿6536单元格回读无数值/公式错。上述计算本轮未重做。

### 文件与键

| 文件 | 用途与连接语义 |
|---|---|
| raw_stable_catalogue.json（历史目录） | 原始能级轨迹、raw状态/每N身份、稳定后缀；按schema读取，不只用谱序 |
| schema（历史目录） | 导出字段约束；sample另在同目录 |
| primary_identity_audit.json（历史目录） | projected primary续接与raw dominant_index/weight对应 |
| ope_identity_candidates.json（历史目录） | curve_id含source；physical_route_key去source；points逐N/source_rows；保留原CSV一基行号与零基curve索引 |
| spectrum_behavior.json（历史目录） | 差分、趋势和筛选输入 |
| ope_behavior.json（历史目录） | OPE语义/差分和单source选择 |
| 稳定工作簿（历史目录） | 供人看有限N谱、待定谱、OPE与规则；不是逐原始边数据库 |

复用脚本在该专题目录：raw_stable_tracking.py、audit_primary_identity.py、prepare_stable_tables.py、build_workbook.mjs。真实脚本路径与存在性以本轮清单为准；输入provenance保留逐行源和SHA。

## 2. 归一化与误差传播

当前主公式 `lambda_iso=c_l*me/(Z_used*CG_iso)`，`c_l=sqrt((2l+1)!!/l!)`。phi/gamma2用me1、abs(Zphi)；T/tensorG用me1+(−1)^rank me2、abs(ZT)；S先合beta两项再减vacuum_expectation*overlapZX，用带号ZSraw。N5–11 ZSraw均−1，当前v034已经包含相位，不能再做v030额外S翻转。

stress专项 REPORT（历史目录）与逐N链（历史目录）优先于旧图表的paper标签。原始ratio r→canonicalI=√(15/2)r；旧f_H=√(15/8)r；λiso=√5λI。当前主λiso正确；历史印刷表对照额外÷√2，不适用于标准Ward/bootstrap比较。这里的结论是定义下自洽，非严格CFT验收。

输入二进制边、原始/投影态、截断界、CG与Z必须分别溯源。高能跨sector差异不可被“exact raw window”或操作容差盖掉。

## 3. 系统外推

详细协议、精确中心和profile修复见本报告中的桥接/外推审计。正式 工作簿（历史目录）只填3D谱与1去重OPE模长；analysis.json（历史目录）是最终机读结果；result_tables.json（历史目录）是展示层，不用results_partial.json替换最终结果。

凡后续加入N12、改变tau/原始轨迹/候选source/副本集合，都需要新版本的输入冻结。不能在看结果后选择窗口再称原协议通过。

## 4. N6宽扫描：可直接复用的仿射模型

REPORT（历史目录）与wide_scan.json（历史目录）记录：Job5290，Tcc232da369，调用生产build_segment_spaces/hamiltonian_template/tune_blocks导出H=A−gB与C2。四原块维数123/315/417/225，三匹配irrep子空间28/133/78；22生产源canonical SHA和12矩阵SHA上游核验。

0≤g≤10共有514不同评估点（包含区间检查），283 CSV宽/细网格及新旧g点；gmatch=0.861432394804835，独立二分0.861432394804864。198覆盖区间=174 Lipschitz排除+23单调同号排除+1严格单调异号根，未决0；current gap另验证正。数值margin1e−8，大于观测残差/泄漏，不是有向舍入形式证明。

root约F′=−.4602454；指定锚态、模型和范围内唯一，不证明所有基态/所有stress识别。旧g0.861435446464937已够原容差，修正约−3.05e−6，v/S/T的Δ变化−6.72e−7/−7.56e−7/−1.76e−6。没有OPE重算。

本地复跑analyze_wide_scan.py（NumPy/SciPy），plot_results.py（Matplotlib）。保存矩阵允许廉价小模型探索，但算m前须恢复物理sector排序与算符，不可由任意矩阵本征基自动推得物理m。

## 5. 论文图表整理：覆盖与空白

总说明（历史目录）、MISSING_DATA（历史目录）、FINAL_QA（历史目录）。原文固定arXiv2306.16435v3、19页；这里只审计已保存本地内容，不做新文献检索。

29原文面板=6概念/理论+3谱家族对应+11部分数值对应+9未生成。原文Fig1b三情形计1；拆开则31，不混计。Fig4当前N5–11为124保守谱点，与早期v033盲图的120点不同。TablesII/III/VI用当前规则；TableVI129能级有80条最新保守P/D，非全部物理认证/覆盖完备。

- TableI只有7/42，余35空。
- TableV为38/210（含N7/8/9 g=.9 stress三点），余172；旧35/210已被调优收据追加更新。
- Fig3缺m²/振幅和共同g序列，七个Zphi原生值只作附图，不替代原图。历史依赖包身份没有全部闭合，不直接用√4π转换认证旧振幅。
- Fig6b只保留g=.9437的N6与N10两点，不拟合。
- Fig8无可靠多N共同网格/身份及可识别运行耦合，未生成。
- Fig9a/b缺角分辨基态二点函数/反足点/积分。有限能窗三点数据不是完备关联函数。
- Fig9c有限N四通道齐全，但stress沿旧table-matching字段，专项审计要求标签/定义更新；并非所有四通道都有可信∞值。

图册13页、表册23页；51个索引链接上游验收无断；本轮不据此重复认证全部原图科学内容。

## 6. Fig3向量库存与待执行计划

README（历史目录）、POINT_ACTIONS（历史目录）、INTEGRATION_QA（历史目录）。

58个唯一(N,g)：A_READY_PAIR6、B_PHI_ONLY31、B_RESTORE_BASIS_PHI8、C_BOTH_STATES12、P_VALIDATE_LARGE_PAIR1。63条件新态=51phi+12ground，不是63作业。文件数48和独立点43、同N不同producer、Fock别名1–2ulp都单列不重复计数。

6 ready点=N5最终g、N6最终g、N6 .9、N7最终g、N8最终g、N8 .9；实际载荷/列范数与SHA通过上游小文件验收，但m尚未施加。N9六点/N10两点ground在、匹配basis未解；先恢复不先重求。N11四点/N12八非最终点载荷未找到，是有界检索，不证明所有备份绝不存在。

N12最终g=1.0092383457693275另一完整L0载荷约4.15GB、预期10806640×48，split-space0约13.66GB；只检查存在及元数据，没有在登录节点反序列化，须计算节点安全提取/列映射/范数/PH验证。

首批g=.885/.895/.900/.905×N5–9=20点，ground在但N9需basis恢复；N6/N8 .9两态在，缺18phi。先测`m²=||m_i|0>||²`，再补phi测`Aphi=abs(<phi|m_i|0>)`。m_i=N⁻¹Σc†Γ_i c，需清楚单分量/分量和与连通定义。Q=NeA−NeB、m=Q/N的轻量runner尚需实现和低N回归。

资源表是调度建议、非新实测；若整窗/密集basis加载不能套8GiB。N12大窗传统回退可48CPU/128GiB/4h先预检；实际配置需按后续验收更新。本轮库存原任务与本轮整理都没有新测量/新eigh/提交。

## 7. N12a当晚更新：已有原始诊断，不应写成完全没算

最新 N12a报告（历史目录）读Tcc文本，未并入blind，没有解盲。源在supp_v0116_20261012/N12，续算由v027完成；目录名不是全部谱的真实producer。

8块=(00)L0/L2、(01)L1/L3、(02)L0–3；最小delta_top约6.27，coverage完成。F≈−4e−6、J按定义2、stress≈2.999996，H/C2上游诊断~1e−13；half/integer phi能量差3.2e−14。诊断性N10–12最近邻能级续接64条，非当前四方案严格身份审查。

N12 Δphi≈.5899、T14≈1.4695、S≈2.8158406963；延续phi/T在N8附近最低后回升。Δ≤6.0时raw123、KK模式46，19 partial_source_coverage，缺N12b相邻L源导致P/D不能定稿。N12 kkext有缺边，Job5325分类按交接作废，不能拿来补primary目录。

原始phi-phi四通道T14/S/J/stress的Tcc raw系数约1.194034/.200721/.762349/.136511；其中只有stress项采用旧f_H约定。这些是有限N raw路线，不等于当前iso。该报告的N6–12线性截距、σ比例及ΔS约2.80±.1是诊断方案/旧误差口径，不是本次146条严格外推通过结果。特别不能把“0.5σ以内”当作本报告sys包络或独立统计概率。

后续需N12b、ope3、export/fullQ、缺边及新冻结流程（文档计划v0.3.5，当前未确认已发布）后重新验收。21:30完成3888、22:00时3889/5227仍运行只引用本地交接时间，不是实时状态。

## 8. 资源估计与历史作业变化

N13/N14资源REPORT（历史目录）只估计，无新基底/作业。精确维数（N13/N14）：L0=95,850,400/885,906,283，J=512,217,028/4,890,818,213，stress=472,478,020/4,379,927,059。基底s0+s1=374.12/4169.33GiB；N14stress交换map Int32超限。N13能否1.5TiB完整运行未知。

历史 资源切换 STATUS（历史目录）记录用户要求停L5后取消4221_11、改4887用256物理核；N11半整数L0–4原始窗在、完整局域KK/OPE限L≤3。它是10/20快照，后续N11导出/冻结已前进，不要继续称4221_11仍运行或L5将自动完成。

根目录 旧总进度（历史目录）含多次追加历史状态，阅读时以条目时间为准，不能只用文件标题日期或将所有状态相加。

## 9. 本轮交接建议

保留旧文件与冻结输入；每次更改规范、规则或加入N都写新目录和版本。优先闭合stress展示字段，做现有N6/N8 m测量回归，再恢复basis补phi，之后才固定g FSS。N12先完成窗口/边/身份链。需要算法研究时使用独立工程/DMRG/O5章节，不将性能估计与物理完成度混报。


---

# SO(5) DQCP：历史代码、物理规范与结果权威关系审计

审计日期：2026-10-23。范围：本机 SO5 DQCP 归档、计算优化目录内 alpha/beta/gamma/zw/Zhou、N11/N12、Tcc 上游及 dqcp_dmrg。原始文件只读；没有重算、提交集群任务、检查实时队列或查询外网。本审计不替代最新 blind v0.3.4 表格，也不重新做跨 N 外推。

## 1. 给人看的结论

1. **DQCP 的 ED 主线已经从早期四塔 Exact-L、alpha/beta/gamma 演进到 Zhou 分段算法，再到 Tcc v0.2.7。** 这些是同一四味半填充物理模型的不同实现/实验，不是多个新物理模型。六味 O(5) vector model 必须单列。
2. **当前可复用生产身份是 Tcc v0.2.7，commit `232da369f399e6ec09574dc5f1a67df1e6352a6a`。** 本次从本地 `version.jl` 与 peeled Git tag 核对。盲分析 v0.3.4 为下游正式结果；Zhou/zw 与 9 月文件属于历史物理/数值证据，不能覆盖当前结论。
3. **决定旧结果能否使用的修正是偶数 N 的 Casimir 相位。** `H=Hden-g Hpair` 不变，全局 C₂ 跨段密度系数需取 `−(1/2)(−1)^(N−1)`，偶数 N 为 `+0.5`。未修正例程的 C₂ 标签会失效。修正后的 N10 有 610 个保存态、18/18 块及 H/C₂ 残差记录。
4. **N11/N12 已有大规模谱和 KK/OPE，但“保存态数”“算过 K²”“降低窗完整”“CFT primary”是不同层次。** N11 历史 Job2946 保存739态；N12 历史 Job3285 保存291个块态，只有指定源前缀/标量窗得到 KK，不能说291态全部完成身份识别。最新 N12a 完成信息以总报告的新审计为准；本文件仅记录冻结本地文档的时间边界。
5. **DMRG 确有结果，不是只有原型。** block2 v0.2.0 的 N8 九目标全部完成，N10 用于 OPE 的五态及独立 stress 完成，并有十通道 OPE JSON；N10 的 V/T14/current 只有中间档，N12 仅 vacuum/stress 完成，其他目标 OOM/未完成。不能把“结果 JSON 存在”当作成功。
6. **gamma 已明确暂停，beta v0.3.4 未形成 N10 生产输入。** 它们有小 N/群论成果，但不能从版本号或设计文档推断大 N 成果。

## 2. 证据强度与读取边界

| 等级 | 本文含义 |
|---|---|
| A | 本次直接读取源码、机器可读输出或 Git ref；证明该字段/文件在本地存在，不表示重新计算通过 |
| B | 既有验收、审计、交接报告，包含结果与证据路径；本次未完整重放全部计算 |
| C | 设计/提交/计划记录，或缺原始终态的总结；不能据此宣称完成 |
| 未知 | 本地本次范围未证实；不以缺文件推出从未发生 |

已用限定目录的 `rg --files -g AGENTS.md` 检查访问子树；主目录与此次使用的 Tcc/DMRG/Zhou 工作树未发现额外适用 AGENTS。SO5 归档中发现的 `science_first_repo_20260910/AGENTS.md` 和 `...a25da0f/git_snapshot/AGENTS.md` 所在代码子树未用于本次深入代码审计。未读取大型波函数、Julia 依赖内容或临时负测试目录。少数枚举受权限限制，不影响本文逐文件引用；未宣称全磁盘穷尽。

## 3. 物理规范：后续 AI 必须先固定的定义

### 3.1 Hamiltonian、粒子数与轨道

模型为四味，`nf=4`，`N=Norb=2s+1`，半填充 `Ne=2N`，接触赝势、密度耦合单位 U=1：

\[
H(g)=H_{\mathrm{den}}-g H_{\mathrm{pair}}.
\]

直接源码：Tcc model.jl（历史目录）（A）。`build_terms` 构造 nn、dd、c2；`set_g!` 只把 pairing 系数设为 `−g * tpl.pairing`。两段各含两味，密度含两段内部项和系数2的跨段密度项；配对包含两段内部项及双向跨段 pair transfer。几何与 g 无关，可复用。

旧四塔/alpha 文档用 `H=Hden+V0 Hpair`，其物理负配对区域与这里的正 g 写法对应 `V0=−g`；**跨实现移植仍须核对 pairing、味排序、归一化**，不要仅改参数符号。DMRG 的一侧配对矩阵用 `W[1,3]=W[2,4]=1`，不可自行反对称化；Tcc 两段写法使用配对味重排。独立 Python 模型来源：DMRG model.py（历史目录）（A）。

特别注意：README.md（历史目录） 标题/主体实际是 **SO3lver Ising reproduction**，该目录同时承载 SO5 专项脚本；不能按目录名把全部内容归为 DQCP。根工作树 README 也有继承旧内容，权威来源应落到模型源码与专项结果。

### 3.2 C₂ 相位修正和表示标签

\[
c_{\rm cross-density}(N)=-\tfrac12(-1)^{N-1}=
\begin{cases}-\tfrac12,&N\text{ odd},\\+\tfrac12,&N\text{ even}.\end{cases}
\]

直接实现：so5_c2_density_phase.jl（历史目录）（A）。历史独立审计：SO5_C2_PHASE_AUDIT.md（历史目录）（B）。

- 原始 N4 `(sA,sB,L)=(0,0,0)`：相对对易子误差0.0433166，基态 C₂ 期望 −4.178240731，C₂ 残差0.664049；Hermiticity 本身没有暴露错误。
- 单系数修正后同块相对对易子误差3.316e−16，最低态 E=4.17657918598、C₂≈0。
- 独立四味 Fock CAR 作用核对：H误差5.21e−16，修正C₂误差1.26–1.31e−15。奇N原例程与新相位规则一致，偶N6也得到独立验证。
- 所以 Job2833 原始偶N Casimir 的末端标签选择失败，不应作为通过物理标签验收的生产谱；Hamiltonian 能量与错误标签的地位须分别说明。

SO(5) 正交最高权 `(λ1,λ2)`：
\[
C_2=\tfrac12[\lambda_1(\lambda_1+3)+\lambda_2(\lambda_2+1)].
\]
B₂ Dynkin `(a,b)` 满足 `λ1=a+b/2, λ2=b/2`，维数 `(a+1)(b+1)(a+b+2)(2a+b+3)/6`。低 C₂ 的常用对应为0→1，2→5，3→10，5→14，6→35，9→30，10→81，14→55。**C₂=15 已有表示别名** `(λ1,λ2)=(3,3),(4,1)`；C₂ 不解决相同表示的不同副本、宇称或 primary 身份。来源：N12 REVIEW_SCOPE.md（历史目录）（B）。

### 3.3 调参准则不是 CFT 证明

\[
F(g)=\frac{2(E_{\rm stress}-E_0)}{E_J-E_0}-3,\quad
\alpha=\frac{2}{E_J-E_0},\quad\Delta_i=\alpha(E_i-E_0).
\]

这里内部14维张量常记 T/T14，时空 stress 是 C₂=0,L=2；两者不得混用。F=0 是有限 N 的 current/stress-gap 匹配，不是临界性、全局最低态或共形完备性证明。

历史扫描验收要求 `|F|≤1e−5` 且变号括号宽≤1e−4，跨近邻 g 锚态 overlap≥0.95，并检查 H/C₂ 残差、正交性、低能窗和独立求解。N10旧 `g=.9437` 已满足F≈−2.34966e−6，无依据不要重调。来源：zhou_v0.0.4 README（历史目录）、zhou_v0.0.5 README（历史目录）（B/C：这两份README仍保留提交时状态）。

| 尺寸 | 历史 g | 来源/边界 |
|---:|---:|---|
|6|0.8617|历史舍入点；DMRG/Tcc较精确输入为0.8614354464649371，不可混称同一精度|
|7|0.8717|历史舍入点|
|8|0.8904|历史舍入点；DMRG/Tcc输入0.8903705662882018|
|9|0.915|历史值|
|10|0.9437|N10已验收锚点|
|11|0.9753477137817606|冻结Job2946/Zhou N11|
|12|1.0092383457693275|独立调优值；旧固定g N12曾复用N11的0.9753477，不能混合|

来源：coupling trend report.txt（历史目录）、DMRG交接（历史目录）。经验式 `g≈0.345738674+0.045057734N+1.473735767/N` 用 N6–11 训练预报N12=1.009242791831，与留出实测相差4.4461e−6；历史舍入敏感性上界8.8736e−5。它是局部经验趋势，不能外推为 N→∞ 临界耦合。

### 3.4 KK、态身份和 OPE 最低语义

生成元使用密度平方与辛配对平方两个候选，在每个 N/g 重拟合；配对必须保留 m 反向、`(−1)^m` 模式相位、`(−1)^rank` 耦合恢复。见实际源码 ZhouGenerator.jl（历史目录）（A），不要把 Hamiltonian pairing 模式简单替代局域插入。

秩1降低边的权重是 `(2Lf+1)/(2Li+1)`：L0→1为3；L1→0,1,2为1/3,1,5/3；L2→1,2,3为3/5,1,7/5。**同L边不能省略。** 严格降低使用 `E_target<E_source−1e−10`。缺 target、边界未守住和经全局最低能窗证明的空同C₂通道，必须区别记录。

原态与新 target 的 gauge 不同，需 `B=V_target† V_original` 连接；算符变为 `B†M`，混合态矩阵元是 `Q_bra† M Q_ket`。不能用最大旧态分量的序号替代 Q。逐原态范数不足以计算混合 Q 的相干泄漏，需完整交叉 Gram。见 N11 audit README（历史目录）（B）。

Γ²=`nA−nB` 使用 `GetDensityObs`，保持分子分母同 R²=N。旧论文路线因子为 φφS:1、φφT14:`√5/2`、φφstress:`√(15/8)`、φφJ:`√3`；current路线需要半整数两块，整数current能量本身不能提供对应Γ²矩阵元。canonical-I stress 与旧 f_H 有因子2差别，不可混接新旧列。SSS/STT/TTT需要独立标定的 O_S/Q_G，不能由Γ²、H或KK生成元替代。

O_S 对角项必须减真空期望，带号 Z_S_raw=−1须保留；φ/S/T相位应联动。高阶态编号不是 S′/S″ 身份。低K²、能量混合 σΔ、降低窗完整性、宇称、跨N追踪和 P/D 判别分别记录。最新归一化与外推细节由总报告的专门审计承接。

## 4. 代码路线与权威关系

| 路线/版本 | 有证据的成果 | 当前处置与限制 | 主要证据 |
|---|---|---|---|
| SO5归档6cf69dc | N5–8 K投影/投影态OPE低N基线 | 物理donor、回归参考，不是现生产主线 | 分支清单（历史目录）（B） |
| a25da0f归档 | 外部OPE、缓存复用、F/G及N6–10 adapter | 9月审计无法解析Git对象，不能把文件名当live commit或证明超前24 commits | 旧证据审计（历史目录）（B；本次未重查该旧对象） |
| aa4c77d/e55410c四塔 | N9 additive exact-L维213944，compact维14238，rank4/16 RBM/EC，外层并发 | 历史功能/性能donor；c5 exact phase快3.136×、全runner快1.669×，非整个算法固定“五核上限” | 同上 |
| alpha_0.2.0 | 修正快照97ce744；N8/N9最终物理验收；N9融合action分配降低；原生一般L流程 | 继承内容与当轮验收分开；旧微观OPE比值不是现全套标准化OPE | alpha README（历史目录）（B） |
| beta_v0.3.0–.3 | 最高权/群论/共享递推实验 | N8 standalone 991/987完整谱gate失败；H/KK/OPE新路线未完成；目录.3 README仍标题.0 | beta .3 README（历史目录）（B/C） |
| beta_v0.3.4 | 精简低能ARPACK/K²/OPE消费链 | 四扇区目标H和两跃迁输入缺失；不是N10可提交生产；合成测试不能替代物理验证 | beta .4 README（历史目录）（A/B） |
| gamma_v0.0.1 | 固定R独立坐标/分块Hv，小N2/4六channel残差≤2.70e−12 | 2026-09-22明确暂停；仅singlet/vector/adjoint，T14未实现；未测大N稳定性 | gamma README（历史目录）、坐标边界（历史目录）（B/C） |
| zw_v0.0.1–.3 | 历史M-scheme稀疏OpMat/ARPACK、缓存KK/OPE | 是本项目归档名，不是作者官方版本；v002 Job98失败，v003 Job120为成功分析修复 | ZW_VERSIONS（历史目录）（B） |
| Zhou_v0.0.3-freeze | 偶N C₂修正，分段SO3lver，N10/N11生产基线 | peeled tag=`541543104f00677adcaebbd1adfd61806df92130`；原态/基底可复用，但不把冻结版本直接当现主线 | N10正式结果（历史目录）（B），Git(A) |
| Zhou .4/.5 | 修复LockedLanczos、分配优化、双进程分sector调参，N12 tuned-g与加深谱 | .4旧README为启动回执；.5正式数值以completion/summary为准；tiled builder被拒绝，不在生产包 | v005 README（历史目录）、下节JSON（A/B） |
| Tcc v0.2.7 | 统一basis→tune→spectrum→targets→kk→ope→summary，ope3、宇称、覆盖扩窗 | 现ED生产；历史分支名仍Tcc_v0.0.1；模型源码已直接核验 | version.jl（历史目录）、代码交接（历史目录）（A/B） |

gamma 的坐标算法保留压缩Cholesky因子 F，`C†C=FF†`，正交坐标 `Q=C F^(−†)`；不显式构造 Q/W/H，但仍需要O(r²)因子存储/三角求解，D/E可稠密。不能把“不构造完整W”写成线性内存或大N已解决。

zw 成功部署时间与作业：v001 2026-09-04 10:40:59（57–65、68、69），v002 09-05 12:09:09（94、96、97），v003 09-05 16:16:09（120）。原远端部署无Git元数据，branch/commit未知；大型 `.jls` 仍在远端，归档不是完整离线镜像。

## 5. 历史 ED 成果：数字与不能越界的部分

### 5.1 N10：修正Casimir后的基线

SO5_N10_V003_FULL_2861.md（历史目录）（B）：Jobs2860+2861，g=.9437，六个整数子群组合×L0/1/2，共18块、610态。最大H残差8.84230e−9、C₂残差2.34861e−8。

| 锚态 | E |
|---|---:|
|vacuum|13.317396353877918|
|current J|16.565310379798554|
|stress|18.189263577010141|

Δstress=2.99999765034。两作业合计墙钟33:38.83；续算2861峰值14.392GiB。段算符构建1081.412s，占进程内总时间64.4%，是当时实测主成本。旧2833只请求10态且C₂错误，因此其36:17.67不能作为单一优化的干净速度对照。大波函数未进Git，在报告记录的远端检查点路径。

### 5.2 N11：冻结原态及后续补边

N11 complete README（历史目录）（B/C）保存的是Job3264提交阶段状态，不可据它断言当前仍PENDING。冻结原态来自Job2946，N11、g=.9753477137817606、六整数子群组合L0–2、739保存态。Job3043旧L0/L1导出审计：64原子payload、24分量、四阈值317模式；Γ² atlas有84边、141114约化矩阵元。L2新42分量扩展为当时任务范围。

旧阈值0.25的s0_s0 singlet模式Δ为0、2.8219284861、5.3211886606、5.8883119567；最后一个混合H残差0.00127847866、K²期望0.00911934021。**不能按顺序命名S′/S″。** 独立回放入口：`audit/audit_v1.py`、新格式`audit/audit_new.py`；与`export_new_kk.jl`配对，保留profile/source hashes。

最新N11 blind输入已经到本地：export_N11_20261023 README（历史目录）（B），Job5327导出，包sha256 `bf0b23f5d58cf1ce195a6b69cbbc97777f7fe6ad4789f6584976e08963f188a4`；12条原始窗口边、投影回归≤1.5e−14、Gram回归≤7e−16。当前v034分类/结果应从此下游取，不能退回旧739态审计的分类口径。

### 5.3 N12：固定旧g、调好g、加深谱是三批不同结果

| 批次 | 已证实范围 | 不能声称 |
|---|---|---|
|固定g=.9753477137817606，Job3059|41源态，四块10/11/10/10；这是复用N11 g|不能叫N12调优临界点|
|tuned g=1.0092383457693275，2026-10-10完成摘要|4组源前缀各10，40选定KK源；四通道原始OPE模值|不是完整Hilbert/CFT认证；parity与重复表示身份仍不完整|
|Job3285，加深结果2026-10-12|七块291保存态；新增标量L0完整保存源窗，其他KK仍前缀10|不能将291态全部写成KK完整；块态不是去重SO5 multiplet|

固定g范围来源：N12 scope review（历史目录）。tuned结果直接JSON：final_summary.json（历史目录）（A）：φφS=0.20072136689201486、φφT14=1.194033858127914、φφstress旧f_H=0.13651088871768885、φφJ=0.7623487202677232；T14独立分量差4.88498e−15。

加深结果：n12_deeper summary.json（历史目录）（A）：最大H残差8.24404e−10、C₂残差4.07965e−8；α=.6363114904077986、E0=14.249922893434418，ΔS=2.815840696295545。L0源43态中降低窗完整33、未解10；L1源41中完整25、未解16；L2源41中完整40、未解1；current L1源40中完整39、未解1。L0 KK算43源，L1/L2/current各只算原前缀10。保存其他块作为target并不等于已算其源KK。

Job3285用时38.6123h，Slurm峰值745.499GiB、采样峰值641.566GiB；两者口径不同。四阈值各13个扩展投影模式；原始非真空OPE28行、非零22行、矩阵元2566行。高singlet混合模式Δ≈5.8789/6.3817，σE≈.02614/.02413，仍是有限窗候选。

### 5.4 最新Tcc上游：冻结状态及其证据时间

handoff_20261023b.md（历史目录）（B，声明截至22:00）记录：N5–10来自supp_v027_20261016；N11基底来自v0.1.16，其余v0.2.7；所有N使用同一F调参准则。N12a Job3888于21:30完成，记录coverage达到Δ≥6.0、总224h、峰值813GiB；N12b3889和ope3 5227仍运行是**该时间点记录，不是本次实时查询**。

同份文档明确：N12 kkext 缺 `(0,1)L2→2`、`(0,0)L3→3`、`(0,0)L3→4`，前两有OOM残锁、后一缺L4 target；**Job5325 classify使用不完整边，结果作废**。同L边漏掉旋度型后代，L3→4漏掉自旋4散度后代，不能继续把该classify当有效primary表。总报告若已核对更晚本地N12a新分析，应优先使用更晚证据。

## 7. 有效、修正、作废、待证事项清单

| 项目 | 判定 | 原因/使用方式 |
|---|---|---|
|N10修正Casimir Jobs2860/2861|有效历史谱基线|18块610态与残差、锚点验证|
|原始偶N未修正C₂标签|不能沿用|相位错误破坏[H,C₂]，不等于H能量全部无效|
|zw v002 Job98|失败记录|成功KK/OPE版本是v003 Job120|
|beta N8 991/987|未通过完整谱gate|群论/性能实验保留，不能冒充生产|
|gamma小N|有效有限范围原型|明确暂停、大N未测|
|N12旧g=.9753477|有效固定g有限N结果|不得和调好g=1.0092383混为一个物理点|
|N12 Job3285|有效限定源窗结果|291块态、不同KK覆盖；不是全态primary普查|
|N11 complete README中的PENDING|过时状态|它是提交时记录，后续Tcc输入/导出已前进|
|N12 Job5325 classify|作废（按22:00交接）|缺3边；需补边重判|
|blind v030带号S对角值|被修正|分母abs(Z)符号问题；v031修复，当前用v034|
|blind奇数rank tensor旧me1+me2|被修正|需me1+(−1)^rank me2；旧未发布行不是物理新结果|
|历史“没有新增primary”概括|口径已更正|KK混合候选支持必须单独展示，但不升格严格CFT认证|
|DMRG v020 N10 OPE|有原始成果|全10通道JSON与Tcc reference/difference|
|DMRG N12中间JSON|不能当完成|有stages但无computed/final_mps；没有全OPE|

S符号、奇张量、负CG回退修正出处：code audit REPORT（历史目录）（B）；当前blind v034已越过这些旧错误，不能把10月22日审计“待修复”状态照抄为当前。候选口径更正见kk_latest_audit（历史目录）（B），例如N10 35prime,L0,+有纯态低K支持、Δ4.884588；其余混合候选需保留σΔ，不得用原文空白P/D否决新证据。

## 8. AI 接手路线图与尚未闭合事项

**只读定位优先级**：当前Tcc src/version/model → 当前blind结果manifest与输入 → 对应逐N机器表 → 具体专题审计 → 历史README。不可用文件夹版本号、README标题或作业提交回执替代实际源码与完成证据。

| 需求 | 复用入口 | 接手前必须核对 |
|---|---|---|
|当前DQCP ED|Tcc入口目录（历史目录），`bin/tcc.jl`|git tag peeled commit、模型/C₂相位、基底payload、g、上下游身份|
|历史N11 KK重放|N11 audit（历史目录）|旧/新target gauge，B、Q、全部必需角边，降低窗|
|历史N12物理读取|n12_deeper summary（历史目录）|tuned/fixed g，源prefix与target范围、σE与parity未决|
|当前N11上游数据|export_N11 README（历史目录）|原始/投影/production/rawtarget文件所在位置不同|
|DMRG开发与结果|v020工作树（历史目录）|status、final_mps、算符导出、配置与远端MPS存在性|
|历史exact-L/RBM|SO5分支归档（历史目录）|归档donor与live Git区别、模型+V0/−g、性能口径|

未闭合事项：Tcc/XY控制流审计A2–A4（Stage B重启、half OPE缓存身份缺g、流水线未核对上游变化）在冻结交接中尚未修，报告称生产未触发，但未来复用必须先处理；N12缺边与更晚分析由当前总报告承接；DMRG大N内存修复未测；gamma/beta缺的大N目标算符不是本次新增任务；高能OPE跨扇区窗口依赖不能被solver残差消除。

本审计没有更改源文件、Git工作树、集群锁或历史结果。所有远端路径与作业状态仅作本地证据引用，未据此执行远端操作。

---

# FS→bootstrap 桥接、系统外推与盲谱图证据审计

审计日期：2026-10-23（Asia/Shanghai）。审计对象：`bootstrap_bridge_20261021`、`Nle11_systematic_extrapolation_20261023`、`paper_style_blind_figure_20261023`，并纳入当日最新 `review/normalization_consistency_20261023` 纠正。只读现有文件；没有联网、重算物理、重做拟合、修改冻结结果、提交作业或创建聊天。唯一新增交付为本文。

## 0. 阅读规则与最重要结论

证据等级：**A**＝本轮直接解析 JSON/CSV、读取源码或重算文件哈希/简单代数得到；**B**＝已有独立复核的报告与机器可读结果相互支持，但本轮未重新执行其完整计算；**C**＝理论假设下的解释或条件外推；**D**＝尚未认证、存在口径冲突、待补证。A/B 描述证据来源，不意味着物理连续极限已证实。文内 `[B01]` 等链接均指向可读的本机绝对路径，不是外网引用。

1. **内部 SO(5) 群论桥已经获得独立闭合验证**：unitary CG 到本项目 crossing 的群因子是 `(d_R/(d_A d_B))^(1/4)`。高自旋总转换还依赖具体 spacetime block 归一化，不能把群论闭合写成所有规范问题全部关闭。【B；[B01]、[B02]、[B03]】
2. **stress 的最新口径纠正尚未传播到旧对照输出**：当前主 `lambda_iso` 已含相对旧提取式的正确因子 2，不应再乘 2。历史 `ours_paper_convention`/Fig.9c 对照列比附录 C 的系数额外小 `sqrt(2)`；其用途必须单独命名。最新审计只提出纠正，明确没有改现有图或冻结字段。【B/D；[B04]】
3. **五个 leading scalar 的旧 1/N 截距只是历史有限窗口估计**；SSS 已明确撤回可靠连续极限口径。自由场解析归一化正确，不代表 near-free EFM 数值已成为有效校准标准，也不能消除外推模型误差。【A/B；[B05]—[B09]】
4. **N≤11 系统外推仅通过 3 条 D 类后裔原始谱 + 1 个去重 OPE 结构**。O042/O062 为同一 φ 插入的反向提取，原数据标记 `magnitude_phase_not_fixed`，故应写 `|lambda_iso(VV→T)|=1.247±0.057`，不能宣称已认证有号三点函数。±sys 是冻结模型/窗口/预测规则内包络，不是完整物理系统误差。【A/C；[E01]—[E04]】
5. **盲家族图是 N5–10、v0.3.3 的冻结谱展示**；系统外推用 v0.3.4、N≤11，两者不可混称同版同尺寸。画图学习使用论文表达形式；CPT 模型与论文表值重拟合则明确引入外部理论/数据，属于 post-blind 分析。【A/B；[P01]—[P04]、[E01]、[B10]】

## 1. FS→bootstrap 的可复用定义与范围

### 1.1 内部群论精确换算

固定 unitary CG：`Σ_ab C_ab^(Rr) C_ab^(Rr') = δ_rr'`，`lambda_3j=sqrt(d_R) lambda_iso(A×B→R)`。则

\[
\beta_{ABR}=\left(\frac{d_R}{d_A d_B}\right)^{1/4}\lambda_{\rm iso}(A\times B\to R)
=\frac{\lambda_{3j}}{(d_A d_B d_R)^{1/4}}.
\]

同一标量 triple 改变输出表示时，需用 `sqrt(d_R) lambda_iso(AB→R)=sqrt(d_A) lambda_iso(RB→A)` 运输，而不能把不同有序通道的 λ_iso 直接相等。S、V、T 的维数为 1、5、14；T 在本节始终是内部 T14 标量。【B；[B01]、[B02]】

| triple | 已认证同态插入路线 | 群因子 | 另一输出路线 |
|---|---|---:|---|
| svv | S×V→V | 1 | λ_iso(VV→S)/√5 |
| vvt | T×V→V | 14^(−1/4) | 14^(1/4) λ_iso(VV→T)/√5 |
| sss | S×S→S | 1 | 同左 |
| stt | S×T→T | 1 | λ_iso(TT→S)/√14 |
| ttt | T×T→T | 14^(−1/4) | 同左 |

恒等通道提供绝对尺度：`lambda_iso(AA→1)=sqrt(d_A)`，但 `beta_AA1=1`。所以漏掉外表示因子、只乘 `d_R^(1/4)` 的做法不成立。实际 crossing 的旧标签 `50,64,175,S84,S105` 分别对应 SO(5) 维数 `30,35,81,35′,55`，其中 35 与 35′ 是不同表示。【B；[B01]—[B03]】

可复核闭合证据：精确 crossing 30 行；实际数值 crossing 为删除第 24 行 `H(t,s,t,t)` 后的 29 行。保存检查的最大系数差 `4.29944e−137`；identity、single/generic 置换、tt metric 唯一性、mixed recoupling 正交与 TTT 相对 VVT 正号均通过。`group_normalization_checks.json` 计数为 1102 个 generic 系数，后续 comprehensive review 用更广范围计数 1856；不要把不同覆盖范围误认为同一计数冲突。实际 crossing 哈希记录为 `4dde7371471d97406d7d1c7bebccbf4fce8fd3aa7ff95075e3d2e1b2d85b93ed`。【B；[B02]、[B03]】

### 1.2 自旋与符号必须另外注明

桥的声明为总因子 `G h_l`，其中 `h_l=sqrt(l!/(2l−1)!!)`，l=0,1,2,3,4 分别为 `1,1,sqrt(2/3),sqrt(2/5),sqrt(8/35)`。它对应对角首项为 `z^Delta` 的特定 block；独立复核曾误用 `2^(−l/2)`，读取当时 simpleboot 源码后纠正。最新 normalization 审计指出本机缺对应 bootstrap block 实现供直接重验，旧检查也未认证历史运行二进制哈希；因此**l>0 的桥应写为“在已声明 block 约定下”**。l=0 五个标量不受这项自旋因子争议影响。【B/D；[B03]、[B04]、[B11]】

v0.3.0 的 `Z_S_raw=−1` 需要统一场相位 `S→−S`，同时翻转 svv、sss、stt；`T→−T` 同时翻转 vvt、ttt。认证同态对角插入不受本征向量 ± gauge 影响，普通 `magnitude_phase_not_fixed` 路线只能取模比较。不能逐点取绝对值掩盖 SSS 跨零。v0.3.1 已在本征定义中用 `O_S/Z_S_raw` 修正，**不得把旧桥额外翻转重复应用到新版本**。v0.3.1 的 `lambda_boot_phase_aligned` 与旧导出一致，而原始 `lambda_boot` 有 5 行 S 插入对角符号改变。【A/B；[B01]、[B05]、[B12]】

版本边界：v0.3.2 对 half 路线只保留精确点或相对截断界≤1%的点，部分曲线尺寸不足后截距为 NaN；v0.3.3 改为原始窗口精确收缩，目标态 Δ>5 仍需跨扇区系统误差。精确收缩只关闭原窗口截断误差，不等于高能目标的物理/跨扇区系统误差消失。桥目录的 `fs_curves_in_boot*.csv` 应按文件版本引用。【B；[B12]】

### 1.3 stress 专项：已关闭与未关闭

令 `r=|<stress_20|n20|phi>|/|<phi|n00|0>|`。当前 unit STF 约定有 `lambda_I=sqrt(15/2)r`；论文附录式有 `f_H=sqrt(15/8)r`，因此 `lambda_I=2f_H`。stress 是内部 singlet，`lambda_iso=sqrt5 lambda_I`。当前主数据正是此规范；当日审计重放 8615 条支持通道，最终系数最大缩放误差 `4.97e−13`，不是缺因子 2 的数据。【B；[B04]】

| 目标字段 | 从当前 stress λ_iso 换算 | 状态 |
|---|---|---|
| 固定分量 canonical-I | λ_iso/√5 | 当前主定义自洽 |
| 附录 C 的 f_H | λ_iso/(2√5) | 有明确原文公式支持 |
| 历史 Table III matching | λ_iso/(2√10) | 额外÷√2；只能明确标为特殊印刷表对照 |
| 特定对角 block β | √(2/15) λ_iso | 依赖前述 h2 与 block 约定 |

当前图9c沿用历史额外÷√2字段；若意图复现附录 C，需在独立版本将该通道乘√2并重导出；若保留印刷表匹配，须改名并禁止用它直接做标准 Ward/bootstrap 比较。原文表值 0.121、Δφ≈0.584 与打印 Ward 式算得 C_T≈13.1032，并非原文同时报告的6.561；把0.121乘√2后为6.5516。这个一致性问题不能仅靠“哪种数值更接近论文表”裁决。【B/D；[B04]】

## 2. 解析自由场校准、数值 near-free 与旧标量结果

### 2.1 可用的解析自由场基准

固定 `<phi_i phi_j>=δ_ij`、`S=:phi_i phi_i:/sqrt10`、`T_A=E_Aij:phi_i phi_j:/sqrt2`、`Tr(E_A E_B)=δ_AB`，解析 Wick 检查给出下表。这里所有场均为自由理论指定基底中的算符，不能任意换成未识别的简并线性组合。【B；[B06]、[B07]】

| triple | free λ_iso（上一节对角路线） | free β | β数值 |
|---|---:|---:|---:|
| svv | √(2/5) | √(2/5) | 0.6324555320 |
| vvt | √(28/5) | 14^(1/4)√(2/5) | 1.2233817698 |
| sss | √(8/5) | √(8/5) | 1.2649110641 |
| stt | √(8/5) | √(8/5) | 1.2649110641 |
| ttt | √(54/5) | 14^(−1/4)√(54/5) | 1.6989471483 |

同通道、同张量与 block 约定下，`rho_C=beta_C,int/beta_C,free=lambda_C,int/lambda_C,free`。若 bootstrap 只报告 `q_C=beta_C/beta_vvt`，对应的是双比值 `q_C,int/q_C,free=rho_C/rho_vvt`，不能拿它与单个 rho 比。自由系数为0、null descendant、recombination、自由简并基底或未对齐相位时需另处理；解析抵消不要求 interacting 理论接近自由场。【B；[B06]、[B07]】

### 2.2 near-free EFM 不是精确自由场校准

保存的 `L13_free_fixDv0.5001Dt1.0002_maxS_nvg` 点固定 Δv=0.5001、Δt=1.0002，最后 Δs≈1.00179263384，记录 termination=optimal，但这不保证 EFM 五耦合的准确性。五维 Vtheta 被分成 `[svv,sss,stt]` 与 `[vvt,ttt]`，globalResidual≈0.645922、selectedResidual≈0.222072，两个分块各有非零次本征值；日志把向量称作 initializer。跨分块相位未认证，提取器源码本机缺失，200位存储不代表200位精度，残差也不是可以直接转成系数百分误差的统一量。【B/D；[B08]】

near-free β≈`(0.385175,1.172957,2.451601,1.604796,1.831642)`，与上表解析数值明显不全相符。因此解析自由分母是规范基准，数值 near-free 分母仅作诊断。不能用它修正 FS 数据直到接近 bootstrap，也不能以 near-free 求解器 optimal 宣称其三点系数已精确。【A/B；[B07]—[B09]】

### 2.3 五个 leading scalar 的可保留数据与不可宣称结论

以下 β 已统一相位；历史截距来自 N6–10 线性 1/N，旧误差含窗口/二次模型差，不是统计置信区间。CPT 列只是条件固定幂假设的窗口/谱锚范围，不能取代“不收敛”判定。【A/C；[B05]、[B10]】

| triple | N10 β | 历史线性截距 ±旧敏感性 | CPT条件窗口/锚范围 | 当前应表述 |
|---|---:|---:|---:|---|
| svv | 0.2948490 | 0.2418561±0.0057475 | 0.2453395–0.2495514 | 有限N与条件情景；无独立稳定连续值 |
| vvt | 1.2507447 | 1.0425738±0.0395331 | 1.0924863–1.0940866 | T插入旧路线；不可与φ插入λ_iso数值直接相等 |
| sss | 0.2477387 | 1.1205792±0.5042420 | 0.2425402–0.5238185 | 连续极限未确立；不推荐替换“最佳截距” |
| stt | 0.7917364 | 0.6497921±0.0442464 | 0.6811922–0.7087429 | 有限N与条件情景 |
| ttt | 1.5883209 | 1.2661494±0.0906523 | 1.3655093–1.3853740 | 有限N与条件情景 |

SSS 独立审计没发现算术 bug，也没发现逐点 abs；问题是模型/窗口敏感与前向预测误差。新版数值自由比 CSV 已把 SSS 的 infinity 列留空并写 `unconverged_no_continuum_estimate`。历史统一相位后的 SSS 从 N5 负值跨到 N10 正值；非奇异纯分母 `F/(1+c/N)` 不能产生跨零，不能靠分母近极点制造“收敛”。【A/B；[B09]、[B13]、[B14]】

## 3. CPT 输入、调耦合路径与可识别性

这些内容是明确的 **post-blind 理论组织**，使用本地既有的 2306.16435、2504.00842、2602.04958 阅读记录。本文未重新访问外网或认证论文全文；理论归属以本地 [B14]、[B15] 的公式/段落记录为准。不可把它们反写成原盲分类的输入。

当前 S 插入消去的是 vacuum→stress 的 rank-2 矩阵元，另以 vacuum→S 定 Z_S；没有独立消去 □S。有限N stress-null 也不证明整条 stress family 污染全为零。`R²=N` 时 Hamiltonian 维度 Δ_H 对应 `N^{−(Δ_H−3)/2}`，高局域插入 Δ_A 对 S 对应 `N^{−(Δ_A−Δ_S)/2}`，二阶时间导数对应 `1/N`，curvature×S 对 relevant coupling 对应 `N^{−(Δ_S−1)/2}`；机制不可共用一个任意自由 p。【B/C；[B14]、[B15]】

独立后裔测量的理想 CFT 诊断：令 `D=ΔS`、`k=sqrt[D(2D−1)/3]`、`r=B/(kA)`，

\[
C_S=1-\frac{D^2(r-1)}{4(D+1)},\qquad f_{\rm conditional}=F_{\rm diag}/C_S.
\]

同一 C_S 只能共同作用 svv、sss、stt，保留 `sss/svv` 和 `stt/svv`；不能无独立测量套给 vvt、ttt。N5→10 的 C_S≈1.483258→1.293108，但生成态相对 D+2 的能差仍约0.214–0.276且非零能宽，故这是理想公式的条件代入，不是已测完整污染修正；只把 D+2 换成平均能量也不足以修复能量平方加权振幅。κ(S)=0 在当前降能窗口中有无低能同表示 L1 目标的结构原因，不能当独立精确 CFT 证明。【B/C；[B15]、[B16]】

调耦合 `F(g)=2(E_stress−E0)/(EJ−E0)−3=0` 是非平凡有限N谱匹配；ΔJ=2 是共同能标。保存 N5–12 能量重算最大 |F|≈7.29e−6，支持已达声明容差；N12 有变号括区与独立求解收据。但 F=0 至多约束一个 relevant/irrelevant 线性组合，不能证明 λS=0、真临界点、没有 walking 或根全局唯一。N12 PH parity 在此审计中仍未完成；现有根测试的目录名 root 与数值求根测试也应区分。【B/D；[B17]】

同一 N 的 detuning 与 generator/overlap 测量才可分辨机制。逐N的 g_N 变化，不能直接把固定 bare g 的 tan(log R) 式当常相位拟合。N6–10 的 `1/N` 与 N^(−1.4521)、N^(−1.5364)、N^(−0.9157) 的相关系数约0.99944、0.99921、0.99998；少量点的小残差不提供指数辨识。S′并非唯一可能 leading irrelevant：singlet spin2/4 的旋转标量 time component 也允许，有限N谱维度只是指数代理，不是精确 CFT 维度。【B/C；[B14]、[B15]】

## 4. Δv、ΔS、ΔT 的四参数探索及论文数据边界

本地 N5–12 数据用等权 `a+b/N+c/N^p` 对各窗口独立拟合。N9–12 因残差自由度0被排除；N8–12也只有1个残差自由度。下表列 p 的窗口漂移，不把 a 叫极限：p<0且c≠0时该 ansatz本身不趋于a。【A/C；[F01]—[F03]】

| 场 | N5–12 p | N6–12 p | N7–12 p | N8–12 p | 结论 |
|---|---:|---:|---:|---:|---|
| v | −0.239332 | −0.044590 | +0.075397 | +0.220394 | p跨0，a/c近退化；无平台 |
| S | −1.635404 | −1.138808 | −0.875278 | −0.681964 | 自由拟合偏好非衰减支；强制p>0趋0且系数补偿发散 |
| T14 | −0.360168 | −0.164455 | −0.048786 | +0.088494 | p跨0，a剧烈漂移；无稳定极限 |

S 的单调下降并不能保证受控截距；v/T 有有限窗口转向也不能独立证明不可能存在某种连续理论。当前能说的是**这些数据和模型不能唯一确定连续截距或修正指数**，不是已证明模型永远不收敛。【A/C；[F01]—[F03]】

论文表重分析混合使用 v1 Table II（PDF p8）的 N5 与 v2 Table II（PDF p9）的 N6–10，所选 N6–9 重叠项印刷值一致；维度仅3位小数、V/U为4位。舍入区间 ±0.0005/±0.00005 在假设四舍五入时成立，它不是作者测量误差。不同版本全部谱一致未获证明，已有 S− 在 N9 的反例5.366 vs5.354。未在当时检查页面找到完整精度公开原始数据，不是证明数据不存在。论文3位数不能认证四参数外推或唯一 p。【A/B；[F04]、[F05]】

## 5. N≤11 系统外推的最终主结果

### 5.1 数据与协议冻结

`prepare_inputs.py` 从上一轮 `Nle11_stable_spectrum_OPE_20261023` 选出 strong P/D、非 control、末三步差分幅度缩小的80条谱，以及66条满足相同尾部趋势的 OPE；选择在拟合前冻结。来源为 blind v0.3.4。这个选样是既有有限N趋势筛选，不代表所有量或所有态均被纳入。本轮不把尾部差分缩小当作可靠外推充分条件。【A；[E01]、[E05]】

协议：固定 M1=`a+b/N`、M2=`a+b/N+c/N²`、M3=`a+b/√N`、M4=`a+b/√N+c/N`；自由 F3=`a+b/N^p`、F4=`a+b/N+c/N^p`。后缀 N5/6/7/8–11；主比较 residual df≥2，df1只诊断且能否决，df0仅插值不入误差。需要至少两个 F4 主窗口及两个不同有效固定基底、每基底至少两个合格窗口。自由p从[-32,32]按边界诊断扩至64/128，这不是全实数搜索证明；每个窗口及留一折重拟合 p。p≈0/1用合流基处理；可接受非收敛支、零附近截距不识别、边界未封闭时不能报稳定值。【A/B；[E02]、[E04]】

预测门槛是LOOCV RMS和最大N留出误差，相对末三步差分中位尺度≤0.25（带副本/数值floor）。profile容差为2倍最优RMS（带floor），包含线性系数 slack；系统包络合并可接受模型、窗口、自由p profile、观测副本传播及有限 leave-one-out/df1 截距。5%是显式操作精度门槛；改成1%/5%/10%得到0/5/12条**有方向记录**通过。这不是概率置信度。【A/C；[E02]、[E03]】

### 5.2 主数值与去重

| ID | 身份/提取路线 | 未圆整中心±包络半宽 | 面向人类结果 |
|---|---|---:|---:|
| S0062 | rep10,L0+,D；父10 L1+ b2，一阶 | 4.13883700757±0.11484775116 | Δ∞=4.14±0.12 |
| S0149 | rep35,L2−,D；父35 L1− b1，一阶 | 4.16453968856±0.18764917246 | Δ∞=4.16±0.20 |
| S0175 | rep35′,L2−,D；父35′ L2+ b1，一阶 | 5.95910397625±0.24302227789 | Δ∞=5.96±0.25 |
| O042 | φ×φ插入→T14；5×5→14，**模长** | 1.24702878933±0.05691675446 | \|λ_iso\|∞=1.247±0.057 |
| O062 | T14×φ插入→φ；反向共轭，**模长** | 2.08667827991±0.09523994661 | 去重，只作约定核对 |

三条谱全部是后裔原始本征能级的条件外推，不是3个新 primary，也未在拟合中强制整数间距。S0149的F4最佳p从2.13424变4.33971，S0175从2.12391变3.95748；中心包络通过不等于p已测定。【A/C；[E03]、[E04]】

O062/O042=`sqrt(14/5)`；本轮读 JSON 重算中心差残差约−1.80e−11（两条独立数值优化的微差），符合共轭规范运输。它们不是独立两次测量，不得平均改善误差。另一路 T插入 O014 应乘 `sqrt(5/14)` 才与 O042同 λ_iso(VV→T)；其诊断包络换算后约[0.903675,1.405285]，与O042区间相交但更宽、未过5%。因此 φ插入路线内±0.057不能称已覆盖所有提取路线的完整系统误差，也不能说另一条路线已被证明不相容。【A/B/C；[E03]、[E04]】

分类总数146：谱 stable3 / unreliable54 / insufficient23；OPE stable2 / unreliable49 / insufficient15。共103条未通过稳定性，38条信息不足（只有5/6个尺寸，不足两个F4主窗口）。最终表是3条谱、1条去重OPE、141条不报极限条目；第146条是共轭去重记录，不是丢失。信息不足不等于已证物理不收敛；不得给未通过项填一个漂亮的∞值。【A；[E03]、[E04]】

### 5.3 已修正实现问题与本轮核验

已有独立复核发现并修复 profile边缘cell的线性系数余量极值漏查，22个包络对独立基底/密集搜索最大差4.53e−13；另修复有效固定基底计数必须按多个窗口支持的规则，通过集合未变。146条误差池重放、固定模型和保存p下CV线性问题核对通过；本轮只读取这些保存证据，没有重跑拟合引擎。【B；[E04]、[E06]】

本轮直接重新核查并通过：

- `analysis.json` 记录的 `inputs.json`、`protocol.json`、`systematic_analysis.py`、`free_power.py`、`prepare_inputs.py` SHA256；
- `inputs.json` 记录的上游 `spectrum_behavior.json`、`raw_stable_catalogue.json`、`ope_behavior.json`、`input_checks.json` SHA256；
- 最终XLSX与 `delivery_checks.json` 的 SHA256：`52b3f23fd71f9e370048bca007cf38905bea81822575f468414475e76106c0d7`；
- JSON结果确为146条、stable IDs正是上表5条。

已有交付记录显示1540单元格回读一致、圆整包络覆盖、未通过条目∞列为空；该工作簿内部回读本轮没有再次执行。系统误差之外仍有未采样高阶修正、源数据未给出的调耦合误差、单来源OPE未知规范误差。【A/B/C；[E02]—[E07]】

## 6. 盲图：它展示什么，以及没有证明什么

v0.3.3 N5–10输入包含谱/家族三个快照；SOURCE_RECEIPT记录原20个输出hash验证，本轮重算三个快照hash一致。主图源数据120行=18父态+102后裔；下方/独立辅助图复用24个一级后裔，不是额外24个独立样本。scienceplots_v4 的 source_data.csv 与最初 output 逐字节相同，本轮已重算hash验证。【A/B；[P01]、[P02]、[P03]】

父态按量子数、六尺寸齐全、无跨N匹配歧义、κ稳定后取最低中位能量轨迹；后裔来自冻结分类、最佳父轨迹、level≤3与l≤3，没有按“最靠整数”补配。灰短线是统一视觉参照 `Δ_parent(N10)+n`；一级缺陷用同N的 `ε=Δ_desc−Δ_parent−1`。总后裔子空间权重达门槛不代表单个家族达门槛，因此7个弱父归属/冲突点用叉号（J2、T5）。缺点形不能推断Hilbert空间无态；图不声称完备多重态识别。【B；[P01]、[P04]】

| 一级分支 | ε(N5) | ε(N10) | 当前窗口趋势 |
|---|---:|---:|---|
| φ,L1− | +0.08873335 | +0.09578212 | 没明显缩小 |
| J,L1− | +0.02233859 | +0.05865420 | 增大 |
| J,L2+ | −0.20846507 | −0.06925360 | 绝对值缩小 |
| T14,L1+ | +0.03760737 | +0.08072598 | 增大 |

四分支各6点，最低单父权重≥0.9980895；端点已直接从诊断CSV核对。趋势不同，有限N不严格整数；不能从6点直接决定N∞是否整数。图点是原始本征态能量，不是family span中P像子空间能量期望。【A/B；[P05]、[P01]】

“盲”的准确含义：此次绘图不拿论文谱点或论文标签回填状态，程序未读发表谱/OPE表；历史操作者接触过论文，因此只能称程序性盲、不能称严格人员盲。ΔJ=2与stress≈3是定标输入，不能作为独立CFT支持点。论文Fig4/5/8/9用于学习分面、编码与参照线，而不是提供本图数值；后续CPT分析及论文3位表重拟合必须单独标post-blind。【B；[P01]、[P02]、[B14]、[F04]】

scienceplots_v4是展示层精修：STIX、双编码尺寸、主谱/辅助缺陷分开；源数据未变。现存QA记录主PDF178×69mm、字体嵌入、RGB TIFF原生601dpi；配色金色需轮廓辅助、灰度有近似对，所以不是完整色觉无障碍认证，也未指定最终期刊技术验收。本文未重新做图片视觉验收。【B；[P03]、[P06]】

## 7. 建议后续顺序与可复用入口

1. **先关闭展示口径**：对stress输出新增明确 `lambda_fixed_component_canonical_I`、`f_appendix_C`、可选 `f_tableIII_matching_only`，按用途修订Fig9c/TableIII；冻结旧版保留溯源。无需重算矩阵元，不得给主λ_iso再乘2。待明确目标实际bootstrap block后再认证高自旋桥。【D→B；[B04]】
2. **保留现有可靠有限N数据，补独立输入而非择拟合逼近bootstrap**：在实际根误差范围测∂f_SSS/∂g；补各N root receipts、J/stress parity、近邻分支连续性；测独立detuning响应与HF/中心差分以区分求根停止误差、running与算符污染。【C/D；[B17]】
3. **约束物理模型**：补 singlet spin0/2/4身份及Δ、S/□S/stress/高primary的vacuum overlap、分离归一化分子分母；C_S作为三S插入通道共享且带相关误差的独立测量。没有这些输入不再释放更多幂、分母和walking参数。【C/D；[B14]、[B15]】
4. **外推扩展按原协议重锁版本**：增加认证尺寸/路线时重新冻结输入，保持abs与有号区别，保留不可靠/信息不足分类；O042的跨插入路线系统误差须另外评估。通过5%不是宣告CFT存在。【C/D；[E02]—[E04]】
5. **图表复用保持版本铭牌**：家族展示标v0.3.3 N5–10；外推标v0.3.4 N≤11；原始/理论参考/论文表值/条件fit明确分列。新增图的审美改进不能改变数据身份与误差口径。【B；[P01]、[E01]】

| 工作 | 可复用脚本/输入（均是现存文件；未在本轮运行） | 输出/依赖边界 |
|---|---|---|
| 群论与52行因子表 | verify_group_normalization.py（历史目录）；make_conversion_tables.py（历史目录）；reviewed CSV（历史目录） | 脚本含外部D盘crossing路径；复用先确认源文件和hash、block约定 |
| 独立群论/符号crosscheck | cross_derive.py（历史目录）；convert_fs_to_boot.py（历史目录） | 输入release必须显式选，不混v0.3.0/1/2/3 |
| 解析自由标定 | verify_free_analytic_calibration.py（历史目录）；free_calibration_independent_review.py（历史目录） | 保存JSON [B06]—[B08]；数值free仅诊断 |
| CPT与SSS审计 | cpt_reanalysis.py（历史目录）；cpt_descendant_measurement.py（历史目录）；audit_sss_extrapolation.py（历史目录） | v0.3.0冻结源、后裔测量JSON、谱指数代理；不以bootstrap选模型 |
| N≤11外推完整链 | prepare_inputs.py（历史目录） → systematic_analysis.py（历史目录） + free_power.py（历史目录） → prepare_result_tables.py（历史目录） → build_result_workbook.mjs（历史目录） | [E01]输入、[E02]协议、[E03]最终结果；`results_partial.json`不是最终替代品 |
| 外推验证 | independent_final_review.py（历史目录）；profile_envelope_correction_checks.py（历史目录）；verify_delivery.py（历史目录） | 与已锁定SHA同时保存；修改协议需新版本 |
| 盲家族图 | make_figure.py（历史目录）；make_scienceplots_polished.py（历史目录） | 首图仅需data三CSV快照+numpy/matplotlib；精修另需SciencePlots及scientific-visualization路径，`--skill-dir`可配置 |

## 8. 绝对证据索引

链接目标均为本地绝对路径。A类本轮检查结果已在各节明确，未将B类历史报告冒充本轮重跑结果。

[B01]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/group_normalization_derivation.md>
[B02]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/group_normalization_checks.json>
[B03]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/comprehensive_review_report.json>
[B04]: <E:/CodeXFiles/fuzzy sphere计算事务/review/normalization_consistency_20261023/REPORT.md>
[B05]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/conversion_analysis.json>
[B06]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/free_analytic_calibration.json>
[B07]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/free_calibration_review.json>
[B08]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/free_calibration_audit.json>
[B09]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/output/FS_bootstrap_numerical_free_ratio_comparison.csv>
[B10]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/cpt_reanalysis.json>
[B11]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/crosscheck_claude_20261021/CROSSCHECK_REPORT.md>
[B12]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/crosscheck_claude_20261021/README_v0.3.1.md>
[B13]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/sss_extrapolation_audit.json>
[B14]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/cpt_theory_recommendation.md>
[B15]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/cpt_scientific_review.md>
[B16]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/cpt_descendant_measurement.json>
[B17]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/tuning_root_definition_audit.md>
[F01]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/output/Delta_v_S_T_N5_N12_fit_comparison_data.json>
[F02]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/fit_delta_v_four_free_parameters.json>
[F03]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/fit_delta_S_four_free_parameters.json>
[F04]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/output/Paper2023_v_S_T_N5_N10_reanalysis_data.json>
[F05]: <E:/CodeXFiles/fuzzy sphere计算事务/bootstrap_bridge_20261021/internal/paper2023_source_review.json>
[E01]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/inputs.json>
[E02]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/protocol.json>
[E03]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/analysis.json>
[E04]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/REVIEW.md>
[E05]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/prepare_inputs.py>
[E06]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/independent_final_review.json>
[E07]: <E:/CodeXFiles/fuzzy sphere计算事务/Nle11_systematic_extrapolation_20261023/delivery_checks.json>
[P01]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/README_图解与图注.md>
[P02]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/data/SOURCE_RECEIPT.json>
[P03]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/scienceplots_v4/README_精修说明与图注.md>
[P04]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/output/source_data.csv>
[P05]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/output/first_descendant_diagnostics.csv>
[P06]: <E:/CodeXFiles/fuzzy sphere计算事务/paper_style_blind_figure_20261023/scienceplots_v4/QA.json>


---

# t4／内部 rank-4 算符实验支线审计

日期：2026-10-23。只读已有推导、JSON/CSV/TOML、Git状态；未重新求谱、拟合或提交作业。证据等级：**A**＝本轮直接读取结构化数据、源码/Git状态或核对哈希；**B**＝已有推导/复核报告与保存结果；**C**＝条件理论解释；**D**＝尚未认证。所有证据链接为本地绝对路径。

**适合总报表的结论**：已构造最小四体、八费米子纯 SO(5) 55 插入，并完成 N4–7 全基、N8–9 对称约化的多路线实现验证；新算符能测有限N的 t4t4t4 微观比值，但与既有 Q_G 插入存在明显路线差异。第二/第三插入的“消去 □t4”组合检验失败。此支线仍是实验研究，不能把内部群论纯度或约 7.2 的探索外推称为已认证 CFT OPE。【A/B/C；[T01]—[T07]】

## 1. 研究对象与精确构造

t4是内部 SO(5) 对称无迹 rank-4 表示55的候选空间标量；不是时空 spin4，也不是应力张量。仓库 Casimir为半标准规范：V5、T14、t4_55分别 C2=2、5、14。固定轴实际为 Γ²，味段为(1,3)/(2,4)；文中抽象 e5 不表示仓库Γ⁵。【B；[T01]】

同一个轨道的数守恒算符代数为 `6·1⊕4·5⊕3·10⊕14`（维数70），无55；完整Fock End虽然另含4、16，同样无55。因此同点无导数构造不成立。STT4最高权要求至少8个旋量，故最少四体。此处“局域”是模糊球面的团簇插入构造，不应误写为同轨道无导数八费米子项。【B；[T01]】

设轨道数N、s=(N−1)/2，最高两个轨道u=s、v=s−1。四创造粒子的14表示在最高可能角动量

\[
J=4s-2=2N-4
\]

恰有一份；4s和4s−1的味空间均不含14。取归一化五矢量配对

\[
B_a^\dagger(m)=\frac{1}{2\sqrt2}(\Gamma_a\Omega)_{\alpha\beta}
c^\dagger_{m\alpha}c^\dagger_{m\beta},\quad
C^\dagger_{A,JJ}=E^A_{ab}B_a^\dagger(u)B_b^\dagger(v),
\]

其中 `Tr(E^A E^B)=δ_AB`，`<empty|C_A C_B†|empty>=δ_AB`。这里empty是四粒子构造的Fock真空，与半填充物理真空0不同。任意M由归一化L−递推生成，闭式/多项式生成法已相互核对。【B；[T01]、[T02]】

在SO(4)分解14=9⊕4⊕1上，纯55耦合权重为 `(1,−6,15)/(3√42)`。轨道平均算符为

\[
O_{\rm av}=\frac{1}{(2J+1)3\sqrt{42}}\sum_{M=-J}^{J}
\left(\sum_{\mu=1}^{9}C^\dagger_{\mu,JM}C_{\mu,JM}
-6\sum_{i=1}^{4}C^\dagger_{i,JM}C_{i,JM}
+15C^\dagger_{0,JM}C_{0,JM}\right).
\]

它是厄米、数守恒、内部纯55且轨道标量。对外态L=0才有 `⟨a|O_pole|b⟩=⟨a|O_M0|b⟩=⟨a|O_av|b⟩=⟨a|O_sum|b⟩/(2J+1)`；不能把北极/南北对称算符在整个Hilbert空间都当成与O_av相等。M0 Gram需要保留不同外态的交叉内积，不能只存每列范数。【B；[T01]】

trace张量约定下固定轴缩并为

\[
c_{224}=5/\sqrt{42},\qquad c_{442}=7/(6\sqrt5),\qquad
c_{444}=20/(9\sqrt{42})=\sqrt{200/1701}.
\]

`224=ttt4`、`442=t4t4t`、`444=t4t4t4`。令`z4=<4_raw|O|0>`、Z4=|z4|，配准a4=sign(z4)与T相位，则

\[
\lambda^{(O)}_{444}=\frac{\langle4_{raw}|O|4_{raw}\rangle}{Z_4c_{444}},\quad
\lambda^{(O)}_{224}=\frac{\langle T_{raw}|O|T_{raw}\rangle}{Z_4c_{224}},\quad
\lambda^{(O)}_{442}=\frac{a_4a_T\langle4_{raw}|O|T_{raw}\rangle}{Z_4c_{442}}.
\]

本支线这些λ是**trace系数**，不是近期盲管线的unitary-CG λ_iso。算符整体正倍数在Z归一化后抵消；场相位、不同路线相位不能随意抹去。t4反号改变224、444，不改变442。【B；[T01]】

## 2. 已完成验证与有限N结果

### 阶段0：代数与四粒子团簇

`verification.json`明确scope仅stage0、无多体Hamiltonian。精确门槛包括14投影秩、创造算符正交、SO(4)标量、算符Casimir14、厄米、零迹、HS范数1、STF范数/无迹、三个trace缩并、Γ构造匹配、256态局域PH偶性（含收缩项）。导出14个北极创造分量共40个非零项，北极八费米子算符展开148项；`north_operator.csv`的系数存为真实系数乘3√42。N4–7四粒子梯形Gram最大误差2.34e−15，多项式vs降低递推最大差3.34e−16。这些不能单独充当半填充多体验证。【A/B；[T01]、[T02]】

### 阶段1：N4–7全基与独立Tcc参考

本机FuzzifiED四味Fock基，固定2N粒子、Lz=0及两个SO(4) Cartan零权，未用Tcc分段生成新矩阵元；同N/g运行未修改Tcc作独立参考。五态(0,S,φ,T14,t4)经H/L²/SO(5)/SO(4)纯化及残差检查，独立PH后处理得到(+,+,−,+,+)。最大同g参考差3.18e−12，状态残差1.32e−11，PH残差9.84e−12，禁戒零元/Z4为3.84e−13；pole直接法vsGram为1.41e−15、pole vsM0为1.22e−14，厄米性1.31e−15。【A/B；[T03]、[T04]】

### 阶段1b：N8–9扩展

南北对称插入与四个Z2约化在N4–7复现全基约1e−11；N8/9约化维数166031/1856838，N9记录约28min、86.0GB。N8/9真空能、Q_G通道等与Tcc约1e−12量级相符。N9收据明确φ不在该约化扇区，vvt来自Tcc/stage1，不能宣称N9 vvt也由此扇区独立提取。保存作业记录为4055；本轮未重新查询集群。【A/B；[T05]、[T06]】

| N | λ444(O) | λ444(O)/f_vvt | λ224(O)/λ224(Q) | λ442(O)/λ442(Q)−1 |
|---|---:|---:|---:|---:|
| 4 | 51.9191 | 47.1362 | 13.2897 | −13.274% |
| 5 | 32.0522 | 28.3066 | 6.0948 | −11.451% |
| 6 | 24.3568 | 21.1522 | 4.0593 | −10.080% |
| 7 | 20.3724 | 17.4949 | 3.1485 | −9.005% |
| 8 | 18.001 | 15.336 | 2.64 | −8.1% |
| 9 | 16.4666 | 13.946 | 2.3293 | −7.439% |

N4–7数值直接来自receipt/CSV，N8来自阶段1b表，N9的λ444、两路线λ224/λ442直接核对TOML。N4运动学饱和且O44=c444，使λ444=1/Z4，不适合直接当渐近尺寸点。路线差异不是统一漏乘因子，且Q_G也不是精确CFT真值。已有检查有力支持实现自洽；“具体污染机制已唯一定位”并未随之成立。【A/B/C；[T03]—[T06]】

## 3. 阶段1c组合检验失败，是重要研究结果

增加O02、O12：把团簇配对移至s−i、s−j，仍用内部55权重并作南北对称化。它们内部表示相同，但不得继承O01最高J唯一团簇证明；原DERIVATION已经说明不是任意两个轨道都有J=4s−2。保存结果N6–9，历史作业4056；N9约28min、75.1GB。N5窗口缺第二个C2=14,L0态，因此从N6起做组合诊断。【A/B；[T01]、[T07]、[T08]】

报告把最低55 L0称t4，第二个称D，并引用“另一次N11 KK判为□t4”；这不是在本支线每个N对D独立做K/P认证。理想归一化P²后裔假设给

\[
K=\sqrt{\Delta_4(2\Delta_4-1)/3},\quad
\|P^2t_4\|^2=12\Delta_4(2\Delta_4-1).
\]

N9本地JSON：Δ4=3.8850036663、ΔD=6.0261939006，间距2.1411902343；K=2.9609403522。O01/O02/O12的`Z_D/Z4`仅0.932263/0.950947/0.600620；Q路线的相关比值0.242880，而纯后裔预测0.630895。不能把这些偏差全部无条件归为单一□t4 Wilson系数：还包含有限N态、后裔关系、插入与高态混合的条件解释。【A/C/D；[T07]、[T09]】

两算符组合强制`Z_D/Z4=K`，三算符再强制对第三个55态重叠为0。N9结果：

| 插入 | z_rel（两算符） | λ224 |
|---|---:|---:|
| O01+O02 | −0.0092955 | −58.3172 |
| O01+O12 | 0.1405076 | 6.15181 |
| O02+O12 | 0.1484234 | 2.15141 |
| 三算符 | 组合系数约(49127,−30119,−1801) | 277.5916 |
| Q参考路线 | — | 1.259691 |

组合抵消主态重叠并放大残余高态；满足一个理想后裔比值没有改善路线一致性。D相位反号也不能恢复稳定结果。**“已构造改进纯主场插入”“□污染已消除”均不能成立。**【A/B/C；[T07]、[T09]】

历史比值修正为 `λ444_corr=λ444(X)·λ224(Q)/λ224(X)`，依赖同径向幂污染对两个对角元产生共同倍数的假设。N9三插入修正后 `/f_vvt`为5.987/5.317/4.911，仍有约20%插入差异。阶段1c列出的线性外推为7.54/6.90/6.52，二次为7.26/7.20/7.05，并概括“7.2±0.3”；阶段1b另给7.2±0.5且指出更大系统风险未包含。这些误差只反映选定插入/形状的离散，未涵盖不成立的共同污染假设、未认证的D身份及更高修正，**不可作为已测连续极限或完整误差条**。N6–9四点二次拟合仅1残差自由度，也不满足10/23 N≤11系统外推的主窗口条件。【B/C/D；[T05]、[T07]、[T12]】

## 4. 10/15 bootstrap 桥的历史身份与可保留公式

旧 `bootstrap_normalization_20261015/COMPARISON.md`针对四外部VSTT4，以β_vvt为分母；另一旧VST4设置以β_vvs为分母，二者不能直接比较。其trace到β公式

\[
\beta_{abc}=f_{abc}\frac{\|K_{abc}\|_F}{(d_a d_b d_c)^{1/4}}
\]

与10/23采用物理两点δ、unitary-CG的公式相容，因为 `λ_iso(ab→c)=f_abc ||K||/sqrt(d_c)`。**旧报告把δ/√d称为bootstrap分量两点度量，是规范重写的历史表述，不应覆盖最新“物理外场两点δ，crossing张量归一化另列”的说明。** 本支线均为时空标量，不含stress自旋归一化，不能把这里的因子外推到φφstress。【B；[T10]、[T11]、[T12]】

历史对特定VSTT4生成器记录的trace比值→β比值因子：ttt4为0.841355712511、t4t4t为0.520416499867、t4t4t4为0.321375282875、t4t4s为1.155987114791。完整不变量范数平方分别55、1001/24、17875/567、55，须与单个固定轴c224/c442/c444区分。保存验证称与独立STF分量及调和投影吻合，三腿+singlet相位为正；本轮没有重读外部crossing源码或重跑此验证。【A/B；[T10]、[T11]】

这些是历史指定任务的标量约定换算，不代表其bootstrap坐标收敛：N5–11表输入为用户提供的五位小数比值；旧种子和frozen VST来自不同设置，乘一个svv/vvt只构造初值，不能拼成同一个物理解。t4场相位未认证的旧绝对值项转换后仍是模长。任何同通道规范因子同时乘O/Q两路线，不能消除2–13倍的路线差异。近期stress额外√2争议、符号版本与主λ_iso应以10/23审计为准，不能把10/15表整体称“当前已统一规范”。【B/D；[T10]、[T12]】

## 5. 实验分支状态、可复用内容与下一步

本轮只读Git实查：worktree位于 Tcc_t4_operator（历史目录），当前分支`test/t4-operator-derivation`，HEAD `408b1a6`；前三提交为`362a523`（阶段0）、`a6a33fd`（阶段1）、`408b1a6`（桥）。`git branch --contains HEAD`只列该实验分支。阶段1b/1c报告、脚本、结果目录仍全部untracked。这直接证明**现存1b/1c成果尚未进入该仓库提交历史**；阶段0/1/桥虽已提交实验分支，也没有由本次检查获得已合入生产发布的证据。不得清理该worktree时丢失这些未跟踪研究资产。【A；本轮Git读数，来源目录[T00]】

本轮按receipt规定“UTF-8文本、CRLF→LF”重算6项SHA均匹配：`stage1_fullbasis.jl`、`stage1_audit.jl`、`stage1_tcc_reference.jl`、`north_operator.csv`、`north_creators.csv`、`local_env/Manifest.toml`。环境记录Julia1.11.7、FuzzifiED2.0.1、KrylovKit0.10.4；并未在本轮重新运行。【A；[T04]】

可复用入口：阶段0的 `verify_derivation.py`和两个north CSV；阶段1的fullbasis/audit/Tcc参考脚本与receipt；阶段1b的 `stage1b_reduced.jl`、`local_results_1b`；阶段1c的 `stage1c_combo.jl`、`analyze_1c.py`、`local_results_1c`；历史桥的 `verify_bridge.py`与`bridge_verification.json`。均在下方绝对来源目录内。没有证据表明生产分段接口已具备所需的不同外态交叉Gram，不能把实验实现说成已投产优化。【A/B；[T00]、[T01]、[T05]、[T07]】

建议先保存并版本化未跟踪成果、明确trace/λ_iso/β输出字段；然后独立核查每N最低55与D的K/P身份、能量展宽和相位，测多个高态重叠及组合条件数。再决定改善插入或接入Tcc分段。扩大N不是自动解决病态组合的方法；报告中的“N10约2200万维/需1.5TB”是10/15阶段规划估计，不是已执行N10任务或当前资源需求保证。保留比值修正为探索图，不纳入受控连续极限主表。【B/C/D；[T01]、[T05]、[T07]】

## 绝对来源

[T00]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015>
[T01]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/DERIVATION.md>
[T02]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/verification.json>
[T03]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/STAGE1_RESULTS.md>
[T04]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/stage1_receipt.json>
[T05]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/STAGE1B_RESULTS.md>
[T06]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/local_results_1b/N9/stage1b_report.toml>
[T07]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/STAGE1C_RESULTS.md>
[T08]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/local_results_1c/N9/stage1c_report.toml>
[T09]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/local_results_1c/N9/analysis_s0.json>
[T10]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/bootstrap_normalization_20261015/COMPARISON.md>
[T11]: <E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/bootstrap_normalization_20261015/bridge_verification.json>
[T12]: <E:/CodeXFiles/fuzzy sphere计算事务/research_reports_20261023/audit/bridge_extrap_evidence.md>

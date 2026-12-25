# O(5) vector · 六味模型 · AI 详尽交接

资料基线：2026-10-23；整理完成：2026-10-24（Asia/Shanghai）。文档版本：research-register/1.0。
本文件由主代理综合本地原始报告与 Astra 6 high 证据审计形成；只整理既有研究，不代表新执行物理计算或实时集群查询。

本分支人类报告（历史目录） · AI 总交接（历史目录） · 证据哈希清单（历史目录）

## 接手目标与结论边界

六味5⊕1、Ne=N，H=D−U1G+h1F，与DQCP不同。先从integration_20261013读取固定点N4–10数据及快照；它的生产状态截止10/09，不能写成10/23实时状态。逐N调参及N10 KK未完成；不要从DQCP迁移文件补空。

证据等级以各审计开头的定义为准：直接读到结果/源码与重跑数值计算是两件事；有保存态、solver 完成、有限窗完整、物理身份与连续极限分别报告。后续任务的实际执行范围由用户授权确定，本报告中的建议不会自行触发新作业。

下文嵌入可独立阅读的详细审计，保留公式、来源、模型/扫描方案、版本、失败、复跑入口与待办。原始绝对路径优先；若复制到别的设备，请先映射项目根目录。

# O(5) vector、Ising 与 xy 命名边界审计

审计日期：2026-10-23。只读本地材料，不联网、不查询集群、不提交或更改计算。本文件是主报表/AI 交接的证据底稿。

## 0. 结论与证据等级

- **ordinary O(5) 六味 vector model 是独立实算物理模型**：固定耦合 N4–10 低能谱；N4–9 历史诊断外推；N6–8 历史 Fitzpatrick/KK；原生 N8 exact-L 与有限窗 KK；新版 N10 L0–2 及 L3 neutral；N10 raw OPE；逐 N 有界保护谱调优。
- **Ising 是独立实算模型，同时承担后端工程基准**：N6 smoke、N18 两种 h/对称性、N22 不加 PH 与 PH-even 求谱完成。`Zhou_v0.0.1` 实际为 Ising，不能按 Zhou 名称归入 DQCP。
- **没有本次材料支持的独立 XY 自旋模型**。`analysis/xy_*` 是 Tcc SO(5) 广义三点函数 X/Y 流水线，不能列为第三个独立模型。
- O5 当前物理结果仍不等于受控连续极限 CFT 认证。固定点含历史外部非保护维数目标；逐 N 调优不完整；高 singlet 身份及 N10 KK 不完整。

证据分级：A=本次读到实际结果/源码，或重新核对静态文件一致性；B=本地提取的历史集群快照、没有重读远程二进制；C=历史报告/汇总，没有同级原始结果；D=计划、候选或未完成。A 也不等于本次重跑数值计算。此次没有运行求谱、反序列化大型 checkpoint 或复算物理结果。

适用目录及其父目录未发现 AGENTS.md。跳过 .git、runtime/depot/deps 与临时大目录；初次文件名盘点碰到不可读 tmp 子目录，后续未读取其内容，不影响已列来源。

## 1. O5 模型合同（必须与 SO5 DQCP 分开）

N=Norb=Ne，轨道 s=(N−1)/2，球面 R²=N；每轨道六个费米味，内部表示 5⊕1。Hilbert 空间 Λ^N(V_s⊗(5⊕1))，总维数 C(6N,N)。允许同轨道不同味同时占据。这里 O(5) 内部阶数始终为 5，N 是系统大小。

权基 `(v+e1,v−e1,v+e2,v−e2,v0,s0)`，Cartan 荷 Q1、Q2 为对应 ± 味占据差，p=Nvector mod 2 为内部 O(5) 中心反演；不是空间反演、PH 或总费米数奇偶。

Hamiltonian：

\[
H(U_1,h_1)=D-U_1G+h_1F,\quad F=N_{s0},\quad(U_1,h_1)=(0.197,-0.0985).
\]

固定正规序与球面规范的系数：

\[
u_0={N\over2\pi(2N-1)},\quad v_0=-{N-1\over4\pi(2N-1)},\quad v_1={N-1\over4\pi(2N-3)},\quad q={N-1\over4\pi N}.
\]

准确代码定义：`D=GetDenIntTerms(N,6,[u0/2])+GetPolTerms(N,6)/(4π)`；`G=Σ_M GetDenIntTerms(N,6,[v0/2,v1/2],M)−q GetPolTerms(N,6,diag(1,1,1,1,1,5))`，M 为源码的 vector_matrices；`F=GetPolTerms(N,6,diag(0,0,0,0,0,1))`。保留正规序一体收缩，不可随意当常数删去。

A 级源码：model_222.jl（历史目录），build_model 第187行起；模型系数逐算符串重构验证不以多体能量拟合。

物理与推导总入口：O5_vector_model_物理分解与计算优化记录_20261012.md（历史目录）。

三段 A=(+e1,−e1)、B=(+e2,−e2)、C=(v0,s0) 生产路径固定 `(L,Q1,Q2,p)` 后解析低态 C2，**并未实现任意 SO(5) irrep 的直接生产预分块**。C2(a,b)=[a(a+3)+b(b+1)]/2，(a,b) 为正交最高权而非 Dynkin 标签；1/5/10/14/55 的 C2 分别为0/2/3/5/14。零权块不是 singlet，高表示 C2 可简并。

对比 DQCP：后者四味 Spin(5) spinor、Ne=2N，Hamiltonian/规范另有合同。O5 迁移包中若出现 `model_id=so5_dqcp_sp4_half_filled` 的 N9/N10 projected OPE，不属于 O5。

## 2. O5 的可用主数据与本次复核

最实用、可追溯的成果入口：

O5_vector_model_本地结果整合_20261013.md（历史目录）

同目录有 `integrated_results.json`、`source_manifest.csv`、`validation.json`、`sources/` 和 `build_integration.py` / `write_report.py`。2026-10-23 本次按 source_manifest 重新算 sources 中全部 38 个 SHA256，**38/38 一致**。该包原有 60 项交叉核对记录为通过；本次没有重跑其完整提取脚本。快照完整性不证明物理正确性或远程 checkpoint 仍可用。

**截止口径：生产状态为 2026-10-09 本地快照；10/12 是说明/取消记录，10/13 是整合日期。** 此次指定 O5 路径中未找到更晚生产状态材料。不能写成“10/23 集群仍运行”。

### 2.1 固定耦合低能维数

以下为 Appendix-B full target-informed 能标；不同能标必须单列。源表：fixed_coupling_dimensions.csv（历史目录）。N4–9 恢复自不可变历史结果快照，N10 来自另一个归档固定点。

| N | Δφ | ΔS | ΔT2 | ΔJ | Δstress | ΔT4 |
|---:|---:|---:|---:|---:|---:|---:|
|4|0.523367621|1.47353950|1.23029041|2.17082143|2.91251633|3.14609785|
|5|0.519757119|1.50565571|1.21558825|2.13083150|2.94106598|3.09074110|
|6|0.518836844|1.53342941|1.20839477|2.10368253|2.95156730|3.05536682|
|7|0.519145691|1.55672415|1.20495279|2.08431574|2.95666969|3.03149381|
|8|0.520066098|1.57616754|1.20358374|2.07001505|2.95964913|3.01479379|
|9|0.521302363|1.59245602|1.20343740|2.05918120|2.96158297|3.00282925|
|10|0.522701236|1.60619526|1.20404539|2.05081233|2.96291049|2.99413035|

stress 能标 α=3/(ET−E0)，current 能标 α=2/(EJ−E0)；相应强制值不能作为独立验证。N10 stress 尺度 Δφ=0.529244373、ΔS=1.62630150、ΔT2=1.21911755。新版旧版同能标比较在1e−8内一致。

N4–9 历史 `Δ∞+b/N` full 能标截距为 φ0.517701989、S1.68167972、T2 1.17852705、J1.96939874、stress3.00443282、T4 2.88499030；N10 未被加入此旧拟合。φ 改用 stress/current 能标截距为0.5166126212/0.5236993708。窗口/能标/模型漂移不是统计置信区间。证据：同目录 `historical_extrapolations.csv`，及 `sources\s_8e48a319f1ac065c.md`。

### 2.2 新版 N10 状态及质量

A：n10_acceptance.json（历史目录） 明确 `status=passed`、`critical_cft_accepted=false`、`full_SO5_irrep_preblocking=false`。619436维 L0 中性块，两种 BlockLanczos 配置最低12能量最大差4.32987e−15；最大串行 H 残差8.49398e−11，正交误差约8e−14。最低能量0.4568843854135656。峰值RSS7.327938GiB、墙钟1413.5598s只对应这一限定流程。

N10 三种维数：固定 M/Cartan/p 为94,887,906；exact-L0 neutral 为619,436；纯SO5 singlet L0精确重数4,582。最后一个是计数，不是已完成的生产后端。

B：results_status_20261009.json（历史目录） 与 status_snapshot_20261009.json（历史目录）；提取表 modern_block_status.csv（历史目录）：

| N10 块 | 维数 | 求谱/标记 | 验收态数 |
|---|---:|---|---:|
|L0 neutral|619436|complete/complete|38|
|L0 vector|523672|complete/complete|36|
|L0 tensor|330514|complete/complete|31|
|L1 neutral|1830788|complete/complete|36|
|L1 vector|1551109|complete/complete|30|
|L1 tensor|975731|complete/complete|35|
|L2 neutral|2978358|complete/complete|36|
|L2 vector|2521210|complete/complete|31|
|L2 tensor|1587134|complete/complete|32|
|L3 neutral|4012990|complete/complete|36|
|L3 vector|3398958|complete/标记快照时running|0|
|L3 tensor|未知|无结果|0|

L3 neutral 最大H/C2残差为5.73691e−11/5.99830e−9。L3 vector 的35条保存能量、34态 closed_window 不等于已验收标签。高L求谱峰值达到144.11GiB，不能引用7.33GiB当整批峰值。初始3077批次L3超时；3117为续算。需保留失败消耗与成功结果两个状态。

N10 raw 主要态能量：φ0.479095533、S0.525136452、T2 0.508047895、J0.544029568、stress0.582787362。固定点派生保护谱 α=23.4852495992、Q=0.0502274579，并非完成调优的新N10耦合点。对应表 `fixed_point_protected_derived.csv`。

### 2.3 OPE 与 KK 边界

本模型局域插入 `O+=(Σm(c†+e1 c_s+c†s c_−e1))/(N√(4π))`，`Z=<φ|O+|0>`，幅值 `|λφφS|=|<φ|O+|S>/Z|`；bootstrap T2 幅值是 `|<T2|O+|φ>/Z|/√2`。这与其他模型/规范不直接混合。

|N|abs(λφφS)|bootstrap abs(λφφT2)|证据范围|
|---:|---:|---:|---|
|4|0.245221568|0.795614732|v006 raw|
|5|0.262242218|0.819444231|历史原始CSV|
|6|0.275394203|0.834660604|历史原始CSV|
|7|0.285980361|0.845220233|历史原始CSV|
|8|0.294733826|0.852986035|历史汇总；S另由native验证|
|9|0.302117601|0.858947641|历史汇总，未找到原generator|
|10|0.308445928|0.863678213|v006 raw，无KK|

证据：OPE_magnitudes.csv（历史目录）；规范源码 observables_222.jl（历史目录） 和 `ope_contract.md`。N10 高 singlet 原始比值0.0050615527433、0.0192208413965不是认证S′初级态OPE。

历史可用 KK 拟合为 N6/N7 final、N8 anchor96，rank3，条件数2.87972/3.20629/3.54324，约1e−15拟合残差；S′投影候选 Δ=3.5096661/3.54761416/3.58337694，幅值0.0113675997/0.0130178223/0.0143990739。N6 推荐 delta4.5 有限窗基线而非旧4.2；N8 cold/warm anchor64 拟合拒绝，不能并入结果。

KK_finite_N_diagnostics.csv（历史目录） 同时保留局部门 `release_gate=true` 与高层 `physical_accepted/cutoff_verified/extrapolation_accepted=false`：并不矛盾。N8 native 投影保留4个singlet方向中的3个；raw与improved两套投影各自最高保留方向的H残差约0.009201/0.008517，不是高精度H本征态。窗口4.5→5.0没有新增状态，不能算真正扩窗稳定性证据。native 原始summary快照：同目录 `sources\s_e7a680125cd80c61.toml`。

N9 center_reference 的 S′ Δ3.4663217852、幅值0.01557208044只属C级历史候选；current 生成元规范，原generator缺失。N10完整普通O5 generator/KK没有本地完成证据；旧迁移中的DQCP N10不能补此缺口。

## 3. O5 调参、优化与分支去重

### 3.1 调参方案

历史固定点(0.197,−0.0985)源于N6/N7 target-informed网格；不等于N10独立临界点。

旧 common 3×3 grid：U1={0.192,0.197,0.202}、h1={−0.101,−0.0985,−0.096}；N6/N7 9-snapshot affine RB，41×41 RB surface，N8/N9 exact-only。另有N6/N8三共同候选 λ=1选(0.157,−0.085)、联合改善9.144%；λ=2改选(0.162,−0.085)。不能混成逐N独立调参。

v007 主评分：e=(EJ−E0,ET−E0,Edφ−Eφ,EdS−ES,EdT2−ET2,Eddφ−Eφ)，t=(2,3,1,1,1,2)，w=t⁻²；α=Σwet/Σwe²，Q=sqrt(mean((αe/t−1)²))。主目标不输入非保护φ/S/T2，但后裔身份仍是低能候选假设。9通道10态；需完整低窗、C2及跨耦合重叠验收。

搜索盒 U1∈[0.12,0.22]、h1∈[−0.115,−0.07]；三起点；步长从(0.01,0.005)降至(0.0025,0.00125)，首轮每N至多27点。

|N|最佳已观察(U1,h1)|Qprotected|点数|截止快照口径|
|---:|---|---:|---:|---|
|5|(0.1295,−0.0775)|0.0390296741|27|预算用完，非收敛|
|6|(0.1445,−0.08125)|0.0426201717|24|达到预设坐标分辨率|
|7|(0.152,−0.08375)|0.0453223411|20|达到预设坐标分辨率|
|8|(0.157,−0.085)|0.0465031610|14|达到预设坐标分辨率|
|9|(0.157,−0.085)|0.0468558288|10|当时还在细化|
|10|无完整评分点|—|0|3125后取消|

3126外推也取消，无完成的N5–10最优轨迹/外推。不能把网格分辨率、求谱残差、窗口漂移当统计误差。N8辅助full cost由0.05706473变0.06577181，保护目标变好不保证全部物理量变好。

证据：objective.py（历史目录）、`fit_driver.py`、`status_snapshot_20261009.json`、`worker_validation\validation_summary.toml`（明确 correctness only）；取消依据为10/12物理分解记录。重用 `worker.jl` 的D/G/F分量缓存与实际basis/frame哈希，禁止只按相同参数认定向量坐标相同。

### 3.2 现代版本的有效范围

|路径（均在 E:\CodeXFiles\fuzzy sphere计算优化 下）|有效用途|不能声称|
|---|---|---|
|o5_v0.0.1|N4/N6直接(L,R,p) creator/Gram原型，24块计数验证|通用N10 irrep生产后端|
|o5_v0.0.2|2+2+2 exact-L、prepared作用、H规范|大块完整R预分块|
|o5_v0.0.3|扩规模与剪枝瓶颈研究|该版已出N10谱|
|o5_v0.0.4|首次N10最低12态、并行/剪枝|7.33GiB代表高L全任务|
|o5_v0.0.5|N10全谱计数/执行合同|全谱已求出|
|o5_v0.0.6|低L串行阶段、C2、raw OPE|已有KK、完整L3|
|o5_locked_tuning_20261005|Locked与双Block比较、共同候选|Locked有加速或完整简并保证|
|o5_v0.0.7|逐N调参、身份跟踪、分数界、外推代码|全部尺寸/外推已完成|
|gc_o5|D/G/F/C2装配分配/GC/逐位比较脚本|独立物理结果或生产分支|

最关键的工程实测：同N6 284维块 prepared matvec 14.205ms→0.198ms、求12态6.236s→0.131s、流程7.580s→1.169s；进程RSS866.82→865.06MiB基本不变。低维直接22维singlet流式/Wick减内存但比稀疏态法慢约6.7倍。Locked对照约1.99×/1.17×耗时，无加速。相同问题/谱窗/硬件/容差才可比较。

来源：RESULTS.md（历史目录）；`o5_v0.0.1\optimized_20261002\RESULTS_20261002.md`；`o5_locked_tuning_20261005\RESULTS.md`；`gc_o5\prof.jl`。

N10全谱仅合同：总Hilbert75,394,027,566；L0–41；12488个Cartan/p块、2037个irrep重数块，最大重数296123。不能把全维数计数与低能谱混淆。证据：README.md（历史目录） 与10/12记录。

研究辅助目录不算新生产结果：`analysis\o5_migration_research_20260927\REPORT.md`明确是迁移调研/计数；`analysis\o5_derivation_20261001\pair_algebra_verification.json`通过阈值3e−12的代数测试；`analysis\o5_algorithm_rethink_20261002\julia_pseudopotential_verification.json`确认GetDenIntTerms的输入赝势是pair本征值的一半，N4/N6系数重构误差≤2.8e−16。这些可复用为合同回归检查。

### 3.3 历史分支及有效/弃用口径

历史树不重新导入开发；保留只读证据和指定数学实现。完整来源：

O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md（历史目录）

MIGRATION_MANIFEST.md（历史目录）

后者记录13个archive/o5 refs及bundle、1184个产物和824个WIP快照；这些是9/14迁移记录，此次未重新执行git fsck或整个归档哈希。9/14审计中的“unborn仓库”是当时状态，不能写为现状。

|历史tip/名|证据价值及处置|
|---|---|
|ac27cbe published-scale|六味模型基线、N4–7扫描；名字不代表已发表O5数值认证|
|f662663 paper-scale|N4–9共同耦合/诊断外推，保留数据基准|
|6cf69dc rbm-pilot|后半转DQCP；排除为O5 RBM来源|
|84e4050 fitzpatrick-improvement|O5生成元/KK主要历史来源|
|66be72f n10-coarse-point-fix|调度/merge合同，不是新物理算法|
|ddc7ea6 n67-numerical-optimization 与 row-owner-spmv|同一tip/同一工作；保留phase benchmark，不重复计成果|
|c8f83d4 n10-optimized-continuation|早于最终grouped优化，不能称最终优化全集|
|fd11b62 n10-research-cluster-resume|运维恢复/telemetry|
|64e817c rbm-common-coupling|N6 snapshots+SVD+holdout；不是新论文certified-greedy|
|469eb7e 2d-common-coupling|二维测试盒与bridge物理判据|
|6a43364 kk-exactl-integration|N4/N6 exact-L hybrid；非完全native N6 KK|
|7e0a637 fuzzy-sphere-extensions|N6 delta4.5 KK/ExactL正确性oracle；拒作干净主线父分支|

N6历史job1466报告online13.927×、约6.96 query摊平，但原cluster_results在整合归档中缺失，C级；另一multisector原JSON `validation_pass=false`。native N8四角rank24残差5.887e−6未达精度；enriched11训练点rank66在6个holdout最大9.60457e−10通过，仅限这6点。证据：RBM_validation_scope.csv（历史目录） 与 `sources\s_f792e16ef6c70131.md`。



---

## 5. xy目录为什么不是XY模型

源码 xy_extract.jl（历史目录） 开头明确“general three-point coefficients”，调用Tcc，SO(4) singlet扇区，SO(5)表示1/5/14/30/55、Gamma2密度、O_S、Q_G和KK threshold0.25。不是XY自旋Hamiltonian。

manifest.toml（历史目录）：Tcc0.2.7、commit232da369f399e6ec09574dc5f1a67df1e6352a6a、g0.8614354464649371，sA/sB扇区；`REPORT.txt`明确T=SO(5)内部14，而stress另列。

10/17历史总表620通道（565新协议+55旧窗），28538矩阵行，finite-N代理/KK候选而非全primary认证。10/19缺项快照16/17已完成及30993矩阵行仍是历史，主审计已发现后续10/20/10/23路径，应由最新Tcc/DQCP报表覆盖，不能写其现在仍未完成。证据：REPORT.txt（历史目录）、`scope_limits.json`、`pipeline\README.md`；SUBMISSION.md（历史目录）。

本段只用于防止误分类，不重复认领为O5六味或独立XY成果。

## 6. 给主报表和后续AI的最短复用顺序

1. 先读O5 integration_20261013主文及source_manifest；取CSV数值时保留normalization/method/source_id，不把重复核对行当独立样本。
2. 读model_222.jl和o5_v006 ope_contract；需要新版固定点低态时沿v006 checkpoint/receipt身份，不只从CSV回造坐标。
3. 调参沿v007 objective/worker/fit_driver；保留取消状态，不把extrapolate.py存在当作已经外推。
4. 旧KK按N6 delta4.5、N7final、N8anchor96分别使用；N9汇总降级、N10raw不改名projected。不要从迁移包里拾取四味DQCP补空白。
5. 性能或基底研究沿v001/v002/v004及独立计数/代数回归，不复用整条污染历史为新代码父线。gc_o5是研究工具。
6. Ising先读Zhou_v001 COMPARISON、run_ising源码、results TOML；再看ising_v001/v002工程适配，避免按目录名误归模型。
7. 本审计只新建此证据Markdown；没有修改任何模型、脚本、结果或作业。

---

## 工程与 GPU 交叉入口

六味 O5 的 GPU / RBM 验证与容量结果另见 工程 AI 文档（历史目录）。GPU 的00p,L0不是全扇区物理成果。
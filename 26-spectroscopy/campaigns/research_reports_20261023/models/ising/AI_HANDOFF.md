# Ising · SO3lver 复现 · AI 详尽交接

资料基线：2026-10-23；整理完成：2026-10-24（Asia/Shanghai）。文档版本：research-register/1.0。
本文件由主代理综合本地原始报告与 Astra 6 high 证据审计形成；只整理既有研究，不代表新执行物理计算或实时集群查询。

本分支人类报告（历史目录） · AI 总交接（历史目录） · 证据哈希清单（历史目录）

## 接手目标与结论边界

独立Ising物理模型，主要实际成果为N18对照及N22无PH/PH-even求谱。Zhou_v0.0.1目录包含Ising；不能按文件名归为DQCP。N22没有另算全空间H残差。后续物理分析需新增态标签、能标和多尺寸控制。

证据等级以各审计开头的定义为准：直接读到结果/源码与重跑数值计算是两件事；有保存态、solver 完成、有限窗完整、物理身份与连续极限分别报告。后续任务的实际执行范围由用户授权确定，本报告中的建议不会自行触发新作业。

下文嵌入可独立阅读的详细审计，保留公式、来源、模型/扫描方案、版本、失败、复跑入口与待办。原始绝对路径优先；若复制到别的设备，请先映射项目根目录。

## 4. Ising：模型、已完成结果、质量和复用

### 4.1 Hamiltonian与参数

主入口 **run_ising.jl（历史目录）**。两段各一味费米模式，Ne=N，s=(N−1)/2；固定总L=0、Ising-even（Z=0，段占据取偶数），另可选particle_hole_even投影。偶N才被此脚本接受。

\[
H_{phys}=4.75\,H_0+H_1-h(N_A-N_B),\qquad H_{solver}=H_{phys}-1000I.
\]

H0源码为CoupleDecomps([c†c,c†c],ConvPsPot(RecoupleAngMom(s,[2]))...)；H1为两段pair transfer `[c†c†,cc]`及反向，ConvPsPot(s,[0,−1/2])，再加两段各自 GetDenIntTerms(N,1,[0,1/2])。这是该基底规范下的精确可执行定义。V0=4.75,V1=1；比较h=3.153与3.16不能混为同一点。报表 physical_eigenvalues 已加回1000。

冻结FuzzifiED commit877d1403f97a7044645af48df5caa8cd0e211a8a v2.0.1，Julia1.11.7；Exact-L对照 FuzzySphereLDiag commit b40b0a8491f1a19e6ded91039a8630893356727b。版本依据 README.md（历史目录）、`COMPARISON.md`、`Manifest.cluster.toml`。这不是与后续Zhou DQCP同一物理模型。

### 4.2 实算结果（本次直接读TOML）

|N,h,PH|维数（PH前）|E0|E1|范围/证据|
|---|---:|---:|---:|---|
|6,3.153,none|8|−10.71453064250045|−2.527597152887779|smoke complete，8条全块能量|
|18,3.153,none|217548|−26.491495527279767|−21.733181844983505|Zhou与Exact-L两态交叉比较|
|18,3.16,even|217548|−26.608565382033703|−21.823362509657840|2812，同参数尺寸检查|
|22,3.16,none|20671144|−31.886263381257777|−27.559787897228944|2777，2态complete|
|22,3.16,even|20671144|−31.886263381257777|−27.559787897230080|2778，请求10，返回11态complete|

每一行A证据在 results（历史目录），分别为 `n6_smoke.toml`、`n18.toml`、`n18_h316_ph.toml`、`n22_no_ph.toml`、`n22_xeon_ph.toml`。PH-even第三态−21.34577357483829。

N18/3.153对Exact-L原版及target-partition的E0/E1差7.39e−13/1.59e−12；`exactl_n18_control.toml` 是同节点独立进程对照。N18/3.16的脚本相对残差为2.21062e−15、1.31906e−14，分母使用带−1000 shift的能量 max(1,|Esolver|)，不是physical能量归一化。N6 smoke约1e−16。

**N22没有另算全空间H残差**，run_ising明确只对N≤18做残差。N22的依据是求解器收敛、complete、exit0以及PH/无PH最低两能量相差0/1.14e−12；不能写成已逐态严验N22全窗/算符身份。

同h=3.16、同Ising/PH-even、L0：gap√N为N18 20.301896402462、N22 20.292968794773，相差约−0.044%。仅是两尺寸平滑性检查，不是连续外推，不足以确认激发态CFT身份。

### 4.3 资源与失败保留

2774首次N22 PH-even在完成20,671,144维H后构造独立PH projector时OOM；没有能量。Hamiltonian阶段峰值219.875GiB，不是最后峰值。2777无PH重试峰值219.936GiB、求谱427.240s；2778 Xeon PH-even峰值354.629GiB、求谱1726.544s、总墙钟1:51:56。

A证据：n22_failed_ph.toml（历史目录）、`n22_failed_ph.stderr.txt`、`n22-no-ph-rss-2777.txt`、`n22-xeon-ph-rss-2778.txt`（本次读到exit0、RSS371855304KiB、CPU1421%）。CPU1421%约14.21平均忙核；不可拿64分配核宣称全程满载。不同节点、PH、请求态数的比较不是硬件加速比。公开Hamiltonian内存口径也不同于全进程峰值。

### 4.4 Ising工程版本与剩余物理工作

IsingOptimized.jl（历史目录） 与 `scripts\benchmark_n18_64cores.jl`：target partition，无完整每线程输出向量。README历史N18/64核报告matvec59.96→50.51ms、ARPACK7.20→6.75s，buffer106.22→3.48MiB（注意是buffer而非进程RSS）。本目录未发现该次原始结果TOML；其数字是报告级。后续Zhou目录独立Exact-L control有原始TOML，timing不同不能强行择优拼接。

ParallelSector.jl（历史目录） 与 `scripts\benchmark_n18_v002.jl` 为Stage1并行建sector实现；本地docs为空，本审计未见对应完成结果，列实现/待验证，不声称有实测加速。

已做的是大尺寸复现与工程对照，没有本次范围内的Ising广泛h扫描、奇Ising扇区、完整低L谱组织、OPE、KK、临界点调优、受控多尺寸外推。N22 PH-even最低10请求/11返回不等于整个N22全谱。下一步若做物理需先明确对称扇区、态标签、残差及多尺寸能标合同；本次不触发重算。

---

## 证据与范围

以上主要为本轮直接读取本地结果TOML/源码（原审计A级）与历史报告（B/C级）。未连接远程、反序列化大波函数或重跑求谱。完整审计源为 o5_aux_evidence.md（历史目录）。
# Exact-L 求解路线：峰值内存、总耗时与 CFT/OPE/KK 完整性

日期：2026-09-19。审查对象：`kimi-ds-gemini`，HEAD a8d5c4c。本文是独立设计研究；没有改生产代码，没有运行大体系，也没有把历史文档的 PASS 或内存外推当作新测量。

## 结论及任务边界

按用户最新澄清，目标是**所需 CFT 谱与 OPE 系数、KK 投影分析，并保留 Exact-L 优化**，不是强制计算每个扇区的全部本征态。建议主路线为：

1. 保留 Exact-L 和已验证的角动量约化算符内核；进一步利用真正精确的味道对称性。
2. 对所需源态、目标态使用有重正交、厚重启、独立补种子的 block eigensolver；按谱簇、OPE、KK 的实际收敛增长窗口，不固定 `nev=12` 或“32个向量”。
3. 只保存需要的物理态及必要守卫，直接流式收缩 `V_target† O V_source`；不为少量物理态自动生成整个目标 irrep 的 W。
4. 若完整 W 在给定机器上仍经济可行，或要做很多参数点/很多算符，可保留 W 作为独立路线；这是总成本的交叉点问题。
5. N 更大时，直接构造 SO(3)×SO(5) 的 multiplicity basis 是结构性方向，但当前不是现成能力。它需要正确的耦合系数、重复表示标签、Fock 统计和算符约化实现。

这里“完整性”有三个不同层级：数学上等价的表示/投影，单个态与不变子空间的数值认证，以及所需谱窗没有漏态的证据。不能把最后一项偷换成残差很小。

## 当前代码真实接线

- `experiments/compressed_sector.jl:50` 实际调用旧 `solve_penalized_eigenspace(...,mu=2.0)`，不是新的 `solve_nullspace_projected`；64 行 `de.W' * W` 中 W 未定义。文件头声称生成/保存 W 已过时。
- `experiments/n8_pipeline.jl:168,209–217,244–257,375–378` 同时保留 complete 与 windowed 模式，compressed 默认 complete。需要显式配置新的物理需求，不能仅改 solver 名称。
- `docs/ds-branch-status-20260917.md:174–181` 记录过完整扇区需求及 N=8 的 209/363/724/371 态。用户本轮澄清允许针对所需物理量选择经验证的窗口，旧需求不再应强制执行；这些数字也不能外推为 N=10/11 的真实维度。
- `models/O5Vector/src/exact_l.jl:1262` 的 `reduced_matrix_elements(...,Ws,Wt)` 只要求行数匹配，不要求输入矩阵是**全部** irrep 的 W。因此可直接传入所需本征态 V_s、V_t，得到同一数学矩阵元。现有实现仍有 `n_target×rhs_block` 中间缓冲；父任务正独立研究分行收缩。
- 新 nullspace solver 的严重反例见 `../gemini_audit_20260919/solver_review.md`。本研究不把它作为可信底座。已有 `lowest_states` 的 block/Ritz 结构可作为项目内比较基线，但 `spectral_window` 的 guards 不是漏态的数学证明。

## 一、先把 KK 所需目标窗定义正确

本项目 `packages/FuzzySphereCore/src/conformal.jl:25–29` 定义

    K[t,s] = Lambda[t,s] * 1(E_t < E_s - atol).

所以对固定源集合 `E_s ≤ E_source_max`，只要**所有所需目标通道中能量低于 E_source_max−atol 的目标本征态完整**，更高能目标态对这一定义的 K 严格贡献为零。实际要给能量误差和边界簇留余量，不把数值上几乎简并的态硬切开。这比“目标全部谱”便宜，也比任意给目标再加几个态明确。

设已选源空间为 S，真实 lowering 映射为 B，目标保留投影为 P_T，则

    K_full² - K_kept² = B†(I-P_T)B ≥ 0.

漏目标行会系统性压低 K²，本来非零的模式可能被误判为 primary。已保留目标空间中的 Hamiltonian residual 或 Casimir residual 再小，也不能检测这种漏行。`conformal.jl:43–44` 已明确其 projection residual 不测缺失目标/窗截断。

实施门槛：

- 每个源窗要求的所有 target 通道均解到源能量上界，并保留完整边界簇和收敛的 guards。
- 独立增加目标窗口，比较整个 K²、阈值附近 eigenvalue 簇、保留子空间主角度和最终 OPE，而非只比较最低一个 K² 数值。
- 独立增加源窗，比较低能匹配态、KK 投影子空间、重新对角化后的 H residual 和最终 CFT/OPE。固定源窗的完整 target rows 不等于扩大源空间后结果不变。
- 拟合生成元使用的行和检查泄漏的行分开；额外行只做训练会掩盖泛化失败。
- 有可靠物理算符 action 时，额外计算遗漏空间范数。注意 `||(I-P_T) Lambda psi||` 包含**向上**跃迁；它不是本项目 lowering K 的截断误差，不能直接要求为零。要对真正 lowering 分量或其相应能量谱投影检查。

这些结论由当前代码的严格降能定义及线性代数直接推导，不依赖经验速度报告。

对于多个分量，令 `Kstack = vcat(sqrt(w_q)*K_q...)`，则 `K²=Kstack†Kstack`。当每个分量的所有允许目标通道均满足上述能量闭合条件，低能目标窗计算的 K² 与使用完整目标扇区的 K² **相对于同一个当前源窗精确相等**。数值实现再受能量/向量/矩阵元误差约束。不同源窗的 K² 维度不同，不应直接相减；应比较低能匹配态、提升到共同物理空间的低K投影子空间主角度、投影后谱及OPE等同一物理观测。

已执行 `kk_target_closure_example.jl`，直接include未改动的原 `conformal.jl`，8/8检查通过：源能量 `[2,4]`，目标 `[1,3,5]`，Lambda三行取 `[1,0]`、`[0,1]`、`[2,3]`。只取目标E=1时，K²特征值是 `[0,1]`，出现虚假零模；补齐所有E<4的目标行后为 `[1,1]`，与目标全谱完全相同，虽然E=5的Lambda矩阵元非零。日志为 `kk_target_closure_example.log`。这只是代数例证，**不是任何现场物理扇区的谱完整性或性能认证**。

## 二、三类保证必须分别记录

| 层级 | 可接受证据 | 不能冒充该证据的量 |
|---|---|---|
| 对称性/表示等价 | 正确量子数及规范；W†W=I；完整目标基；H 保持该子空间；算符 intertwining；小体系与原空间吻合 | 只看 C2 期望、仅几个正确低能值 |
| 数值本征态认证 | 逐态 `||Hv−Ev||`、`||(C−cI)v||`；Gram defect；退化簇整体 projector/subspace 比较；绝对误差预算 | 小投影矩阵残差、solver 内部宣称 converged |
| 所需窗完整性 | 独立计数/惯性/完整目标空间参考；或明确标注为数值证据的 block增宽、独立补种子、多起点、窗口增长与物理量稳定性 | 单起点找到 k 个态、仅guard、大量小 residual |

对于 Hermitian H，残差小保证附近有谱；它不说明没有更低的未发现态。一般 matrix-free 接口没有免费、确定的“无漏态”证书。若必须证明完整窗口，可在可承受的显式约化空间用惯性计数：`#eig(a,b)=n_-(H-bI)-n_-(H-aI)`，端点避开谱。SLEPc 的相应 spectrum slicing 需要支持惯性的直接因子分解，其 fill-in 内存可能破坏本任务目标，不应直接套在巨大 n 空间。[SLEPc spectral transformation / spectrum slicing](https://slepc.upv.es/release/documentation/manual/st.html)

完整目标 irrep 的维数 d 可以用经过验证的表示分解/特征标整数计数辅助认证。发现 d 个正交且纯净的目标向量才有全目标空间维数闭合的证据；滤波探针得到“约 d”不是整数计数。

## 三、全尺寸向量账本与主要算符次数

记 n 为 Exact-L + 已固定 Abelian labels 后的原坐标维数；d 为目标 irrep 在该坐标空间中的完整维数；k 为实际保留物理态和守卫总数；m 为活动搜索空间容量；b 为当前 block 宽度；ell 为单独保存的 locked vectors；p 为一次 Casimir 多项式滤波阶数；s 为每元素字节数（Float64 8，ComplexF64 16）。`N_H,N_C` 均按**向量等价 action**计数，不能把一次宽 block callback 记成一次单向量 action。算符装配/索引/线程私有区还要另外计入。

| 路线 | 主要驻留/峰值向量项 | 主要计算账本 | 适合情况/主要代价 |
|---|---|---|---|
| 完整 W + SubspaceAction | W 为 d 个 n 向量；H作用约2b个；迭代基在 d 维，约 d×m；提取 W 另有滤波/QR工作区 | W提取约 p×(d+过采样+探针) 次 C；每个约化H action为1次H及两次W映射 | d不大、W可承受、多个参数/算符共享W；不能忽略W提取成本 |
| 完整 W + 一次形成约化 H_a | 同上；可流式HW，只留n×b而非n×d第二份；另有每项d² | 每个H项约 d 次H；投影约O(nd²)；每参数点在d维解谱 | 多点扫描摊薄前处理；单参数可能不值得 |
| 小block受控投影 + 厚重启/locking | 若缓存 Q,HQ：`2m+ell+O(b)` 个 n 向量，另加不复用的输出/库工作区；不可把ell漏掉 | 约N_H次H；初始/补种子及修正滤波 `p×总滤波列数` 次C；正交成本随m、ell增长 | k≪d，单点/少数点，目标滤波次数可控制；更多重启可能更慢 |
| 不缓存全部HQ的重启 | 少约m个n向量，另保留必要Ritz/residual块 | 每次重启/重投影可能重算相关H images；次数取决于实现 | H便宜、内存紧；H非常贵时不一定合算 |
| LOBPCG 类block方法 | 典型X/P/R及其images约6b个n向量，再加locking/预条件/额外正交工作区；不是固定库总量 | 每轮约b次H；预条件action额外；依谱隙/预条件质量决定轮数 | 有便宜有效预条件器时值得比较；不能假定本项目已有 |
| 无重正交两遍Lanczos | 表面约k+3个n向量，外加最终投影/输出副本 | 约2m次H+验证；独立补种子/稳定重正交另算 | 回放机制可研究，但原实现不能覆盖简并/保证收敛，不能成为主生产捷径 |
| 直接SO(3)×SO(5) multiplicity basis | eigenvectors长度从n变为d；不必存n×d W；但耦合表/分块算符仍有成本 | 直接约化action成本需原型测量；没有统一“1次旧H”的换算 | 大N的结构性路线，开发投入高 |

表中是算法账本，不是已测 RSS。PRIMME 的 maxBasisSize 限制活动空间，maxBlockSize 限制block，hard locking把收敛向量移出活动空间而不是让其消失；外部正交约束也需要真实向量。其参数、统计计数和收敛callback可用于实现并测量这个账本。[PRIMME parameters](https://www.cs.wm.edu/~andreas/software/doc/appendix.html)

一个诚实的总时间模型是

    T_total = T_assembly + N_H*t_H + N_C*t_C
              + T_orthogonalization + T_Ritz + T_observables + T_IO.

`t_H,t_C` 必须在真实block宽度、线程数、稀疏结构和冷/热缓存下测量；不能恒定地用单向量耗时乘列数。尤其若H action在线重建昂贵矩阵元，缩小block引发更多重复装配可抵消全部内存收益。

## 四、小 block 主路线怎样做才不重犯旧错误

### 4.1 对称性过滤应当先于能量裁窗

在 `[H,C]=0` 且有**精确**谱投影 P 时，从P随机block出发，精确算术中的H-Krylov空间会保持目标扇区。这只保证扇区纯度，不保证包含每个能量简并方向。实践中采用经认证的近似投影，并监测纯度漂移；重启/补种子时再投影通常比每次H action都做高阶滤波便宜，但是否足够要由残差决定。

- target是给定权重空间中最小Casimir：可以用有可靠上谱界和gap的单侧Chebyshev filter。
- target位于谱内部：不能将 `C-cI` 当PSD。可滤 `(C-cI)^2` 的零空间（每阶需2次C action，谱宽/条件会改变），或使用覆盖两侧禁区的专门多项式/结构化最高权投影。
- 已知离散Casimir集合时，精确算术可构造 `P_c(C)=prod_{lambda!=c}(C-lambda I)/(c-lambda)`；这提供代数思路，但高阶乘积的数值病态和成本须验证，不能直接当稳定实现。
- `filter.jl:33–44` 的24步power iteration×1.25不是严格上界；如果漏掉最大特征方向，Chebyshev会在区间外放大。生产候选必须使用可验证解析/行和上界或有明确误差证据的谱界，并逐向量查完整Casimir residual。
- 更普适的 irrep 标识不能只依赖一个C2数；不同表示可能Casimir碰撞。最高权根算符的公共核、Cartan标签和必要的额外Casimir应纳入判据。singlet/vector的现有标签仍需小体系核对。

### 4.2 简并覆盖与重启

单种子在一个严格简并能量空间里最多提供一个方向；block起点最多提供b个。这不是用更长的同一个Krylov链能解决的。需要独立的投影补种子、相对于locked/active空间双重正交、边界簇整体保留和明确的rank检测。不能将SO(5) irrep维数直接当作同一最高权块内偶然能量简并度上界。

首选比较实现：PRIMME 的成熟block Davidson/GD+k/JD类方法与项目内修复后的block Rayleigh–Ritz；若使用SLEPc，官方Krylov–Schur在Hermitian情形为带完整重正交的thick-restart Lanczos，但当前默认是single-vector实现，不能把名称理解为block保证。[SLEPc Krylov–Schur](https://slepc.upv.es/release/manualpages/EPS/EPSKRYLOVSCHUR.html)

厚重启允许保留多条Ritz方向，减少丢弃已发现信息的重算；最优保留数依谱结构而变。原始工作明确讨论有限精度及重正交。[Wu & Simon, SIAM J. Matrix Anal. Appl. 22, 602–616 (2000)](https://epubs.siam.org/doi/10.1137/S0895479898334605)

block厚重启在大型壳模型中已有专门研究，适合近简并和较多目标态，但该论文的加速数不能移植为本项目承诺。[Shimizu et al., Comput. Phys. Commun. (2019)](https://arxiv.org/abs/1902.02064)

### 4.3 每次接受结果所需门禁

1. H作用/Hermiticity及完整Casimir residual经原空间action复核；`tol`必须实际参与停止/失败判据。
2. 去除大单位阵能量偏移后确定绝对能量误差预算。CFT `Delta=alpha(E-E0)` 的误差还包括E0和alpha，不以`|E|`大而放宽激发能精度。
3. 同一简并/近简并簇比较子空间，必要时在簇内同时对角化额外可交换量；OPE矩阵元需保持一致phase和basis约定。单个任意退化向量的系数不一定是不变量。
4. 窗口增长、独立起点/补种子和更宽block对所需CFT谱、OPE、KK给出一致结果；残差、Gram、簇rank与count都写入checkpoint。
5. 若无法建立count或充分数值证据，返回“未认证/需扩大”，不要打印PASS或静默补错误irrep。

## 五、OPE不要求保留整个 W，但要求正确的源/目标态

对于所需已认证态，矩阵元只需

    M = V_t† O V_s.

算符可以按源列块或目标行块生成后立即收缩，不必物化O，也不必形成所有压缩基底态。峰值主要是保留态 `n_s*k_s+n_t*k_t`、当前算符块与RHS缓冲。可以按sector pair调度并checkpoint物理态，避免四扇区全部同时常驻；这会增加IO，必须算入总时间。

如果只要有限OPE系数，可先加载相应目标block，用多个RHS复用昂贵的算符装配。若源block太小而重复生成相同矩阵元，将明显拖慢总时间；因此优先“算符块外层、所有当前RHS内层”，同时协调内存上限。

谱本征态收敛并不自动保证OPE比值可靠：分母小会放大误差，简并簇需要基底对齐；还应验证Wigner–Eckart、CG系数、磁量子数、算符归一化与相位。SO(3)约化与OPE测量结合已有直接的fuzzy-sphere官方实现参考。[FuzzifiED SO(3)lver tutorial](https://docs.fuzzified.world/so3lver/tutorial/)

若要验证漏权重，完整集合满足 `sum_t |<t|O|s>|² = ||P_relevant O|s>||²`。右侧必须投到同一组允许目标通道；否则非本任务通道和高能贡献会被错判为数值遗漏。这是按算符重要性发现窗口不足的辅助证据，不能单独证明所有低能态无遗漏（某些漏态可能对该O恰好dark）。

## 六、完整 W / 全谱何时反而是更合算方案

若d较小、需要较多k、反复扫描耦合或大量OPE/生成元，则完整W提取一次后，形成 `h_a=W†H_aW` 及全部所需 `o_ts=W_t†O_tsW_s`，可以释放巨大W，只在d维解谱和变换矩阵元。这种摊销可能比每参数点投影block迭代更快。交叉点应比较完整测得的前处理、每点迭代、观测收缩和IO，不能只看一轮ED。

如果用户以后要求完整d态：显式同时返回所有原空间本征向量本身就要`s*n*d`字节；小block/locking无法消除该输出量。磁盘分块可降低RAM，但需要外存正交/deflation或重建，时间可能增加。只需约化矩阵和物理观测时则可以避免全部原空间输出，保存d维系数与可靠的embedding表示即可。

稀疏最高权raising map的QR/nullspace不保证核基稀疏；即使输入极稀疏，显式W和QR fill-in也可能很大。它值得小原型比较，但不能直接写成“无W且不增加时间”。


## 优先复用：DQCP已有离散对称性压缩，而非先重建SO(5)基底

当前可以优先恢复、核验的构件在 `models/SO5DQCP/src/SO5DQCP.jl:29–49` 的 `compact_isometry`、`symmetry.jl:90–151` 的 `OrbitIsometry` 和 `action.jl:158–215` 的 `CompactAction`。它们按有限群channel orbit保存局部系数块，不建立全局 `n_full×n_compact` 稠密W。`CompactAction`实现精确的 `U† H U` lift/action/restrict。

旧 `experiments/n8_pipeline.jl:99–105` 已按物理通道选字符：

- neutral通道：`C=(-1)^L, X1=+1, X2=+1, X=+1`；
- vector通道：`C=-(-1)^L, X1=X2=nothing, X=-1`，且所用电荷为q1=q2=1。

这里 `C=P*Ry`，M=0处物理particle-hole parity满足 `P=C*(-1)^L`，不是直接把C等同P。X1/X2要求各自电荷为零，X要求q1=q2；现有接口对此有显式检查。新 `solve_dqcp_sector` 在67行直接构造未压缩 `BlockAction`，78行用s.dim长度种子，绕过了这一现成约化。

因此DQCP优先候选应是 **Exact-L + 合法compact字符空间 + 可靠block solver + 该空间内Casimir认证**，其开发风险通常小于新SO(5) multiplicity basis。Casimir可通过 `U† C2 U` 作用；流式Gram也可由lift后的小block计算，勿因此一次物化全n×m的lift副本。旧pipeline的 `IsometryAction(so5_casimir(s),U)` 提供了已有接线参照；仍需确认action dispatch与workspace隔离。

必须确认所需CFT态、OPE插入和KK所有target通道落在哪些字符扇区。一个合法字符扇区不等于包含用户所需全部物理态：若插入具有非平凡字符，目标应满足对应选择规则；若有多个允许字符或非一维表示成分，就逐扇区覆盖或扩大表示，不能一律选“+”。对每个实际选中的U需检查 `U†U=I`、`HU-U(U†HU)`、Casimir兼容性、离散生成元本征字符和目标间的矩形算符约定。父任务报告已有小N测试支持H/C2兼容；本子任务未独立重复，不能延伸成所有N/全部字符已通过。

内存账本必须拆开。令n_c为compact维数，n_f为未压缩Exact-L维数；缓存Q/HQ的搜索基约为 `s*n_c*(2m+ell+O(b))`。但现有 `CompactAction` 仍保存两个n_f向量（174行input/output）、各orbit工作缓冲，并调用原 `BlockAction`（205行）；原channel blocks、收缩scratch和layout缓冲继续常驻。总量还包括局部U系数块 `sum_orbit size(q)`。因此节省的首先是**搜索基和保留态**，不是全部矩阵内存；每次H action仍需原维度运算及额外lift/restrict，不能预先承诺单次matvec更快。compact的建设时间与local orbit矩阵最大规模也要测量。

建议先恢复同一旧物理通道下的compact与uncompact对照，并对齐完全相同的所需谱/OPE/KK；测得n_c、真实峰值和总时间后，才判断是否还需要昂贵的SO(5)全irrep W提取。对O5Vector没有同一套DQCP有限群构件的直接复用证明，不能机械搬用字符约定。
## 七、直接 multiplicity basis：真正消除 n×d 的结构性路线

在固定其他守恒量并保留正确统计的Hilbert空间中，可写

    H_space = direct_sum_(L,lambda) M_(L,lambda) tensor V_L tensor V_lambda,
    H_scalar = direct_sum_(L,lambda) h_(L,lambda) tensor I tensor I.

精确SO(3)和SO(5)标量H只需作用在multiplicity空间M。直接构造这种基底可把迭代向量长度变为d，不必先在n维空间形成稠密W。张量插入则用reduced matrix elements及CG/recoupling连接不同块。

需要实际完成的工作：分段局部不可约分解；含重复表示的耦合路径；与Exact-L共存的SO(3)×SO(5)标记；费米/玻色统计和parity；H各项及OPE/生成元的reduced operators；完整整数dimension counts；小N与现有原坐标结果的intertwining和矩阵元对照。不能把有限个态“C2测一下标签”当成构造了该基底。

SO(5)的通用reduced coupling coefficients可以通过Racah infinitesimal-generator方法构造，有明确的原始研究；这支持方向的数学可行性，不提供本项目现成的实现或速度上界。[Caprio, Sviratcheva & McCoy, J. Math. Phys. 51, 093518 (2010)](https://arxiv.org/abs/1006.2875)

另一个SO(5)>SO(3)球谐/CG程序针对核集体模型的表示族，不应无检查地套到本项目全部Fock irreps。[Caprio, Rowe & Welsh (2009)](https://arxiv.org/abs/0902.0020)

短期适合作为独立原型，不应阻塞已有Exact-L + 可靠block路线恢复物理输出。也不应把换为DMRG等受截断近似路线当作“同一完整物理计算的纯优化”。

## 八、最小且有判别力的下一步实验

不直接上N=11；先在能完成参考解的相同小体系/同扇区/同物理目标，比较：

- 完整W路线、投影block+厚重启路线，以及可行时的直接最高权/约化基底原型。
- 先固定精度/所需窗口/OPE/KK门槛，后调m、b和保留数。记录真实工作区峰值、N_H/N_C、重启/补种子次数、正交耗时、算符装配重复次数和总时间。
- 对每个候选同时验证：谱与簇重数、完整C residual、原空间H residual、目标窗口增加、源窗口增加、OPE和KK子空间稳定性。
- 以“通过同一物理门槛的总耗时与峰值内存”选择Pareto候选；不以较少输出态、较松残差或未计IO的运行赢得比较。
- 复数支持必须通过；实数化只有在验证同一物理表示下虚部确为零/有合法酉变换后才可启用。

首个决定性的性能量不是一个固定block宽度，而是：在真实action下，省去完整W所减少的 `n*d` 与额外Casimir过滤/重启成本之间的交叉点，以及KK/OPE收敛实际需要的k。没有这些测量，不能承诺峰值降低同时总时间不增长。


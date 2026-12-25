# Tcc / XY / blindpd 物理与程序审计

审计日期：2026-10-22（北京时间）。结论：发现 **6 项仍存在的缺陷**，以及 **2 项仍留在旧合并脚本中、已由生产修正版处理的归一化错误**。没有据此发现 Hamiltonian、Casimir 奇偶修正或基本宇称实现错误；小 N 的独立算符检查支持这些部分的正确性。上述正面结果不构成所有 N、所有态及连续极限的全空间证明。

本次没有修改冻结源码、生产输入或历史结果，没有提交/停止 Slurm 作业。反例、重放和证据均另存于本目录。`binary_fixture/` 中的二进制文件是故意改动的测试副本，不能作为物理输入。

## 1. 最需要处理的三项

1. 盲分析有 **360 个实际进入外推的数据点**来自未完整覆盖目标态的收缩，涉及 **126 条 half 曲线**；它们不能称为 exact。
2. `xy_half_extend.jl` 和 `xy_half_resume.jl` 的 KK 阶段不能安全重启：已有边/投影的保存路径会触发拒绝覆盖错误。
3. 半整数 OPE 边的缓存身份缺少 g 和真实本征窗口 SHA：同目录换 g、态数不变时，可以复用旧矩阵元。

## 2. 仍存在的缺陷

### A1 — P1：部分目标子空间收缩进入 exact 曲线，缺少算符误差控制

位置：ope_exact.py:261（原路径 `ope_exact.py:261`）、run.py:243（原路径 `run.py:243`）。

`recontract_stageb` 使用生产目标模式组成的矩阵 T，计算

\[
c=T^Tz,\qquad \widehat M=c^T M_{\rm prod},\qquad r^2=1-c^Tc.
\]

这只得到 `<P_T z|O|x>`。完整矩阵元还包含 `<(1-P_T)z|O|x>`。代码虽然将 `r² > 1e-8` 标为 `partial_span_truncated`，`run.py` 仍接受 `r² <= 0.05`，随后将数据放入 `half_exact_blind_vectors` 外推；函数参数 `publish_resid` 本身没有在函数内实施门控。

复查已冻结、输出 SHA 全部通过的 v0.3.1 数据：

| 指标 | 数值 |
|---|---:|
| `publishable=True` 且 `r²>1e-8` 的行 | 473 |
| 其中 half / 11ext | 360 / 113 |
| 实际被当前扇区优先级选入曲线的点 | 360，全部为 half |
| 受影响的 half 曲线族 | 126 |
| 最大 `r²` | 0.0489252750624344 |
| 对应缺失态范数 `sqrt(r²)` | 0.2211905853838142 |

113 条 11ext 行虽然被标为可发布，当前优先级选择并未把它们选成外推点；不能把 473 行都算成实际进入外推。

具体例子：N10，`30|L0|P-1|b1 -> 30|L0|P-1|b2`，singlet 插入，`lambda_blind=0.624211…`，目标缺失权重为上述最大值。

**物理影响：** 4.9% 的态权重缺失不是 4.9% 的矩阵元误差；22.1% 的态范数缺失也不是矩阵元的相对误差上界。需要算符 image norm 才能给出绝对误差界，例如

\[
|M-\widehat M|\leq\|(1-P_T)z\|\,\|(1-P_T)O|x\rangle\|.
\]

审计反例取 `T=e1`、`z=(sqrt(.96), .2)`、`O|x>=(1,1000)`：通过当前 0.05 门槛，却得到 0.979796 而真值为 200.979796。

**修复：** 对 exact 曲线要求目标完全位于已保存子空间；否则仅作为截断诊断，并传播可信绝对误差。若保留现有 blind 目标态，最直接的补算是导出 raw-target × production-source 边后重新收缩。

证据：全部可发布截断行（原路径 `published_partial_span_rows.csv`）、实际选入曲线的截断点（原路径 `selected_partial_span_rows.csv`）、evidence.json（原路径 `evidence.json`）。现有生产模式回归仅测试保存子空间，不能检验窗外缺失项，因此回归通过不排除此问题。

### A2 — P1：两份 Stage B 脚本的 KK 检查点不具备重启复用分支

位置：xy_half_extend.jl:258（原路径 `xy_half_extend.jl:258`）、xy_half_resume.jl:288（原路径 `xy_half_resume.jl:288`）；保存函数见 runner.jl:7（原路径 `runner.jl:7`）。

两份脚本的 raw-window 部分可以复用，但 KK 循环直接计算并调用 `_atomic_save` 保存边，随后同样直接保存投影。实际 `_atomic_save` 明确执行 `ispath(path) && error("refusing to overwrite …")`。只要已有一条 KK 边，中断后再次执行就会在第一个已有路径报错；这也可能在报错前重复执行昂贵的 matvec。边和投影两个层次都需要处理。

已调用生产源码中的真实保存函数复现拒绝覆盖。只读清单还确认指定 N11 continuation 输出已有 L0–L3 投影检查点；这是目录快照，不是作业实时状态或物理验收声明。

**修复：** 在计算前加载、校验并复用匹配的 KK 边和投影。身份应包含源/目标窗口 SHA、源列集合、生成元系数/标定 SHA、算符源码及阈值。身份不匹配时保留现场并使用新输出根，不应简单强制覆盖。

### A3 — P1：半整数 OPE 边缓存不绑定 g 和本征向量

位置：ope3.jl:418（原路径 `ope3.jl:418`）、ope3.jl:440（原路径 `ope3.jl:440`）、ope3.jl:135（原路径 `ope3.jl:135`）。

`_ope3_half!` 的 eig 缓存会检查 `w.g == g`；但边的 `W0h.sha/Tw.sha` 只由 segment SHA、L 和态数构造。边身份既没有 g，也没有 eig 检查点 SHA 或真实列 SHA。改变 g 后，eig 窗口可以正确重算，但如果态数不变，`_ope3_edge` 仍认为旧边身份匹配并直接返回旧矩阵元。反向边也受影响，其共轭关系仍可自洽，不能靠该检查发现换 g 后的数据混用。

用真实 `_ope3_edge` 的缓存命中分支已复现：替换传入的向量后仍返回先前缓存的值 11。没有据此认定历史生产目录已经发生换 g 污染。

**修复：** 使用实际 eig 检查点 SHA/列 SHA，并绑定 N、g、phi 源列、算符定义和代码版本。另一个旧入口 ope.jl:60（原路径 `ope.jl:60`） 的 `_half_block!` 更早就直接复用任何已有 eig，亦需绑定输入身份。

### A4 — P1：流水线只检查本阶段输出，不检查上游输入变化

位置：pipeline.jl:74（原路径 `pipeline.jl:74`）、pipeline.jl:201（原路径 `pipeline.jl:201`）。

阶段 digest 来自配置；跳过判断检查本阶段的输出 inventory，却没有绑定 spectrum/targets/calibration 等上游产物的内容 SHA。外部 segment checkpoint 也只以路径进入配置 digest。因此上游内容在相同路径改变，或者强制重跑上游得到新窗口后，下游只要自身旧输出未变，仍可被标记为 `STAGE_SKIP … done`。

已在临时目录调用真实 `run_pipeline` 复现：更换 `blocks/` 下上游内容，KK 阶段仍打印 `STAGE_SKIP kk`，旧 projection 原样保留。该反例检验跳过逻辑，不是假定生产上游文件已损坏。

**修复：** 每阶段绑定直接依赖的输入产物 digest；上游输出改变时自动失效下游。`g="tuned"` 还应绑定解析后的数值 g / selected_g 内容，不能只依赖字符串配置。当前 inventory 对检查点读取的是 `sha256.txt`，不会在跳过阶段读取 payload；不能把 `done` 当成重新完成内容验收的证据。

### A5 — P2：盲分析输入清单没有覆盖真正参与计算的全部文件

位置：io.py:47（原路径 `io.py:47`）、io.py:60（原路径 `io.py:60`）、ope_exact.py:37（原路径 `ope_exact.py:37`）、run.py:338（原路径 `run.py:338`）。

`SizeData.input_hashes` 只记录 `meta.json` 和 `parity.csv`；读取 KK/OPE 二进制时主要检查长度，没有验证相应文件的内容 hash。最终 manifest 额外记录 OPE metadata 与生产 CSV，但没有直接记录全部边二进制、ope3.toml/coverage_run.toml 及 Stage B 输入集合。补查确认，导出 metadata 已含 `bin_sha256`，因此主要缺陷是加载端没有执行已有的 hash 验证，而不是导出端完全没有提供二进制校验信息。

在隔离副本中，将一个 KK `.bin` 的首个 float64 增加 0.125、保持文件大小不变，`SizeData.edge_arrays` 正常接受，计算所得 M 随之改变，而它记录的 `input_hashes` 完全不变。

**影响：** 这是输入追溯和损坏检测缺口，不是发现官方文件被篡改。输出冻结 SHA 仍能检测输出后改动，但不能替代输入内容绑定。

**修复：** 加载时验证导出清单中已有的每个 `.bin` SHA；对缺少该字段的旧导出拒绝使用或补建收据。最终输入 manifest 覆盖所有实际读取的 physics、Stage B 和 operator 数据，并在运行开始/结束检查一致性。

### A6 — P2：跨副本 `groupby.first()` 拼出不存在的状态记录

位置：run.py:101（原路径 `run.py:101`）。

这里先按分类优先级排序，再 `groupby(...).first()`。pandas 的 `first()` 按列取第一个非空值，不是取第一条完整记录。选中的 primary 行本来没有 descendant parent，其 parent 字段却会从下一条 descendant 副本填入。

在 v0.3.1 原结果及独立重放中均找到一个实例：N5、35 表示、L1、Delta=6.12420397819652，`cls=primary`，却带有 `parent_phys_id=N5:C6:L1:P-1:4.540777`；跨副本分类本身为 `descendant|primary`。输出保留了 conflict 标志，但主记录和 parent 已经来自不同源行。

**修复：** 用 `groupby(...).head(1)` 或按选中索引取完整行；分类冲突单独保留，不能通过逐列填空合成一个状态。证据：aggregate_chimera_rows.csv（原路径 `aggregate_chimera_rows.csv`）。

## 3. 旧脚本仍有、生产修正版已处理的错误

### H1 — P1：half 对角 singlet 漏减真空项

位置：merge_analyze.py:164（原路径 `merge_analyze.py:164`）。

旧脚本把 `diag` 定义为 `sector != 'half'` 且标签相同、rank0，导致 half 对角态永远不减 `<O_S>_vac`。归一化态在 half 扇区同样满足 identity overlap=1，真空扣除不能因扇区而消失。

用实际 N5 数据 `half_KK_C2_5_P1_m1` 验证：旧脚本 me=47.85167105632908，正确扣除后 me=-0.9363816713793938，相差恰为 `<O_S>_vac=48.788052727708475`。两个实现都返回 `normalization_status='ok'`，所以仅检查 status 无法发现旧错误。

生产修正版 ope.py:136（原路径 `ope.py:136`） 默认已执行 half 对角真空扣除。不要用旧合并脚本重新生成生产结果。

### H2 — P1：对角 tensor 用 CG 幅值构造有符号不变量

位置：merge_analyze.py:175（原路径 `merge_analyze.py:175`）。

旧脚本对角 T 路线直接把 me 当 signed，并除以正的 CG 幅值；但部分 SO(4) 分量的 CG 为负。例如 `14 × 14 -> 14` 的 `s1_s1` 分量为 `-1/(3sqrt(3))`。同一正的不变量在这个分量上给出负 me，除以幅值会把结果变成负的不变量。

同一测试矩阵元 me=该 signed CG、Z_T=1：旧脚本 lambda_iso=-1，按几何证书归一化的生产修正版为 +1。旧脚本随后按 channel/route 跨扇区选点，可能把分量符号混入跨 N 序列。

生产修正版 ope.py:168（原路径 `ope.py:168`） 已读取 signed CG 证书，并把未知符号/重数不明的情况隔离。当前盲分析使用的已支持对角 tensor 行也取到了对应 signed CG；没有发现 H2 在这些当前行中再次触发。

旧脚本还会根据跨 SO(4) 扇区 covariance 将 odd-rank tensor 标为 validated（第378行）。这种内部群检查不能独立认证时空/PH 算符。生产修正版已全局限制 odd tensor 物理发布，盲分析也保留了这一限制；本次没有把 odd-rank pairing 符号单独判定为已获全面物理认证。

## 4. 两项潜在问题，未作为当前结果已受影响的发现计数

- blindpd/ope.py:46（原路径 `ope.py:46`） 的能量匹配没有歧义门控。两个同量子数候选 Delta=1 和 1.0000001，对中点 1.00000005 会把第一个标成 `exact_mode`。该 fallback 自身标注为 energy matching；v3 的 half exact 路线不依赖它生成上述126条曲线。应增加唯一性/向量证据，避免将误差容差内的能量匹配叫作态相等。
- unblind.py:51（原路径 `unblind.py:51`） 会把 `nonprimary_no_family_coverage` / `nonprimary_partial_family_coverage` 当作论文 D 的 `agree`。非 primary 不等于已经识别出 descendant family。当前重放中没有找到走此分支而被算 agree 的 D 行，故属于潜在判据问题，不应从本次 agreement 计数中擅自扣除。

## 5. 通过的独立检查

### 版本和边界

- 集群用户列出的7个 Tcc 源文件及3个 XY 脚本共10个文件，SHA256 与对应本地副本全部一致。完整 SHA 见 evidence.json（原路径 `evidence.json`）。
- 上述10个 Julia 文件通过 Julia 1.11.7 语法解析。
- v0.3.1 已冻结结果的全部 output manifest hash 通过；没有把输出后改动误当作代码缺陷。

### 独立算符代数，而非仅与旧结果互相比较

在生产 Julia 环境下，对 N4 和 N5 同时检查了奇、偶两种轨道数：

| 检查 | 最大系数误差 |
|---|---:|
| 分段 Casimir 展开 vs 直接四味 Sp(2) Casimir | 2.22e-16 |
| 分段 density Hamiltonian vs 四味直接构造 | 4.44e-16 |
| 分段 pairing Hamiltonian vs 四味直接构造 | 2.22e-16 |
| QG Fierz 展开 vs 四味密度直接构造 | 2.17e-18 |

这支持 `model.jl` 和 `so5_c2_density_phase.jl` 的核心系数及偶 N 符号修正，亦支持 rank0 tensor 的定义。见 [physics_probes.jl](physics_probes.jl)、physics_probes.log（原路径 `physics_probes.log`）。

对 N4/N5、整数(0,0)和half扇区、L0/L1，随机向量验证 P²=1、[P,H]=0、[P,C2]=0，误差均小于7e-15；segment PH 子空间闭合最大残差约1.1e-14。phi 的 rank0/rank1 分量也满足相应 PH 变换，最大残差约5.1e-16。见 [parity_probes.jl](parity_probes.jl)、parity_probes.log（原路径 `parity_probes.log`）。这不是全空间本征态 parity purity 的大 N 验收。

### 生产与分析回归

- 生产修正版 `test_ope_corrections.py`：42项测试通过。
- blindpd `test_units.py` 通过。
- 独立重算 N5–10 共909个 KK channel：最大相对 K² 本征值差5.33e-15，guarded source ID 差异0。见 kk_regression.json（原路径 `kk_regression.json`）。
- 完整 `blind_v3.json` 独立重放通过；整数 OPE 回归匹配14951/14951行，最大相对矩阵元幅值差2.79e-11。
- 重放得到697条曲线，与原v0.3.1按完整curve key一一对应；外推截距最大绝对差约1.08e-12。**这是可复现性检查，不会把 A1 的截断收缩变成精确结果。**

### 论文对照只在 unblind 阶段进行

参照原文[附录C的两点/三点函数定义及表III](https://arxiv.org/html/2306.16435)，确认对照必须区分内部 SO(5) CG 和时空归一化约定。使用当前 `unblind.py` 对重放结果得到四个核心有限尺寸外推：T=1.23854、J=0.773219、S=0.238955、stress=0.123638。它们与论文对应值接近，但不能替代对全部通道的独立物理验收，也不能据此排除缓存和截断缺陷。

## 6. 处理顺序

1. 保留已完成的大矩阵元与窗口检查点；先停止把 A1 的截断行作为 exact 发布，重建受影响126条曲线的状态和误差。
2. 在新版本脚本中补齐 Stage B 的检查点复用、半整数边的真实身份绑定及流水线依赖失效逻辑。无需因为这些控制流问题直接重算全部本征谱。
3. 对受影响的 half 目标，优先补 raw-target OPE 边，使已有 blind 向量可以完整收缩；再比较当前截断值的实际偏移。
4. 修正跨副本汇总，并补齐输入文件清单。旧合并脚本应只作为历史审计入口；正式输出继续使用含 signed CG 和 vacuum subtraction 的生产修正版。

本次交付是审计和可复现证据，尚未实施上述生产修复。发现的缓存/依赖缺陷有明确触发条件，但本次没有证据说明官方历史谱已经被这些条件污染；A1 和 A6 则已在现有结果中实际触发。

## 7. 本地复查入口

- [audit.py](audit.py)：实际数据检查、旧/新归一化对照、输入二进制改动反例，写入 evidence.json（原路径 `evidence.json`）。
- [julia_probes.jl](julia_probes.jl)：真实保存函数、真实边缓存及真实流水线跳过分支的微型反例；日志（原路径 `julia_probes.log`）。
- blind_replay/MANIFEST.json（原路径 `blind_replay/MANIFEST.json`）：独立重放的输入/代码/输出清单。
- unblind_replay/UNBLIND_SUMMARY.json（原路径 `unblind_replay/UNBLIND_SUMMARY.json`）：与论文对照，和 blind 重放目录分开保存。

Python使用本机 bundled runtime（有numpy/pandas），所有复查输入均按用户指定位置读取。新的重放需要使用新的空输出目录；不要覆盖冻结结果目录。

## 8. 补充：与另一份 v0.3.0 审计的版本区别

用户随后提供了 [N≤11 审计报告](../../../analysis/code_audit_Nle11_20261022/REPORT.md)。本报告最初读取的磁盘源码和重放对象已经是 **blindpd v0.3.1**，没有独立从 v0.3.0 源码定位其三项历史错误。本文 H1/H2 是旧 `merge_analyze.py` 的另两项错误，不能算作发现了该报告 B1/B2/B3。

现已逐项核对当前源码及 [v0.3.1 变更记录](../../../analysis/blind_pd_pipeline/docs/CHANGES_v0.3.1.md)：

- B1（S 对角带号值）：`z_den()` 已对 singlet 返回带号 Z，备用生产行也已采用 `lambda_iso_route`。
- B2（odd-rank tensor）：`me_value()` 已使用 `me_1 + (-1)**rank * me_2`，发布限制仍保留。
- B3（备用路径负 CG）：`coefficient()` 已取生产版归一化后的 invariant 列，避免直接使用 `lambda_iso_component_signed`。

独立比较 v0.3.0 与 v0.3.1 的697条曲线，按完整key一一匹配，确有13条截距变化，全部是S插入且严格反号。例如 SSS=-1.120579→+1.120579、phi-phi-S(S路线)=-0.241856→+0.241856、TTS=-0.649792→+0.649792。这支持另一份审计对历史S符号错误及其影响的判断。

另对两份bootstrap桥表按 `(route,rank,X,Z,source,Ns)` 匹配272行：原始 `lambda_iso` / `lambda_boot` 各5行改变，但 **`lambda_boot_phase_aligned` 全部相同，最大差0**。因此不能把“5条原始带号曲线反号”理解成已经相位对齐、实际交给bootstrap的数值也反号。另一份报告第6节已说明这一点。

该报告末尾记录的升级和重新冻结已经完成，不需要再次把当前v0.3.1当作v0.3.0执行同一升级。本报告 A1–A6 针对不同的截断发布、缓存/续算、依赖追溯和汇总问题；这些缺陷与“未发现集群算符定义的物理错误”可以同时成立。

## 9. 是否需要重算数据

不能把所有问题概括成“只有Python截断，因此确定不用补算”。应区分：

| 问题 | 对已有数据的判断 | 所需工作 |
|---|---|---|
| v0.3.0的三项符号/组合错误 | 原始分项矩阵元没有因此算错 | 只改Python后处理；v0.3.1已完成 |
| A1目标子空间不足 | 原来保存的投影目标矩阵元可以是正确的，但不足以精确表示新的blind目标态 | 排除截断行只需重跑分析；若保留这些blind态并要求完整矩阵元，需补足OPE边，通常可复用本征向量和KK |
| 缓存/续算/依赖失效缺陷 | 属于数据生产控制流程的风险，本次没有证明历史产物已被污染 | 先按产物核对身份；仅重算确证受影响的产物，无依据要求全量重算 |

补查 N5–N10 的 half Stage B OPE 小检查点：它们保存的是 production-projected target × production-projected source 矩阵元及 `image_gram`；未在这些 `edges/` 目录发现通用 raw-target OPE 边。例：N10 rank0的gamma2矩阵为11×6，而保存的L0 raw窗口有54个态。代码的 `tgt=projected(l,6.6)` 在矩阵元产生阶段即决定了目标子空间；随后Python将新的blind目标投影回这一子空间。问题是新用途所需的信息不足，不能靠修符号或重新拟合恢复缺失方向。

已保存的 `image_gram` 可用于进一步评估截断误差的绝对上界，可能避免为仅需受控近似的通道补算；本次尚未完成逐通道误差认证。Gram信息只提供范数，通常不能恢复缺失矩阵元的方向和相位，因此不能保证仅用现有小矩阵就得到完整blind收缩。

当前结论是：**没有理由全量重算谱和KK；不能保证完全不需要补算half OPE矩阵元。** 补查脚本与目录快照见 [stageb_data_inventory.jl](stageb_data_inventory.jl) 和 stageb_data_inventory.log（原路径 `stageb_data_inventory.log`）。

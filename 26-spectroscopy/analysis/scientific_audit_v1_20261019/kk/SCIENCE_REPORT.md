# KK P/D 独立科学审计 v1（2026-10-19）

**结论：保存的 KK 小矩阵及导出算术已全量独立复算通过；有限窗低 K 支持成立，但这些结果不构成新 CFT primary 的证明。原文存在性分类有一个确定错误，已另存更正清单。**

本审计只读冻结交付包与现场既有 N5–10 edge/projection/calibration 缓存。所有新文件写在本目录，现场只写新 `/tmp` 审计目录。未载入物理本征矢、未施加生成元、未求新谱、未改任务、未提交作业。投影系数 Q 是小矩阵，不能据此声称已重新验证微观生成元。

## 1. 判定及证据

| 判定 | 内容 | 证据 |
|---|---|---|
| 已验证 | 66,596 个诊断按 N/sector/L/raw_index 精确连接；能量/C₂校验及模式导出算术无异常 | `inventory_summary.json`、`source_manifest.csv` |
| 已验证 | N5–10 全部 467 edges、180 projections，3,636 个有 K² 的通道×阈值，51,440 个 guarded 原始行及 9,885 模式，由 primitive overlaps 在 Python 独立重建一致 | `primitive_reconstruction_summary.json`、`primitive_*reconstruction.csv` |
| 已验证 | 阈值子空间的投影算符、Q 正交性、投影能量与能量展宽一致 | 最大 K² 矩阵相对误差 5.55×10⁻¹⁶；低 K 子空间投影算符误差 5.20×10⁻¹³；σE 误差 9.28×10⁻¹⁵ |
| 错误 | 原文存在性用 released paper_id 是否为空推断，导致原文已列的 printed 91 被称为 outside_paper | `paper_existence_label_corrections.csv`；下文具体反例 |
| 需限定 | 默认 0.25 门下 413 个 (N,track) 是有限窗候选，含校准锚点和 paper-D 冲突，不是 413 个新 primary | `corrected_generic_candidate_inventory.csv` |
| 需限定 | K²=0 可由同 C₂ 降低目标不存在而自动成立；四阈值稳定并未检验共形代数或源窗收敛 | `structurally_automatic_lowK.csv`、`structural_zero_main_candidates.csv` |
| 未核实 | 完整 SO(3,2) 代数、独立 descendant 矩阵元、源/目标窗扩展收敛、近短化后裔排除、跨 N 波函数身份、连续极限 primary 身份 | 本审计没有这些独立物理证书；下文列出所需检验 |

工具先于正式处理测试：通用工具 14/14，Julia 导出器 10/10，Python 二进制解码工具 4/4，报告聚合工具 4/4，共 32 个正/负测试通过。包括错误精确键、近能量假连接、能量/C₂越界、重复键、原文存在但不许标签转移、解析 K²、错误维数、C₂选择律、不完整目标窗、混合能量展宽、损坏 SHA、空通道及展宽单位区分。四个 `*test_receipt.json` 和两个 `*tests.txt` 保留回执。导出器首次遇到无 K² 空通道的较短 NamedTuple 格式后，增加该格式测试，重新通过 10 项再完整导出；生产缓存始终未改。

冻结容差：raw energy 绝对 10⁻⁸；C₂绝对 10⁻⁵；算术相对 10⁻¹⁰。本审计明确使用 Frobenius/标量误差 `norm(a-b)/max(1,norm(a),norm(b))`，单位下限只用于零及近零量，未隐去定义。所有已重建 guarded 行的独立 target-frontier guard 都通过，无 missing lowering L；这不代表 target_full=true。N10 的 78 个 edge 全部 target_full=false，guard 表示低于该源能量的保存目标窗已覆盖。

## 2. 从共形表示代数能推出什么

在正定径向量子化的精确共形表示中，Pμ†=Kμ，`[D,Pμ]=Pμ`、`[D,Kμ]=−Kμ`。对能量本征态，primary 的条件是所有 Kμ|ψ⟩=0。正定性给出

$$A=\sum_\mu K_\mu^\dagger K_\mu\succeq0,\qquad
\langle\psi|A|\psi\rangle=\sum_\mu\|K_\mu\psi\|^2.$$

所以精确零范数等价于被全部 Kμ 湮灭，但前提是算符确实实现共形代数、目标空间完整、状态属于该表示。[Simmons-Duffin, *TASI Lectures*, §§6–7](https://arxiv.org/abs/1602.07982)。

本审计用现有 primitive Mₐ 独立计算

$$K_{L_fL_i}=\left(\sum_a c_a M_a\right)_{E_t<E_s-10^{-8},\;C_{2,t}=C_{2,s}},\qquad
A=\sum_{L_f}\frac{2L_f+1}{2L_i+1}K_{L_fL_i}^\dagger K_{L_fL_i}.$$

这验证了保存的**有限能窗、按能量截取的降低代理**，没有重新证明它是精确 K。用严格降低能量来分离 K/P 是可用数值构造，同时应检查矩阵元是否集中在 Δt−Δs≈−1 及共形对易子误差；相关原始研究亦把对易子检查作为 low-K 可靠性的独立维度。[Fardelli–Fitzpatrick–Katz, 2409.02998, §§3.2.2、5.2–5.3](https://arxiv.org/html/2409.02998v2)。

在 d=3，精确 Casimir 关系给 level n、spin ℓ 后裔

$$\lambda_A=(2\Delta_0+n-3)n+\ell(\ell+1)-\ell_0(\ell_0+1).$$

这可直接从 `C=D(D−3)+J²−A`，对 primary 与其后裔取同一 Casimir 推出。因而 n=1、ℓ=ℓ₀−1 时 λ=2(Δ₀−ℓ₀−1)；标量 n=2、ℓ=0 时 λ=2(2Δ₀−1)。接近守恒的高自旋 primary 或接近自由界的标量，其**后裔也可具有很小的 K²**。这与近短化例外及低 K 模式方法的理论分析一致。[Fardelli–Fitzpatrick–Katz, 2602.04958, §3.1](https://arxiv.org/html/2602.04958v1)。

因此 0.05、0.1、0.25、0.5 及权重 0.9 是审计参数，不是普适物理定理。若另有已证明的非 primary 谱隙 γ，则谱定理可给 `非primary权重 ≤ ⟨A⟩/γ`；本数据没有独立证明这样的 γ，也没有排除近短化例外，故不能把该界直接用于宣称 primary 保真度。

在保存的代理中，lowK_weight≥0.9 只证明该 raw 向量至少 90% 位于该代理的阈值子空间；best_mode_weight≥0.9 只证明至少 90% 的 raw 概率落在某个投影模式。Q 内重新对角化 H 并不会令该模式成为完整 H 本征态。

## 3. 确定分类错误及更正数量

`TVI_c4_r30` 原文 printed rep=91，P，Δ=5.406；N10 映射 track=`C2=20|L=0|P=-1|r=001`，raw Δ=5.406263822854766，三位小数一致，但因 irrep 不唯一 `transfer_authorized=False`。released raw catalog 因而留空 paper_id，这保护了标签转移；旧 `category()` 随后把它误标为原文外。**原文存在与允许标签转移必须分开。**

更正为 `paper_entry_exists_identity_unresolved`，保存原文 printed91 与 P，但不给 raw 态擅自转移 P 或 91 身份。各 N 的其它表示/原文标签亦未改写。原文存在性指冻结 `paper_identity_audit.csv` 中的同 C₂,L,P,rank 映射，不宣称该映射已解决所有 irrep 退化。

默认 0.25、raw Δ≤6.6、L≤4、按 (N,track) 合并 sector copies 后：

| N | 全部候选 | 锚点 | 原文P | 原文空白 | 原文存在/身份未决 | 原文D冲突 | 真原文外 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 57 | 3 | 16 | 8 | 1 | 6 | 23 |
| 6 | 69 | 3 | 17 | 10 | 1 | 5 | 33 |
| 7 | 70 | 3 | 17 | 12 | 1 | 4 | 33 |
| 8 | 69 | 3 | 17 | 12 | 1 | 3 | 33 |
| 9 | 71 | 3 | 17 | 13 | 1 | 3 | 34 |
| 10 | 77 | 3 | 18 | 15 | 1 | 3 | 37 |

全部 N5–10 通过默认门的旧“19 条新/空白候选”须拆成 **7 条原文空白 + 11 条真原文外 + 1 条原文存在但身份未决**。真正不带已发表 P/D 的前两类共 18 条，其中 C₂15 L1− rank1 的 irrep 仍有歧义。四个阈值都在全部 N 通过者为 7 条原文空白、4 条真原文外，另有 1 条原文存在身份未决；这些仍是 rank-track 假设，不能按波函数身份计作已发现的 CFT 家族。

`corrected_cross_N_tracks.csv` 显式保存 generic_paper_exists、original_paper_id/rep/PD、paper_transfer_authorized、released_paper_id/PD、irrep_unambiguous。`corrected_counts_per_N_threshold.csv` 给出四阈值全部数量。旧文展示的四条空白轨迹是其中的突出例子；仅从该展示不能推出只有四条全阈值支持。

## 4. 自动零、混合模式和 paper-D 冲突

默认阈值下，276 个 raw sector 列没有同 C₂且严格较低能的目标，故降低矩阵相应列**由构造自动为零**。其中 96 个是主窗里被选中的候选 (N,track)，每 N 16 个。它们是谱序/选择律的一致性结果，不能作为独立检验代理是否逼近共形生成元的证据。

实际重要例子：N10 35′ L0+、s0_s2、raw_i1、mode1，Δ=4.884587987674597，K²=0、权重1、σΔ=0；其所有允许降低 target 在同 C₂下均不存在。C₂20 L0− printed91 也有同样的自动零机制。由此“零 K 是最清楚的有限窗候选”可以保留为数值描述，若进一步解释成独立的 CFT primary 识别证书则不成立。

投影态的

$$\bar\Delta=\alpha(\langle H\rangle-E_0),\qquad
\sigma_\Delta=\alpha\sqrt{\langle H^2\rangle-\langle H\rangle^2}$$

是该有限 N 向量对能量本征态的展宽，不是拟合标准误或置信区间。413 个默认候选中仅 144 个满足旧 σE≤0.05，269 个超出。换成物理量 σΔ≤0.05 时是 208 个，205 个超出；最大 σΔ=0.2997325106（N6）。不能用不同 N 的原始能量单位门槛假装同一个物理条件，亦不能把放开 σE 门后得到的模式描述为 413 个新能量本征态。

N10 关键模式（完整精度及精确 sector/raw_index/mode 见 `highlighted_N10_modes.csv`）：

| 模式 | 投影Δ | K² | 主导权重 | σΔ | 解释 |
|---|---:|---:|---:|---:|---|
| 35′ L0+ r1 | 4.884588 | 0 | 1 | 0 | 原文空白；自动零 |
| 14 L2+ r3 | 4.889640 | 0.000725688 | 0.993315 | 0.049548 | 混合低K候选 |
| 35 L2− r3 | 4.792896 | 0.00101965 | 0.990740 | 0.064690 | 混合低K候选 |
| 81 L2+ r1 | 4.795928 | 0.00000210159 | 0.990843 | 0.037554 | 混合低K候选 |
| C₂20 L0− r1 | 5.406264 | 0 | 1 | 0 | printed91原文存在；身份未决；自动零 |
| 35 L3+ r2 | 5.330314 | 0.000121413 | 0.949392 | 0.035053 | 原文D冲突 |
| 35′ L2− r1 | 5.178666 | 0.00000222364 | 0.980917 | 0.070957 | 原文D冲突 |
| 30 L3− r2 | 5.067180 | 0.00000000927122 | 0.972577 | 0.030794 | 原文D冲突 |

N5–10 合计 24 个 paper-D 候选 (N,track)，涉及 8 条轨迹。这里既不能仅凭原文 D 宣称新的代理一定错，也不能仅凭 low-K 宣称原文 D 一定错；它明确证明现有门槛不能独自裁决 P/D。整数能隙也只能提出 descendant 假设；需要同一 irrep、允许 spin 分支、归一化 P/K 连接及其矩阵元来确认家族。失败的 primary 门亦不能自动改判 D。

## 5. 尚缺的独立物理检验

需要在同一低能子空间检验 `[Kμ,Pν]=2δμνD−2Mμν`、`[D,Kμ]=−Kμ`、旋转协变性和 P†=K，并报告误差随 Δ、N 变化。构造时已按能量取降低部分，不能把“仅有降低矩阵元”再当作独立 `[D,K]` 测试；应检查能差集中于 −1、排除其它降低能差成分。对易子涉及升高路径，需比源态至少更高约 1 的目标覆盖，不能从已有 lower guard 推出。

需要固定 N、g 做源窗和目标窗扩展，比较 raw K²、低 K 投影算符主角及投影能量/σΔ；改变阈值只检查同一保存矩阵的截断，不是窗收敛。缺失目标会把可见 K†K 压低；当前 guarded 规则核验通过只处理已声明 frontier 以下覆盖，不能替代现场 frontier 本身的物理/收敛证书。

需要将 near-shortening 后裔公式与具体已知 family 对照，并核验产生该后裔的 P/K 振幅。SO(5) 二阶 Casimir 相同的不同 irreps 仍需更高 Casimir/完整权重等证据分开。

N5–10 的 g 分别约 0.8642903、0.8614354、0.8715830、0.8903706、0.9149510、0.9437，故跨 N 是指定调参路径。J 的 Δ=2 与所用 α 的定标一致，是尺度约定；T≈3 若用于选择 g，则是调参条件，均不能重复计作独立物理验证。KK 校准误差≈0 仅表明所解校准约束成立；保存的 descendant_gap_error 仍为 0.02635–0.08767，calibration_leakage 从 N5 的 3.27×10⁻⁵ 至 N10 的 4.57×10⁻⁴。这些字段本身不是整套共形代数误差的上界，也不证明随 N 收敛。

## 6. 复算和打包

本地所需 Python 3.12+ 与 NumPy，使用本目录脚本及 `primitive_export.tar.gz`。无远程访问也可复算全部 primitive 证据。冻结交付包位置由 `independent_kk_audit.py` 相对本审计根目录解析。`reproduce_local.ps1` 自动按先测试、再处理的顺序复算并在需要时安全解压；它不调用 SSH。

```powershell
$auditDir = 'E:\CodeXFiles\fuzzy sphere计算优化\analysis\scientific_audit_v1_20261019\kk'
python "$auditDir\independent_kk_audit.py" test
python "$auditDir\independent_kk_audit.py" audit
python "$auditDir\check_primitives.py" test
python "$auditDir\check_primitives.py" audit --export "$auditDir\primitive_export"
python "$auditDir\summarize_science.py" test
python "$auditDir\summarize_science.py" build
```

若只有压缩包，先把其中 12 个 `N5..N10.bin/.toml` 解压到 `primitive_export/`。各二进制文件 SHA 在同名 TOML 中；字节序为 little-endian Float64，矩阵按 Julia/Fortran 列顺序保存，shape 与 byte offset 明确记录。压缩包 59,200,747 字节，只有 primitive overlap、image_gram、K²、Q 及元数据，没有物理本征矢。根审计可只打包该压缩包而省略重复解压目录。

如需重新现场取证，先运行（须当前环境授权的 ssh，Julia 使用明确绝对路径）：

```powershell
Get-Content -Raw "$auditDir\export_small_primitives.jl" | & 'C:\Windows\System32\OpenSSH\ssh.exe' ResearchCluster '/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no - --test'
# 为每次导出选用一个不存在的新 /tmp 目录；脚本拒绝覆盖。
Get-Content -Raw "$auditDir\export_small_primitives.jl" | & 'C:\Windows\System32\OpenSSH\ssh.exe' ResearchCluster '/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no - /nfs/work/researcher/Tcc_v0.0.1_20261011 /tmp/NEW_UNIQUE_KK_AUDIT_DIRECTORY'
```

紧凑必需证据清单见 `audit_completion_receipt.json`。大 `raw_exact_audit.csv` 和 `primitive_raw_K2_reconstruction.csv` 可由工具重建，打包时可省略；源文件与既有交付结果没有被修改。

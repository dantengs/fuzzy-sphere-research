# N≤11 计算代码审计（物理与程序）2026-10-22

范围：N5–N11 生产链：Tcc v0.2.7 的谱、KK、ope、ope3、宇称，集群 XY 代码（fullQ、stageB），以及盲 P/D 流水线 v0.3.0 的 Python 后处理。

## 1. 同一套代码与归一化（结论：一致）
- **谱、KK、ope3**：N5–10 全部来自 `supp_v027_20261016/N*`，commit 232da369，ope3 代码树 5f4185f1，选项相同。N11 的基底由 v0.1.16 生成，其余用 v0.2.7。N11 的 ope3 代码树与 N5–10 相同。
- **g 的定义**：每个 N 都用同一条判据 F = 2(E_T−E0)/(E_J−E0) − 3 = 0，|F| ≤ 7.3e-6。α = 2/(E_J−E0)。
- **fullQ**：N5–N11 七个尺寸使用同一个脚本 sha 7d131f7d、同一个 Tcc 源码树 5da4202f，阈值都是 0.25。
- **stageB**：(half N5–11 与 11ext N5–7) 全部是 script_sha 53d551e2。N11 half 用续算脚本 xy_half_resume.jl (3729d7ad)，它与原脚本的 diff 只限制了范围（raw L≤4、KK L≤3），没有物理改动。
- **归一化账本**：各量随 N 平滑变化。
  - Z_φ：0.3235 → 0.2535（N5→N11）
  - Z_T：0.01154 → 0.00709
  - ⟨O_S⟩_vac：48.8 → 94.6
  - 所有 N 的 Z_S_raw 都是 −1
- **定义逐行复核**：
  - 文件：model.jl、so5_c2_density_phase.jl、ZhouGenerator.jl、ope3.jl、ope.jl、parity.jl、kk（Python 复刻）、so5.py。
  - 结果：没有发现物理 bug。
  - 核对过的项目：SO(4) 单态分量选择、CG 2/√5 与 √2、c_ℓ、Casimir/Dynkin/维数公式、K² 的 (2lf+1)/(2li+1) 权重，以及 P_phys = P_seg·P_seg(vac)·(−1)^L。
- **CG 抽查**：用独立 numpy 计算 14×14→14 = 0.577350、5×14→5 = 0.534522，与 cg_table 一致。另外 6 个表项也解析核对一致。

## 2. 发现的问题

### B1（盲流水线，符号约定 bug，影响已发布的带号值）：S 插入的对角带号系数整体反号
- 位置：
  - `blindpd/ope_exact.py` 的 `recontract` 和 `recontract_stageb`：`lam = c_l*me/(abs(Z)*cg)`。
  - `blindpd/ope.py` 的 `coefficient()`：取了 release 的 `lambda_iso_component_signed`，它等于 me/|Z|。
- 正确做法：`Ô_S = O_S / Z_S_raw`，其中 Z_S_raw = −1，且 S 的相位锚定为 ⟨φ|n0|S⟩>0。参照：
  - ope3.jl 的 named 值；
  - release 中的 `lambda_iso_route` 列。
- 证据（N10，ope3 → 盲）：

  | 系数 | ope3 | 盲 |
  |---|---:|---:|
  | φφS（O_S 路线） | +0.2948 | −0.2948 |
  | SSS | +0.2477 | −0.2477 |
  | TTS（S 插入） | +0.7917 | −0.7917 |

  TTS 还有独立的 T 插入路线，结果 +0.7776，与 ope3 同号，与盲值反号。所以盲值不仅约定错了，两条独立路线之间也自相矛盾。
- 影响范围：
  - 只影响 S 插入、同一态对角、带号的 λ。
  - 外推截距要反号：SSS −1.12→+1.12，φφS(S) −0.242→+0.242，TTS −0.650→+0.650，以及 30、55、5b2、14b2 等对角项。
  - 模值不受影响。
  - Table III 对比不受影响（φφS 走 Γ² 路线）。
  - bootstrap 桥的 fs_curves_in_boot.csv 有 5 条带号 S 曲线随之反号。
- 修复：S 路线分母改用带号 Z_S_raw；half 生产行改用 `lambda_iso_route`。

### B2（盲流水线，未发布）：奇数 ℓ 张量插入两部分的组合符号
- 盲 `me_value` 用 `me_1 + me_2`。生产代码和 xy 脚本注释都要求 `me_1 + (−1)^ℓ me_2`。
- 跨扇区协变性审计（tensor_odd_crosssector_audit.json）：
  - 用 (−1)^ℓ 时，扩散 ≤ 3.8e-14；
  - 用 +1 时，扩散达到 0.63。
- 这些行在盲流水线里已标记为 `odd_tensor_unverified`，不进入任何曲线，所以对已有结果没有影响。但 ope_rows 中奇数 ℓ 的 λ 列数值是错的。
- 修复：改为 `me_1 + (-1)**rank * me_2`。修复后可以考虑放开这些行（生产侧已经验证）。

### B3（次要）：half_production 回退路径
`coefficient()` 对负的带号 CG 使用 |CG|，会给出错误符号。负值表项有：half 2→2 −0.1336、s1_s1 5→5 −0.192、s2_s2 −0.257。v0.3 的主路径是 half_exact_blind_vectors，它使用带号 CG，所以不受影响。修复 B1 时一并改掉即可。

## 3. 约定说明（不是 bug）
- **ope.jl 的 φφstress 因子 √(15/8)**：这是论文附录 C 的 f_H 约定。canonical-I 约定是它的 2 倍，已有记录见 analysis/stress_canonical_I_20261013。盲流水线和 ope3 使用 c_2 = √(15/2)，与 canonical-I 一致。
- **unblind 中 stress 的换算因子 1/(√5·2√2)**：对应论文 Table III 印刷值，该值本身含论文内部的 √2 不一致（见 stress_norm_review）。只在揭盲比较时使用。

## 4. 有限尺寸诊断（物理系统误差，不是代码问题）
- **Ward 比值** λ_iso(XX→stress)/(√d·Δ)：
  - N10：φ 0.434，S 0.698，T 0.695；
  - 线性外推：0.60 / 0.49 / 0.58。
  - 随 N 收敛，不是常数因子错误。
- **KK 共形代数锚** |⟨∂O|Λ|O⟩|²/(2Δ)（N5→N10）：
  - S ≡ 1（标定量）；
  - φ 1.352→1.073，T 1.166→1.031，都在趋近 1；
  - 真空泄漏 ≤ 5e-4。

## 5. 未做或遗留
- qg_terms_gate（Q_G 的 Fierz 等式）只在 N≤7 运行过。代码与 N 无关，Z_T 随 N 平滑。
- N11 还没有进入盲流水线。stageB half N11 只有 L≤3 的 KK。
- B1/B2/B3 的修复需要把盲流水线升到 v0.3.1 并重新冻结。修复只影响 OPE 带号列和奇数 ℓ 张量行，谱和 P/D 分类不变。

## 6. 修复状态（2026-10-22 晚）
- **集群上的 Tcc 与 XY 代码**：ope3.jl、xy_full_sources.jl、xy_half_extend.jl、xy_half_resume.jl 均不含这三处问题。
  - ope3.jl 已经除以带号的 z_raw。
  - XY 脚本把 me_1、me_2 分开导出，不在脚本内组合，也不做归一化。
  - 因此集群代码不需要修改，也不需要升版本。
- **盲流水线升级为 v0.3.1**，详见 `blind_pd_pipeline/docs/CHANGES_v0.3.1.md`。
  - 除上述三处外，还修复了第 4 处：曲线拼接时，非 zonal 扇区的取模只作用于单个 N。
  - 新增盲保护：读入 release 行表后丢弃 paper 列。
- **新结果**：`results/blind_v0.3.1_20261022`，独立复跑 `_repro` 的输出逐字节一致。
- **bootstrap 桥**：新文件为 `bootstrap_bridge_20261021/crosscheck_claude_20261021/fs_curves_in_boot_v0.3.1.csv`。
  - 它的 `lambda_boot_phase_aligned` 列与旧文件完全相同：旧文件当时已经做过 S→−S 相位对齐，最终交给 bootstrap 的数值本来就是对的。

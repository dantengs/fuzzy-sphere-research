# SO(5) DQCP / O(5) / Ising 谱与 OPE 代码审计

审计日期：2026-08-30  
审计范围：`dqcp_reproduction/src`、`dqcp_reproduction/o5_run`、`dqcp_reproduction/test`、`dqcp_reproduction/scripts`、`dqcp_reproduction/Project.toml`、`dqcp_reproduction/Manifest.toml`、已有 `dqcp_reproduction/results`、`dqcp_reproduction/o5_run/results*` 与工作区根目录 `remote_results`。为回答 Ising 能力边界，另只读检查了根目录 `fuzzified_ising_quickstart.jl`。没有修改计算代码或已有结果。

## 结论摘要

1. 仓库里是三条不同物理线路，不能混用结果：
   - `src/so5_dqcp_spectrum.jl`：四 flavour、半填充的 **SO(5) DQCP**；目前只有谱。
   - `o5_run/*`：六 flavour、填充 `nu=1` 的 **O(5) Wilson–Fisher/vector model** 独立探索；有谱、两个低标量 OPE 比值和有限的 `K^dagger K` 标量投影。
   - `fuzzified_ising_quickstart.jl`：**3D Ising** 的单尺寸入门脚本；不是朱伟论文的完整谱/OPE 复现程序。
2. DQCP 的 `N_orb=7` Table-II 能级复现是当前最可靠的闭环，但代码没有 primary/descendant 自动判定，没有 DQCP OPE，也没有多尺寸 DQCP 产物。不能用 `o5_ope.jl` 的 O(5) vector-model 数字填 DQCP/bootstrap 表。
3. 现有守恒量足以给低能态贴上候选 `(ell, P, C2)` 标签，不足以稳定识别完整 SO(5) irrep、重数、副本以及 primary/descendant。结果中已经出现未解码的 `C2=10.0`，证明当前表示字典不完整。
4. O(5) OPE 代码只实现 `lambda_phi_phi_S` 和 `lambda_phi_phi_T2`；DQCP 论文要求的 `f_{phi phi T}`、`f_{phi phi J}`、`f_{phi phi S}`、`f_{phi phi stress}` 四项在 DQCP 主线中全部缺失。群论换算、符号、简并子空间和 operator-mixing 的自动验证也未完成。
5. 资源受限时，最高收益不是盲目增大 `N`，而是：按目标 SO(5) 最高权扇区求解、按表示自适应增加态数、固定尺寸复用 Hamiltonian 分量/低能子空间、流式保留必要本征矢，以及按内存预算并行扇区。现有单基态 warm start 在 `N_orb=8` 只给出约 `1.004x` 总加速，说明构造 Basis/Operator 和 OPE/K2 已经占主导。

本审计机当前无法执行 Julia 测试：`julia` 不在 `PATH`，常见用户安装目录也未发现 Julia。以下“可运行”结论因此分为“源码支持”和“已有产物证明”，不把本次静态审计冒充现场复算。

## 1. 当前低 N / 大 N 到底能运行什么

### 1.1 SO(5) DQCP 主线

源码能力：

- 模型固定为 `nf=4`、`Ne=2*Nm`，见 `src/so5_dqcp_spectrum.jl:113-116`。
- CLI 允许 `nm>=3`、每扇区任意正的 `states`，见 `src/so5_dqcp_spectrum.jl:108-111`；但一键脚本只内置 `N_orb=6...10` 的论文调参值，见 `run.ps1:19-30`。
- 每次串行扫描 `2 x 5 x 2=20` 个零 Cartan 离散扇区，并在每个扇区求 `min(nstates,basis_dim)` 个最低态，见 `src/so5_dqcp_spectrum.jl:149-178`。
- 当前唯一的 DQCP 状态级产物是 `N_orb=7`：`results/so5_nm7_spectrum_sector_states.csv` 有 200 个扇区态，去重后 `results/so5_nm7_spectrum.csv` 有 153 行物理候选 level；最大块维数为 15,040。Table-II 回归有 12 个手工指定 level。

实际边界：

- **普通工作站开发/回归**：`N_orb<=7` 是有产物支持的现实范围；`N=3...5` 虽可传参，但没有 DQCP tuned 参数、回归表或产物，不能称为已验证。
- **大内存 ED**：源码形式上可跑 `N=8...10`，但仓库没有这些尺寸的 DQCP 结果。项目说明记录 DQCP configurations 从 `N=8` 的约 259 万增长到 `N=10` 的约 3.48 亿；论文 `N=10` 一个大扇区求 50 态约需 96.7 GB / 7075 s / 40 核，见 `README.md:236-239`。因此 `N>=8` 应视作远端/HPC 作业，不是当前本机路径。
- `run.ps1` 只是代入论文 tuned `V0`，没有自动求解 `Delta_stress/Delta_J=3/2` 的 DQCP 调参器；低 N check 需要新增 root finder 和跨尺寸 state tracking。

### 1.2 六 flavour O(5) vector model（不是 DQCP）

源码能力：

- `o5_vector_scan.jl` 构造 `nf=6`、`Ne=Nm` 模型，见 `o5_run/o5_vector_scan.jl:102-151`。
- 默认 highest-weight 路径只求 `(q1,q2,parity)=(0,0,0),(1,0,1),(1,1,0),(2,0,0),(4,0,0)`，另有零权 Weyl 交叉检查，见 `o5_run/o5_vector_scan.jl:153-205`。
- `N=4...7` 有固定耦合的完整 scan/spectrum/OPE 产物；`results_extended/finite_size_summary.csv:2-5` 给出四尺寸谱与两个 OPE 比值。
- `N=8` 有六扇区 Fitzpatrick/K2 运行；最大块 411,905，accepted 的 `anchor_nstates=96` 总耗时 620.6 s，见 `o5_run/results_fitzpatrick_hotstart/n8_anchor96.log:2-9`。
- 根目录远端产物有 `N=9` 状态级 spectrum，最大块 4,290,137，见 `remote_results/nm9_edf2e09/spectrum_nm9.csv:2`；`N=10` 只有一个 aggregate scan 行，见 `remote_results/protected_tuning_a168450/scan_nm10_fixed.csv:1-2`，没有对应 state-level spectrum、日志或运行元数据。

可信度边界：

- 谱：`N=4...7` 本地结果、`N=9` 远端结果存在；`N=10` 只能证明某次作业写出了一个汇总行，不能证明大表或 OPE 可复现。
- 直接 OPE：现有产物只到 `N=4...7`，见 `o5_run/results_extended/ope_fixed.csv:2-5`。
- `K^dagger K`：`N=6,7` accepted，`N=8` 需要把 singlet anchor 从 64 提到 96 才 accepted；64 态结果在 `comparison_summary.csv:4` 明确是 `generator_fit_accepted=false`。
- `remote_results/protected_tuning_a168450/*` 中大量 CSV 含 `protected_valid`、`alpha_protected`、`cost_protected` 字段，但当前审计范围的 Julia 源码没有这些字段或生成逻辑。它们是**缺源码的派生产物**，现阶段不能纳入可复算基线。

### 1.3 Ising

- 根目录只有 `fuzzified_ising_quickstart.jl`：固定 `N_orb=8`、每扇区 6 态，只求一个 even sector、一个 odd sector和 `f_sigma_sigma_epsilon`，见该文件 `14-18`、`41-74`。
- 文件注释记录它曾在 Julia 1.10.11 / FuzzifiED 1.3.0 上运行成功，见 `fuzzified_ising_quickstart.jl:3-5`；仓库没有 Ising CSV、跨尺寸驱动、完整共形塔、13 个 OPE、误差外推或大 N 作业脚本。
- 因而当前 Ising 能力仅适合 API smoke test，不能作为“朱伟 Ising 全谱与 OPE 大表”的 oracle。必须先补一个严格的低 N Ising regression pipeline。

### 1.4 依赖、入口与可复现性

- `Project.toml:6-16` 声明的运行依赖很小，并把 `FuzzifiED` 精确锁为 `1.3.0`，Julia compat 为 `1.10...1.12`；`Manifest.toml:3,49-75` 实际记录 Julia 1.10.12、FuzzifiED 1.3.0、FuzzifiED_jll 1.2.4+0。这与现有结果说明一致，适合作为当前 ABI 基线。
- package 模块本身只暴露一个脚本路径常量，见 `src/FuzzySphereDQCPReproduction.jl:1-6`。真正计算函数都在可执行脚本的全局作用域，O(5)/OPE/热启动也不属于 package API；这使单元测试、版本化数据结构和复用 solver 较困难。
- `Project.toml` 的 test target 只有 `test/runtests.jl`。三个 `validate_o5*.jl` 是手工脚本，不会被标准 `Pkg.test()` 自动执行。
- Python 绘图依赖未锁定：`extract_table2.py` 和 `plot_spectrum.py` 可选导入 matplotlib，但没有 `requirements.txt`/`pyproject.toml` 或版本记录。数值 CSV 不依赖 matplotlib，发布图的复算则依赖本机 Python 环境。
- warm-start seed 会校验 `o5_vector_scan.jl` 与 Manifest SHA（`o5_fitzpatrick_hotstart.jl:14-21,187-200`），这是好设计；但最终 CSV 没写这些 hash，远端 CSV 也没有同等级 provenance。应把相同 fingerprint 放进每个结果 bundle，而不只放在临时 seed 中。

## 2. 谱分类用了什么守恒量；能否识别 primary/descendant

### 2.1 DQCP 的量子数

DQCP 先固定：

- 粒子数 `Ne`；
- `2Lz=0`；
- 两个 SO(5) Cartan charges 为 0。

证据：`src/so5_dqcp_spectrum.jl:118-136`。

零权空间再按以下离散量分块：

- particle-hole / spacetime parity `P`；
- 三个 flavour permutation/Weyl 标签 `X1,X2,X`；
- `Ry(pi)`。

证据：`src/so5_dqcp_spectrum.jl:126-133`、`149-157`。

对本征矢测量：

- `L2` 的期望值并映射到 `ell`；
- SO(5)/Sp(2) 二次 Casimir `C2` 的期望值并查表映射到 representation。

证据：`src/so5_dqcp_spectrum.jl:44-69`、`146-147`、`164-174`。

结论：这些量子数足以识别 Table-II 的低能候选，但**不足以形成可靠的完整 operator classifier**：

1. DQCP 只保存 `<L2>`、`<C2>`，没有保存 `||(L2-l(l+1))psi||`、`||(C2-c)psi||`。若同一 H 扇区中有跨 `(ell,C2)` 的精确/近简并，ARPACK 可以返回任意线性组合，期望值接近整数不等于本征态。O(5) 代码已经计算 residual（`o5_vector_scan.jl:347-363`），DQCP 应同步补上，并在简并 H 子空间内对 `L2,C2` 做联合对角化。
2. `CASIMIR_TO_REP` 只是有限字典，见 `src/so5_dqcp_spectrum.jl:52-61`。已有 N=7 结果中有 6 个 unique level 被写成 `C2=10.0`（例如 `results/so5_nm7_spectrum.csv:50,92,110,119,140,154`），说明表示解析已经不完整。大表应保存 SO(5) Dynkin/最高权标签与 representation dimension，不能只保存 C2。
3. 二次 Casimir本身一般不应承担唯一 irrep ID；还需最高权、权重重数/branching degeneracy，必要时更高 Casimir。论文也同时使用表示内简并计数，而当前代码只把零权扇区重复数记为 `zero_weight_multiplicity`。
4. `deduplicate_levels` 只按 `(energy,l2,c2,P)` 合并，见 `src/so5_dqcp_spectrum.jl:88-105`。它会把具有相同量子数的偶然简并 operator copies 合并，也会把一个被扇区 cutoff 截断的 multiplet 当成完整 multiplet；合并后只保留第一个扇区的标签和一个计数，丢失 contributing-sector 列表。

### 2.2 O(5) vector model 的量子数

O(5) 路径固定 `Ne,Lz,q1,q2,vector-flavour parity`，再分 `Ry(pi)`；Weyl 模式另加三种 Weyl 标签，见 `o5_vector_scan.jl:108-121`、`153-205`。它测量并输出 `L2/C2` residual，优于 DQCP 路径，见 `o5_vector_scan.jl:347-363`。

但表示字典同样只是低表示列表（`o5_vector_scan.jl:27-34`）。`results_extended/spectrum_nm4...7.csv` 中仍有大量 `C2=6,8,10,15,17,21,27` 未解码 level。对“大表所有谱”仍不够。

### 2.3 当前 primary/descendant 判定

- DQCP 主线没有 primary classifier。`scripts/extract_table2.py:11-25` 把 operator 的 `(ell,P,rep,occurrence)` 手写在 `TARGETS`，再按能量顺序取第 `occurrence` 个候选（`40-50`）。这只是论文 Table-II 对照，不是共形塔识别。
- O(5) scan 把指定量子数下的第一个/第二个 level 直接命名为 `phi,S,T2,J,stress`，见 `o5_vector_scan.jl:252-263`；所谓 descendants 也是按 `(ell,C2,parity)` 取最低 level，见 `281-299`。没有 `K|primary>=0`、`P` 作用、null descendant、tower multiplicity 或 overlap tracking 的验证。
- O(5) Fitzpatrick 路径只在 `ell=0`、`C2=0,2,5` 的三个标量窗口构造 `3 K_z^dagger K_z`，见 `o5_fitzpatrick_generator.jl:383-493`、`670-690`。它对 `S'` 与 `partial^2 S` 的分离是有价值的，但不能推广成“所有 spin/irrep 都已判定”。
- `scalar_k_projection` 在 threshold 内态数不足时仍用 `keep_count=max(threshold_count,nstates_out)` 强行保留所需态数（`o5_fitzpatrick_generator.jl:416-423`）；下游即使 `projection_accepted=false` 或 generator fit 未 accepted，仍继续计算 projected OPE（`640-690`）。CSV 有标志，但 API 没有 fail-closed，调用者很容易误用诊断列。

因此答案是：**现有守恒量适合候选筛选，不足以单独识别 primary/descendant。** 可靠流程应为“对称量子数与 irrep ID -> 简并子空间联合对角化 -> 跨 N/参数 overlap tracking -> `K^dagger K`/descendant algebra -> 共形塔全局匹配”，不能只靠“该 sector 第几个能级”。

## 3. OPE 实现、归一化及错误风险

### 3.1 已实现的矩阵元

#### Ising quickstart

只实现

`|<sigma|n_z,00|epsilon>/<sigma|n_z,00|0>|`

见 `fuzzified_ising_quickstart.jl:62-74`。没有符号、跨尺寸外推或其余 OPE。

#### O(5) vector model

`o5_ope.jl` 构造最高权 vector density

`V_+ = E_(1,6) + E_(6,2)`，`V_- = E_(2,6) + E_(6,1)`，

取其 `ell=m=0` 分量，见 `o5_ope.jl:40-57`。它连接 `(q1,q2)=(0,0)->(1,0)->(2,0)` 三个 highest-weight sector（`65-82`），实现：

- normalization：`N_phi=<phi_+|V_+,00|0>`；
- `lambda_phi_phi_S=|<phi_+|V_+,00|S>/N_phi|`；
- projector convention：`|<T_++|V_+,00|phi_+>/N_phi|`；
- 所谓 bootstrap convention：上一项除以 `sqrt(2)`。

证据：`o5_ope.jl:83-100`。反向 `V_-` 计算只用于比较两个比值和 normalization 的绝对值（`87-94`）。现有 N=4...7 数值及 conjugacy error 见 `results_extended/ope_fixed.csv:2-5`。

Fitzpatrick 版本仍只重算上述 `S,T2` 两项，并额外输出一个 K-projected `S'` 候选；见 `o5_fitzpatrick_generator.jl:503-529`、`687-709`。最低 `S,phi,T2` 的 K 投影是运动学平凡的，测试也明确要求 raw/K 相等，见 `validate_o5_fitzpatrick.jl:25-34`。

#### SO(5) DQCP

**没有实现任何 DQCP OPE。** DQCP 源码没有 vector density、跨 Cartan sector rectangular Operator，也不保存 OPE 所需本征矢。

本地论文材料明确要求至少四项：

- `f_phi_phi_S`：`ell=0` vector-density matrix element ratio；
- `f_phi_phi_J`：`sqrt(3)` 乘 `ell=1,m=0` ratio；
- `f_phi_phi_T`：`sqrt(2)` 乘 rank-2 SO(5) tensor highest-weight ratio；
- `f_phi_phi_stress`：`sqrt(15/8)` 乘 `ell=2,m=0` ratio。

公式见 `paper_reader/paper.md:1821-1824`；论文外推参考值为 `1.242(7),0.771(3),0.235(8),0.121(8)`（顺序 `T,J,S,stress`），见 `paper_reader/source/part_numerics.md:574-576`。特别是 `J/T` 公式需要 `(sigma1,sigma2)=(1,1)` 的 bra/ket，而当前 DQCP 只构造零 Cartan configurations（`src/so5_dqcp_spectrum.jl:135-136`）。

### 3.2 主要风险，按优先级排序

#### P0：模型混淆

`o5_ope.jl` 的结果属于六 flavour O(5) Wilson–Fisher 模型，不属于四 flavour SO(5) DQCP。两者 Hamiltonian、填充、parity 和调参目标不同。任何统一大表必须有 `model_id`，禁止仅凭相同的 SO(5) 表示名合并。

#### P0：DQCP OPE 模块完全缺失

现有 DQCP 表最多只能填 `Delta`，无法填用户 bootstrap 所需 OPE。必须先实现非零 Cartan sector、vector density 的 `l=0,1,2` 分量、矩阵元和论文规范换算。

#### P1：T2 群论换算未经可执行验证

O(5) 代码把 projector ratio 除以 `sqrt(2)`（`o5_ope.jl:85-86`），DQCP 论文对其选定 component 则是乘 `sqrt(2)`（`paper_reader/paper.md:1823`）。二者可能来自不同 normalized highest-weight state/component，不能直接断言某一方错误；但当前仓库没有 SO(5) Clebsch-Gordan/Wigner-Eckart 单元测试或推导元数据，因此 `lambda_phi_phi_T2_bootstrap` 是高风险 convention 字段。

#### P1：按能量序号 pick state

`pick` 只筛 `(ell,C2)` 后取第 `index` 个（`o5_ope.jl:32-37`），不检查 H/L2/C2 residual、近简并子空间或跨尺寸 overlap。level crossing 时 OPE 会跳到另一 operator；单个 raw eigenvector 的 OPE 也会随近简并子空间旋转。

#### P1：只取绝对值，丢失 mixed-correlator 符号

所有 OPE 都用 `abs`。这对单一 identical-scalar bootstrap 的 `lambda^2` 尚可，但不能支持 mixed correlator、CPT 中相对符号或闭环相位不变量。需要确定性 phase gauge，或输出 phase-invariant matrix-element loops/subspace vectors。

#### P1：有限尺寸 microscopic-operator mixing 未量化

用 vacuum-to-phi 比值可消去 vector density 的整体非普适归一化，但不能消去同一量子数下 `partial^2 phi` 和更高 vector primary 污染。论文也明确写出 `O(R^-2)` 修正，见 `paper_reader/paper.md:1259-1265`。当前 `1/N` 外推只有四个小尺寸、无模型比较或系统误差。

#### P1：fit/projection 失败后仍产出“improved”值

`generator_fit_accepted=false` 只发 warning，不阻止下游投影与 OPE。表生成器必须默认拒绝未 accepted 行；只有显式 `diagnostic=true` 才允许输出。

#### P2：conjugacy check 覆盖面有限

`o5_ope.jl` 只比较两个 ratio 与 normalization 的模；没有直接验证完整 rectangular matrix 满足 `O_- = O_+^dagger`，也没有比较多个 SO(5) weight component。Fitzpatrick 的 conjugacy check 只取前 6 个低态并允许一个整体相位，见 `o5_fitzpatrick_generator.jl:365-381`。

#### P2：private native ABI

`safe_fitz_get_eigensystem` 直接 `@ccall` FuzzifiED 私有 Fortran symbol，并依赖额外一列 eigenvector buffer 的版本特定 workaround，见 `o5_fitzpatrick_hotstart.jl:293-345`。项目虽然锁定 FuzzifiED 1.3.0 / JLL 1.2.4，但升级 Julia/JLL 前必须有 ABI smoke test。

## 4. 生成 bootstrap 目标“大表”还缺什么

建议目标不是先写一个更大的 CSV，而是建立以下模块；前 1-7 项都是阻塞项。

1. **Target registry / operator ontology**
   - 从 bootstrap 输出显式导入目标列表，而不是把目标散落在代码常量中。
   - 每个 operator 至少记录：`model_id, operator_id, SO5_dynkin, irrep_dim, ell, parity, primary_family, descendant_level, bootstrap_channel, expected_multiplicity`。
   - 当前仓库没有用户 bootstrap 结果的机器可读 manifest；因此除论文的 `phi,T,J,S,stress` 外，无法自动知道“同样算符”的完整清单。
2. **DQCP sector planner**
   - 支持零权和非零 Cartan/最高权扇区；按 operator/OPE channel 生成最小 source/target sector DAG。
   - 支持逐扇区 state budget、closure ceiling、断点续跑和确定性 merge。
3. **完整 SO(5) irrep decoder**
   - 用最高权/Dynkin label、dimension、C2 和 branching multiplicity 联合识别；保留 multiplicity/copy ID，禁止把 accidental degeneracy 合并。
4. **简并感知的 eigenstate tracker**
   - 在 H 近简并块内联合对角化 `L2,C2`；跨参数/N 用 overlap matrix 和 subspace principal angles 跟踪 operator identity。
   - 输出 H/L2/C2 residual、正交性、收敛状态和 cutoff closure。
5. **全自旋 conformal-tower classifier**
   - 把当前标量 `K^dagger K` 扩到所需 spin/irrep；实现 `P_mu,K_mu` 选择规则、descendant multiplicity、守恒流/应力张量 null descendant 检验。
   - 保留 raw energy eigenstates、K-projected primaries、mixing matrix 和 energy variance，不能只留一个标签。
6. **DQCP local-operator library**
   - 论文 gamma-matrix vector density及其 `GetComponent(l,m)`；必要的 singlet/tensor/current/stress probes；明确 source/target charge 和 `red_q`。
7. **OPE + SO(5) tensor-structure engine**
   - 先实现论文四项 `f_phi_phi_{T,J,S,stress}`，然后再扩展 bootstrap target triples。
   - 群论换算由测试过的 CG/Wigner-Eckart 数据驱动；同时输出 raw ratio、conversion factor、final convention、符号/相位信息和 Ward-identity central charge。
8. **Ising oracle pipeline**
   - 按朱伟工作在低 N 重现完整 sector/tower 和已知 OPE，作为 phase、球谐分量、descendant contamination、有限尺寸外推的集成测试；当前 quickstart 不够。
9. **有限尺寸与调参统计层**
   - 区分 protected calibration、bootstrap-assisted tuning 和 holdout observables。O(5) 当前 cost 把 `phi,S,T2` 的 bootstrap/MC target 直接放入拟合（`o5_vector_scan.jl:19-25,265-299`），这些量不能再作为独立验证。
   - 比较 `1/N`、曲率 `1/R^2`、irrelevant exponent 和 walking/CPT 模型；输出 cutoff、tuning、state-mixing、fit-form 四类误差。
10. **统一 artifact schema/provenance**
    - 每个结果带 `schema_version, code_commit/source_sha256, Project/Manifest hash, Julia/FuzzifiED/JLL version, N, couplings, sector, nstates/ncv/tol/threads, accepted`。
    - 现有 `probe_results`、`results_extended`、`results_fitzpatrick*` 字段已经跨版本不一致；protected-tuning 远端 CSV 又缺当前源码。没有 schema migration 时不能安全拼表。

推荐大表一行对应“一个 finite-size operator copy”，而非只保留外推截距。最小列组如下：

```text
provenance | model/coupling/N | sector/irrep/spin/parity | raw state/copy
primary-family/descendant-level | Delta + residuals + mixing/K2
OPE channel/raw matrix element/normalizer/CG factor/final lambda/sign
cutoff/convergence/accepted | extrapolation id + statistical/systematic errors
```

论文 Table-II 的 12 个低 primary 候选可以作为第一批 operator registry；bootstrap 核心至少应覆盖 `Delta_phi,Delta_T,Delta_S,Delta_J,Delta_stress` 和四个 `phi x phi` OPE。之后再纳入 `M_6pi,M_8pi,S_minus`、各 channel 的 next primary/gap 与完整 descendants。

## 5. 资源有限时最有效的优化

### A. 首选：目标最高权扇区，而不是全零权扇区重复扫描

DQCP 当前为得到表示信息扫描 20 个零权离散扇区。对 bootstrap registry 中已知 irrep，仿照 O(5) 的 highest-weight 方法直接构造目标 `(q1,q2)`，只求必要的 `Ry/P` 扇区。预期同时降低 basis dimension、去重复杂度和误合并风险。必须先用 `N=5/6/7` 对零权 branching degeneracy 做逐 level 等价验证。

### B. 自适应态数和两阶段求解

先用少量态定位目标与能量上界，再只对缺失 irrep/descendant 扇区提高 `nstates`，直到：

- target state 已出现；
- target sector 的最后一个 retained energy 高于所有 source state/OPE intermediate cutoff；
- 扩大 `nstates/ncv` 后 Delta/OPE/K2 子空间稳定。

当前所有扇区统一 `nstates`（DQCP `src/...:161-163`，O(5) `o5_vector_scan.jl:341-346`），会在无关小扇区浪费态数，又可能在高密度扇区截断目标。

### C. 固定 N/sector 复用 Hamiltonian 分量和低能子空间

O(5) scan 每个耦合点都重新从 terms 构造 `OpMat`（`o5_vector_scan.jl:336-346`）。Hamiltonian 对耦合线性，应缓存每个 sector 的 component sparse matrices/统一 sparsity pattern，然后快速组合；相邻参数点使用多向量低能子空间 warm start，而不是只缓存 ground state。

已有单向量 warm start 的实测总加速：N=6 为 0.998x、N=7 为 1.153x、N=8 为 1.004x，见 `comparison_summary.csv:2-4`。N=8 eigensolve 约 216 s、总时 621 s，说明只优化 ARPACK 初始向量不是主要矛盾。

### D. 本征矢流式存储，避免“全谱常驻内存”

- 谱 pass 只写能量、量子数、residual 和 state checksum；
- OPE pass 只重算/加载 registry 需要的 source/target subspace；
- 用 chunked binary/HDF5/JLD2（带 schema 与 hash）保存 selected eigenvectors，按 sector 加载后立即计算矩阵元并释放；
- 近简并态保存整个子空间，不能只保存任意单矢量。

量级示例：`N=8` 最大 O(5) 块 411,905，单个 96 态 Float64 matrix 约 302 MiB；`N=9` 最大块 4,290,137，48 态约 1.53 GiB。若同时持有多个扇区、L2/C2/H sparse matrices 和 OPE operators，很快超过普通工作站内存。

### E. 按内存预算并行，而不是无条件并发

- 扇区和参数点天然可并行；给每个作业先估 `basis_dim x (nstates+ncv)` 与 sparse operator bytes。
- 大块串行、小块并行；一个节点只让 FuzzifiED OpenMP pool 使用核，Julia/BLAS 设为 1，避免 nested oversubscription。
- 为 DQCP 增加 `--sector`、`--state-budget`、`--checkpoint` 和 merge-only 模式，适配 Slurm job array/多节点。
- OPE 跨扇区算子只在 source/target 两个 sector 同时需要时构造，计算 `v=O|source>` 后立即收缩，不保存所有 pair 的 dense matrix。

### F. 调参算法

- DQCP 低 N check 用一维 root solve `Delta_stress/Delta_J-3/2=0`，不做密网格。
- O(5) 二维调参先做稀疏 coarse grid，再沿低-cost valley 做 trust-region/Bayesian 或 continuation；把 protected quantities 用于 tuning，把 unprotected targets 留作 holdout。
- 每个点保存 overlap-tracked branch；不能仅按当前最低 cost 和能量序号选态。

### G. 何时转 DMRG/MPS

ED 用于 `N<=7` 全面对称/归一化回归，`N=8/9` 只求目标 sector；再大的系统若要外推，应考虑 orbital-chain DMRG/MPS。迁移前必须在相同 N 上验证 energy、`L2/C2`、matrix element 和 OPE convention；MPS 不能自动解决 primary 分类和群论归一化问题。

## 6. 建议测试清单

### 6.1 当前测试覆盖与缺口

- `test/runtests.jl:6-14` 只测 `L2->ell` 和少数 `C2->rep`；没有覆盖 `C2=10` 或完整 irrep decoder。
- `test/runtests.jl:17-24` 只读取预计算 `table2_comparison.csv`；它不运行 Hamiltonian，所以旧/错误来源的 CSV 也可能通过。
- `validate_o5.jl:6-38` 有 Casimir normalization 与 N=4 highest/Weyl 等价检查，但不在 `Pkg.test` target 中。
- `validate_o5_fitzpatrick.jl` 只测 N=6 accepted 案例；没有 fail-closed 测试。
- 没有 DQCP OPE、Ising golden、SO(5) CG、跨尺寸 tracking、CSV schema/provenance 或远端结果重放测试。

### 6.2 必加的快速单元测试

1. **完整 irrep 表**：给定 Dynkin label 检查 dimension/C2/最高权/零权重数；当前结果里的 `C2=10` 必须有明确标签或明确 ambiguity，不允许静默字符串 fallback。
2. **简并去重**：构造同 `(E,l,C2,P)` 的两个 operator copies，确保保留 copy multiplicity 和 sector provenance，不误合并。
3. **phase/scale invariance**：随机 rephase 三个态、缩放 microscopic density，OPE 模与 phase-invariant loop 不变；mixed OPE 的相对符号按 gauge 规则可复现。
4. **operator adjoint**：在 N=3/4 小基底上逐元素验证 `V_- = V_+^dagger`，并验证所有 source/target dimensions、`red_q` 和 forbidden matrix elements。
5. **SO(5) Wigner-Eckart**：用不同 weight/component 计算同一 reduced OPE，经过 CG 换算后相等；专门锁定 T2 的 `sqrt(2)` convention。
6. **projection gate**：`generator_fit_accepted=false` 或 `projection_accepted=false` 时，production API 必须拒绝输出 final OPE；只有 diagnostic API 可返回中间值。
7. **CSV/artifact schema**：所有输出必须有 schema/version/hash；旧 schema 通过显式 migration，不能由字符串位置猜测。

### 6.3 小 N 数值集成测试

1. **dense-vs-ARPACK**：DQCP/O(5) 在 N=3/4 对完整小块做 dense diagonalization，比较低能值、正交性和 H residual。
2. **守恒量**：数值检查 `[H,L2]`、`[H,C2]`、parity/Ry symmetry；对每个输出态检查 H/L2/C2 residual。
3. **简并块联合对角化**：人为/自然简并情况下重复不同随机初始向量，最终 `(ell,irrep,subspace)` 与 OPE subspace norm 不变。
4. **DQCP sector branching**：零权 20-sector 与最高权 sector 在 N=5/6 的能量、representation dimension/zero-weight multiplicity 一致。
5. **live Table-II smoke**：N=6 做快速 live solve；N=7 nightly 真正重算 12 项，而非只读 CSV。
6. **Ising oracle**：至少 N=6/8 重现 `Delta_sigma,Delta_epsilon,Delta_T` 与 `f_sigma_sigma_epsilon`；随后逐步加入论文的完整 primary/descendant/OPE golden 表。
7. **DQCP OPE low-N**：按论文四条公式分别用至少两个 SO(5) component 计算，比较 CG 后结果；验证 Ward identity 给出的 `C_J,C_T`。
8. **cutoff convergence**：对 spectrum/OPE/K2 分别增加 `nstates,ncv,anchor_nstates,target_nstates`，要求目标 subspace principal angle、lambda 和 closure margin 达标。
9. **cold/warm parity**：保留现有 warm-start 测试，并增加近简并边界下“比较子空间而非逐列 eigenvector”的断言。

### 6.4 产物回归

- DQCP：N=7 Table-II 最大误差 `<5e-4`，并新增 `C2=10` 解码、residual 和 expected multiplicity 回归。
- O(5)：N=4 highest/Weyl、N=6 direct OPE、N=6 accepted K2 四态窗；N=8 anchor=64 必须失败、anchor=96 必须通过。
- 远端：每个 artifact bundle 必须同时包含命令、stdout/stderr、资源统计、源码/Manifest hash、state-level 或可验证 checksum；当前 `N=10` 单行 CSV 不应进入发布表。

## 7. 建议实施顺序

1. 先模块化 DQCP workspace/sector solver，补 H/L2/C2 residual、完整 irrep ID 和 live N=5/6 tests。
2. 实现 DQCP 论文四个 OPE 的 low-N 版本，并用 SO(5) 多 component + Ising oracle 锁定 normalization。
3. 加 overlap/subspace tracking 和 fail-closed K2 classifier，生成 N=5/6/7 的 raw finite-size 大表。
4. 完成 DQCP 自动调参和 cutoff-convergence，再上 N=8 远端目标扇区；不要先追全 20-sector 大谱。
5. 最后接 bootstrap target registry、统计外推与 N>=9/HPC 或 DMRG。

在完成第 2 步前，仓库可以可靠回答“DQCP N=7 低谱是否复现 Table II”，但不能回答“bootstrap 目标 OPE 是否由 fuzzy sphere 复现”；在完成第 3 步前，也不能声称已经重新研究清楚完整 primary spectrum。

# dqcp_dmrg v0.0.1

四味 SO(5) DQCP fuzzy-sphere 模型的独立 DMRG 试验版本。目标是最低 V、S、T14 标量及 current/stress 能标锚点；高阶谱、完整 KK 和 OPE 继续由 TCC ED 路线负责。

## 归档状态 2026年10月16日

用户已因效率过低取消数值计算，求解器和监控进程均已退出。**不得自动续算或提交集群任务。** N=6 六态通过维数验收；N=8 真空完整结果仅到 χ3072，χ4096 在9轮扫描后取消，χ6144 未运行。保留 `results/N8_converge/CANCELLED_BY_USER.json` 与 `STOP_AFTER_SWEEP`。

详细记录与结果归档：`docs/dqcp_dmrg_v001_conversation_report_zh.md`。其中包含方法、失败试验、N=6 验收、N=8 取消记录、原版ED比较、内存与多核效率。按研究计划要求，最终交付采用 Markdown；Word/PDF 是撰写过程产物，不作为最终交付。

## 物理定义

- N 是最低 Landau level 的轨道数，链长 4N，粒子数 Ne=2N。
- H=Hden−g Hpair，接触赝势 [1]，配对矩阵 Ω13=Ω24=1。
- 精确保留 Ne、2Lz、Q13=n1−n3、Q24=n2−n4；没有固定四个单独味粒子数。
- V: C2=2,L=0,P=−；S: C2=0,L=0,P=+ 且与真空正交；T14: C2=5,L=0,P=+。
- 选态辅助算符 Haux=H+lambda_L L²+lambda_C C2；S 加真空投影惩罚。输出能量始终测量原始 H。
- current: (Q13,Q24,2Lz)=(2,0,2), C2=3,L=1；stress: (0,0,4),C2=0,L=2。
- delta_current=2 gap/gap_current；delta_stress=3 gap/gap_stress。T14 不是 stress tensor。

本版配置 g=0.9 只用于数值验证和容量试算。没有调临界点，没有无穷尺寸外推，也不把固定 g 的小 N 数值解释成已经确定的 CFT 维数。

## 环境与运行

独立 Project.toml/Manifest.toml 固定 Julia 1.11、FuzzifiED 1.3.0、ITensors 0.9.30、ITensorMPS 0.3.45。不修改 TCC 生产环境。首次运行执行 `julia --project=. -e 'using Pkg; Pkg.instantiate()'`。

```powershell
./scripts/run_local.ps1 -Config ./pilot_N3.toml
./scripts/run_local.ps1 -Config ./pilot_N4.toml
./scripts/run_local.ps1 -Config ./local_N6.toml
./scripts/run_local.ps1 -Config ./local_N8.toml
```

通用入口为 `julia --project=. --threads=4 scripts/run.jl config.toml`。配置 out 请改为实际输出目录。设置同一个独立 depot 后，完成后执行：

```text
julia --project=. --threads=4 scripts/validate.jl <输出目录>
```

`computed_validation_required` 表示仅计算完成。只有独立 validator 重读检查点、重算物理诊断并通过后才给出 `validated_at_recorded_tolerances`。未收敛的数值保留作性能与误差证据，不能纳入物理外推。

## 验证与限制

1. `scripts/tcc_bridge_gate.jl` 比较 TCC v0.2.7 的两段算符和直接四味算符。N=3、4 系数最大差 4.44e-16。
2. N≤4 的独立位串 ED 对原始 H 完整对角化，按 C2/L² 分类；不用 ED 波函数初始化 DMRG。
3. 逐级 chi 检查 H/C2/L² 残差、物理宇称、S 与真空重叠。标量 PH 用四站点精确收缩，并在小 N 与独立位串作用比较。
4. 残差由二阶矩计算会有双精度相消底限；小 N 的独立 Fock 残差不受相同相消影响。收敛标准见验证脚本，不以能量停止变化单独判定。
5. resume 校验模型、耦合、penalty、种子、cutoff、sweep 数与检查点 SHA；真空改变后 S 重做。代码支持阶段及每轮 sweep 检查点恢复，但本任务已取消，恢复必须有新的用户授权。
6. 当前标量宇称使用稀疏QN四站点PH收缩，已经与历史稠密/Fock实现交叉验证。尚未实现非 Abelian SO(5) MPS。
7. 本版不保证激发态窗口完备，不自动认定 scalar 都是 primary，不进行全谱计数。

## 公开代码和论文依据

- O(2) ED/DMRG 论文 v4，附录 C 与 Table 1：https://arxiv.org/pdf/2604.18705v4
- 原 SO(5) DQCP 论文：https://arxiv.org/abs/2306.16435
- FuzzifiED 固定公开提交：https://github.com/FuzzifiED/FuzzifiED.jl/tree/3c84750fa9c4f439f6e3c77e7f80fda2288f0f45
- 直接 DMRG 教程：上述仓库 examples/tutorial_ising_dmrg.jl
- 自动扫描教程：examples/tutorial_ising_dmrg_easysweep.jl
- SO(5) ED 模型：examples/so5_dqcp_spectrum.jl
- 论文相关 CPT notebook：https://github.com/Slava-Rychkov/conformal-perturbation-theory-for-fuzzy-sphere

截至2026年10月15日本次检索，尚未找到可确认对应 O(2) 论文完整 ED/DMRG 实现的公开仓库；CPT notebook 是相关解析代码，不是该文完整数值程序。最新 FuzzifiED 两个 DMRG 教程及 EasySweep 实现与本地1.3.0副本相同（统一换行后比较）；最新公开版号2.0.1不意味着新增 SO(5) DMRG 生产流程。

## 原计划与未执行部分

原计划是本地N3/4正确性检查、本地N6/8收敛与资源试算，再评估更大N。现已取消，集群N10及更大N未执行，g扫描与有限尺寸外推未执行。未来如重新授权，外推比较仍需固定QMC/bootstrap的模型、算符身份和假设；不能用V/S/T的目标数值调参后再把吻合当独立证据。

结果和验收依据位于 results/；综合报告位于 docs/。科学任务和环境准备任务在报告中分别标识。

## 已结束的高精度本地验证

用户曾要求先将 N=6、8 的 V/S/T 标度维数做到绝对变化不超过1e-4，再定稿文档；随后取消计算并要求归档。N=6 双标定对ED最大误差2.70e-8，χ1536→2048最大变化3.42e-7，验收通过。N=8 χ3072真空物理能量仍高于ED约1.57e-3，未通过。集群数值测试未提交，仅此前依赖准备4068完成。

`converge_N6.toml` 采用实测较优的8个Julia线程与BLAS1。`warm_start_dir` 仅复用同模型DMRG初猜，不导入旧收敛判据；`grow_start_dir` 用N−2的DMRG波函数加两端局部SO(5)singlet，保持电荷与内部表示，空间L仍需收敛。没有使用ED波函数初始化DMRG。

高χ维数任务可设置 `measure_h_variance=false`，显式记录H方差未测量，保留H均值、C2/L²二阶矩、实际电荷、归一化和稀疏PH收缩。使用 `scripts/measure_dimensions.jl` 重读检查点作轻量诊断，再由 `scripts/check_dimensions.py` 检查同步χ下六态、两种能标的相邻χ变化和实际ED误差均≤1e-4，并检查目标对称性泄漏概率界≤1e-4。此标签不同于原有严格波函数验收；不能把H残差未测量填成零，也不据此声称OPE波函数质量。

原始TCC N=6、8 六态ED已在本地独立计算并验证物理宇称，作为维数对照；这些参考计算与纯DMRG峰值内存测量分开保存。N=4公平对照中纯DMRG峰值工作集约1.31GiB，原TCC约0.79GiB，当前小尺寸没有DMRG内存优势。更大N必须先完成同精度比较。

# 逐根验证、构型与独立参考

[返回组件库](README.md) · [冻结协议](../../scripts/blind_protocol.md) · [验收代码](../../scripts/compare_blind.py) · [历史试验](../../results_cluster/v0.3.0/trials.tsv)

**先看失败反例。** N05-01（原附件 N05-01.json） 的 `runs.pair` 中，S 在追加两扫后能量漂移为 0，末两扫混合丢弃权重均低于 1e−19，完整 H 残差仍达 0.07832。对照 KeepOne 关闭（原附件 pair_off.json） 与 开启（原附件 pair_on.json） 的实际键维数、中心块数和逐态残差。此点已揭盲，仅作诊断。修复后重新选点从 N=4 开始。

## 在哪一层检查

| 问题 | 入口和返回值 | 可以验证什么 |
|---|---|---|
| 两根是否独立，物理能量是多少 | [paired.measure](../../fsdmrg/paired.py) 返回 `matrices,coeff,energies,L2,C2,skew,gram_error` | 重叠矩阵 G 的正定性、算符对称性、物理 H 在当前子空间内的能量和标签 |
| S 是否被同扇区其他态代替 | `max_aux_ritz,sector_floor,leakage_bound`，另查逐态粒子空穴宇称及独立谱序 | 能量界能排除非零角动量或非平凡 SO(5) 表示。同标签的谱序仍需独立核实 |
| 波函数是否真是本征态 | [verify_state.verify(d,kets,coeff,N,g,current)](../../fsdmrg/verify_state.py) 返回每列的范数、期望值和 `*_residual` | 在完整固定守恒量的 Fock 基底内检查，包含当前 MPS 子空间外的分量 |
| 独立的三态能量与标度维数是否通过 | [reference.jl](../../scripts/reference.jl) → [compare_blind.compare(config,freeze)](../../scripts/compare_blind.py) | 独立精确对角化（ED）、冷启动续算、连续运行均按冻结门槛比较。仅在批准揭盲后读预测与参考 |

**N07-01 的验收量级**　每态 H、L²、C₂、PH 残差 ≤1e−6，G 与单位阵的最大偏差及标签误差 ≤1e−7，三能量和 Δs 各自对参考的绝对差 ≤1e−8，续算与连续运行能量差 ≤1e−8，追加两扫后能量漂移 ≤1e−9。还要逐项核对逐键记录数、`0 < Ndav < 4000`、波函数范数、重构、扇区排除及参考自检。具体判据以该轮冻结的比较器为准。

**物理测量**　保留共同多根对象。测量副本用 [split_mps(ket,i,tag)](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py#L6645-L6678)，流用 `copy_mps`，调整至单站点中心。沿用 [ope.py](../../../v0.2.0/fsdmrg/ope.py) 的 `d.expectation(bra,mpo,ket)` 做全部非对角元。`d.get_identity_mpo()` 给出 G。对实矩阵解 [SciPy 1.13.1 的 E,C=eigh(H,G)](https://github.com/scipy/scipy/blob/v1.13.1/scipy/linalg/_decomp.py#L272)，每列满足 Hc=EGc、cᵀGc=1。用同一列计算 cᵀL²c、cᵀC₂c 和全向量。根顺序发生变化时核对物理标签及子空间重叠。目标态缺失时二维旋转无法补回。

**扇区判据**　当前接触模型、半填充、g≥0 才沿用 [下界推导](../../scripts/blind_protocol.md) 的 B=(2N−1)(2−2g)。要求辅助算符最大 Ritz 值严格小于 B+2 min(λL,λC)。归一化标量的错误连续对称性权重不超过 (⟨L²⟩+⟨C₂⟩)/2。它不检查同标签更高单态或离散宇称。验收时真空及 S 的 (L²,C₂) 为 (0,0)，J 为 (2,3)，三态相对真空的粒子空穴宇称都为正。

**独立定标**　将本次物理能量传入 [current_dimension](../../fsdmrg/summarize.py) 的 `{"vacuum":E0,"S":Es,"current":EJ}`。EJ>E0 时，Δs=2(Es−E0)/(EJ−E0)，Δs<3 等价于 F=2Es−3EJ+E0<0。若三条能量有绝对误差上界 ε，F 的界为 2εs+3εJ+ε0。迭代漂移、丢弃权重和残差本身不能给出这三个指定能级的严格误差界。[compare_tcc.py](../../../v0.2.0/scripts/compare_tcc.py) 用外部参考的真空和流定标，只供历史对照。

## N≥7 构型和全向量

**已通过到 N=7。** N07-01（原附件 N07-01.json）（`0256e50`）联合验证半串构型、真空和 S 双根、J 单根、全向量残差、重新启动和稀疏独立参考。四个预测角色均通过冻结比较。

**N08-01 未通过。** 原记录（原附件 N08-01.json）保留 `096627c` 的四份预测，用户指定参考改为 `a730a96` 的论文归档。追加冻结散列 `0f7ccc3c5a8b843e3eeccbc45ce852fdeae1ebd173cf9795d3c7eba6f9d8ecc6`，独立复核收据见[登记表](../../results_cluster/v0.3.0/trials.tsv)。三态能量及 Δs 与归档差异均小于 5×10⁻¹²，J 在连续和重启两组的 H、L²、P 残差却分别达 1.144×10⁻⁵、2.448×10⁻⁵、2.677×10⁻⁶，门槛为 10⁻⁶。作业 43513（原附件 N08-01-J-replay.txt） 对相同 J 检查点以原上限和无截断两次重放，二者一致，与原全构型测量最大绝对差 <1.7×10⁻¹³。可排除移中心的键维上限。剩余误差来源未定。此后在该点的复测只能作为公开诊断。

**生产预测一侧只走 Python。** [ed.sector_states(N,target)](../../fsdmrg/ed.py) 把 4N 位拆成两段各 2N 位，用 [model.charges](../../fsdmrg/model.py) 计算互补守恒量后拼接。返回升序、无重复、按轨道优先排列的 `np.int64` 数组。可直接交给 `np.searchsorted` 和 `ed.matrix`。无需用 Julia 参考生成构型，亦不调用 `ed.lowest` 或 `classify`。当前 Fock 核验支持 N=4–8。`paired.solve` 在 N=10、12 必须启用 `verification="sealed_checkpoint"`，测量物理哈密顿量并封存末态。带有 `verification_pending` 的结果不能通过比较器。

| 构型 | Python / FuzzifiED 对角量子数 (Ne,2Lz,Q13,Q24) | `_expand` 的 SAny 标签 (Ne,2sA,2sB,2Lz) |
|---|---|---|
| 真空和 S | (2N,0,0,0) | (2N,0,0,0) |
| J 最高权分量 | (2N,2,2,0) | (2N,2,0,2) |
| J 降至 Lz=0 | (2N,0,2,0) | 由降算符得到，保留 Q13=2 |

1. **从 MPS 展开**　[verify_state._expand](../../fsdmrg/verify_state.py) 复制单根，中心移到最右端，通过 `d.bw.bs.UnfusedMPS(ket)` 逐站点读取块。用 `ab.cg2` 计算 Clebsch–Gordan 角动量耦合系数，全部量子数传两倍值。将每轨道的站点味顺序 (1,3,2,4) 改为位串 (1,2,3,4)，味 2 和 3 同占时贡献负号。Q13=n₁−n₃，Q24=n₂−n₄。原生 [DeterminantTRIE 的 SAny 分支](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/determinant.hpp#L1651-L1671) 选择耦合路径，故 `get_csf_coefficients` 的单占索引不能当作上述 Fock 振幅。
2. **全残差**　用 `column_stack(basis) @ coeff` 形成 Ritz 向量并记录归一化前的范数。按列计算 y=Ov、μ=vᵀy、r=‖y−μv‖₂。O 依次为 H、L²、C₂ 和粒子空穴变换 P。实系数、实规范是当前约定。N07-01 用 `ed.matrix(op,states) @ V` 显式构造压缩稀疏行矩阵。开发版 [ed.apply_columns(op,states,V)](../../fsdmrg/ed.py) 直接对形状为 `(len(states),根数)` 的二维数组逐项作用，返回同形数组。两者共用 `_entries` 的费米子符号和索引，均过滤落在 `states` 之外的终态。跨扇区算符须用并集后切块。
3. **粒子空穴（PH）**　`_lower_current` 先将 J 用 L₋ 从 Lz=1 降到 0，检查降后范数平方等于 ⟨L²⟩，再归一化。`_particle_hole` 从全满态逆序湮灭，味映射 (3,4,1,2)，符号 (−,−,+,+)，保留费米子交换符号及复共轭。检查 P²=1，比较各态与真空的宇称乘积。来源是 [旧 oracle.jl 的 ph_image、fock_parity](../../../../older/pre-split/v0.0.2/src/oracle.jl)。
4. **扩容限制**　半串拼接节省枚举内存。新接口 `apply_columns` 省去收集全矩阵三元组，仍需完整构型与振幅。固定单项在合法输入上按位异或，保证该项内目标行唯一，跨项顺序累加。若合并多项，必须重新处理重复行。该改动晚于 N07-01，旧盲测不覆盖新路径。若确需标准迭代器接口，可再封装 [SciPy LinearOperator](https://github.com/scipy/scipy/blob/v1.13.1/scipy/sparse/linalg/_interface.py#L573-L595) 的 `matvec,matmat`。单次验证直接调用 `apply_columns` 即可。

### 用同一检查点比较两条核验路径

在独立进程中运行 [replay_verify.py](../../tests/replay_verify.py)。只使用已通过且已揭盲的原始集群试验目录，包含各代检查点。每次使用新 scratch。默认直接作用，追加 `--csr` 用压缩稀疏行矩阵。脚本调用同一套恢复、拆根和逐态测量接口，逐项核对原始记录，允许的绝对变化为 1e−10。

```bash
PYTHONPATH=. python -B tests/replay_verify.py "$released_trial" pair "$scratch_direct"
PYTHONPATH=. python -B tests/replay_verify.py "$released_trial" pair "$scratch_csr" --csr
```

作业 43446–43461（原附件 replay.jsonl） 用 `13fb5f7` 分别复测 N=4–7 的双根和流。N=7 双根核验进程的峰值从 3456716 KiB 降至 235456 KiB，核验用时从 31.12 秒变为 31.48 秒。流的峰值从 2039964 KiB 降至 217672 KiB。两种方法均在原检查点上测量，不重新优化。该对照支持核验阶段节省内存，尚未测得生产扫描的峰值变化。

作业 43467–43482（原附件 halves_replay.jsonl） 在 N=4–7 对两目标和两种作用方式重放。现在 `_expand` 缓存左右半链的收缩，在右半链逆序恢复磁量子数。构型过滤先用占据掩码，再按原次序累计费米符号。N=7 双根直接作用核验用时 8.45 秒，峰值 240032 KiB。16 项对照各字段最大绝对变化小于 9×10⁻¹⁵。计时只含核验。

### 超过 N=8 时的逐态核验

[verify_reduced.verify](../../fsdmrg/verify_reduced.py) 的前六个参数和返回字段与 `verify_state.verify` 一致。可按键传入 `mpos` 字典复用未简化或 `add_ident=False` 的算符，普通带恒等边界的对象由现有 `ab.build_mpo` 重建。调用 [checkpoint.final_states](../../fsdmrg/checkpoint.py) 在新 scratch 恢复末代并核对整段记录。若测量副本中心移动，关闭截断。按两套 SU(2) 耦合路径收缩，以分块 QR 分解同时保留 ψ 与 Oψ 的全部方向，最后直接求差向量范数。粒子空穴变换保留满态重排序符号，J 同样先降至 Lz=0。代价取决于每个量子数块内联合虚键宽度。

- [随机态测试](../../tests/test_verify_reduced.py) 及实测记录（原附件 qr_random.txt）覆盖 N=4、5 两目标、非平凡实组合、移中心前的范数和能量、含常数项的零残差。
- 已揭盲检查点重放（原附件 qr_replay.jsonl） 用 `tests/replay_verify.py RELEASED_TRIAL pair|current SCRATCH --reduced`，N=4–7 共 8 项最大绝对差小于 4×10⁻¹³。N=7 双根 QR 用 7.16 秒，进程峰值 459308 KiB。J 用 4.88 秒，峰值 360448 KiB。相同 N 下直接 Fock 作用的峰值更低。N=10 见下文，N=12 仍按单独协议封存。

**封存后的测量**　[scripts/checkpoint_checks.py](../../scripts/checkpoint_checks.py) 隔离运行，输入单个角色、原试验标识和原配置。作业 43527、43528（原附件 N08-01-qr.jsonl） 在 N08-01 已公开的两个末态上重放，QR 与 Fock 逐字段最大差分别为 2.46×10⁻¹² 和 1.70×10⁻¹³。复现误差小不代表 J 通过。

N10-01 和 N12-01 的预测源为 `a730a96`，验证器为补充目录 `amendment` 下的 `3fd2527`，整个目录含独立的 fsdmrg 包。预测作业依次为 N10 的 43490、43491、43494、43495 和 N12 的 43492、43493、43496、43497。两目录均在 research-cluster 的 `/work/example/dqcp_dmrg/v0.3.0/` 下。按顺序列出冻结摘要。

| 试验 | freeze.sha256 的 SHA-256 | amendment.sha256 的 SHA-256 |
|---|---|---|
| N10-01 | `4281b69cdb41ddfb5b6291da440f0186ef19c393b1da1687d23c57046e0c2019` | `b1c0ecafd34e01cd9a89fb60abd4a2004e53eaf48dfd0c9c93eac04118b36e72` |
| N12-01 | `2ef3582d1ba3e5d00c732a55d1abf3412c6466832a3dec034ad22a905d5a2d4e` | `2166e6b851677b52567a2c6ae50ebccb4330c3b612565b4befddc32ae640ef77` |

每个尺寸四份预测封存后先复核外层收据。核验授权 `verification_review` 绑定两项冻结摘要及四份预测封条和清单。以 `amendment/blind_trial.sh verify_ROLE FREEZE_ID CONFIG amendment` 调用四个独立核验作业，ROLE 替换为原预测角色。源文件临时只读，异常退出后核对源目录是否恢复 000 权限。补充脚本的 reference 和 reveal 也要带第四参数。最终收据应覆盖两组冻结摘要、核验授权、九组封条、清单、状态与资源。揭盲须另行独立审批。比较器通过预测文件散列将每个核验结果绑定到原角色。任何核验缺失均不得通过。

## N=10 揭盲记录

N10-01 原始比较（原附件 N10-01.json）于 2026-12-22 23:59:25 +08:00 完成，**未通过**。原四份预测截至 22:40:06 已全部封存。独立审查后用冻结补充包核验双根、双根续算、流和流续算，作业依次为 43887、43888、43889、43890。43891 只校验论文归档本尺寸的数据。47 项收据和九组封条经第二次独立复核后，43892 一次性揭盲。预测的 Slurm 终态已过保存期，保留原资源、状态、封条与核验前后清单校验，详见集群原目录 scheduler_note。四份核验均绑定对应预测散列。原检查点继续保留，后续同点实验只能作公开诊断。

g=0.9437，16 物理核。连续、续算各用自身三个能量定标，Δs 分别为 2.831859127 和 2.831858868。归档参考 2.831338019，连续计算差 5.2111×10⁻⁴，冻结容差 10⁻⁸。三个态的 H、L²、C₂、粒子空穴残差均超过 10⁻⁶。连续计算与续算的双根能量差也超过 10⁻⁸。不能将接近的比值视为整态收敛。

| 名义 M | 连续计算 Δs | 双根扫描秒 | J 扫描秒 |
|---|---:|---:|---:|
| 1000 | 2.894476990 | 594.8 | 221.0 |
| 2000 | 2.842068581 | 1790.3 | 286.2 |
| 4000 | 2.833371448 | 7560.0 | 725.3 |
| 6000 | 2.831862084 | 18615.8 | 1387.2 |
| 6000 追加零噪声两扫 | 2.831859127 | 3061.9 | 234.9 |

连续预测双根和 J 整程各 31711.2 和 2880.2 秒，进程峰值 11.05 和 10.24 GiB。独立分块 QR 分别用时 356.7 和 394.9 秒，进程峰值 26.95 和 34.16 GiB。双根局部求解计时占扫描的 98.33%。末两扫 S 态物理能量变化 −4.49×10⁻⁶，最终最大混合丢弃权重约 2.75×10⁻⁶。升档和追加扫描的影响差异明显，现有记录不足以区分具体遗漏方向。

## N=8 的 J 态公开诊断

以 [diagnose_current.py](../../tests/diagnose_current.py) 在独立目录运行 `PYTHONPATH=. python -B tests/diagnose_current.py INPUT CASE OUT`。INPUT 只需原预测的 `freeze.sha256`、`configs/blind_N8.json` 和 `current/checkpoints/generation_00000001/`。CASE 可用下表三项。OUT 必须全新。沿用相同首档检查点、随机数和 M=8192 的 8+2 扫。派生记录保留父标识，并将自身的 `freeze_id` 设为 null，禁止混入原盲测。原预测检查点不变。

作业 43536–43538 的完整测量（原附件 N08-01-J-diagnostic.jsonl）在已知失败后进行。目标是把各态自身的 H、L²、C₂、粒子空穴变换 P 的残差逐一压到 10⁻⁶ 以内。每组为单次测量，节点不同，耗时不代表统计显著的加速。

| CASE | 从首档恢复后的唯一改动 | H 残差 | L² 残差 | C₂ 残差 | P 残差 | 扫描秒 | 进程峰值 KiB |
|---|---|---:|---:|---:|---:|---:|---:|
| control | 原流程 | 1.14e−5 | 2.45e−5 | 3.12e−7 | 2.68e−6 | 83.95 | 5312780 |
| keep2 | 每个已有块至少保留两个可用方向，秩不足时保留全部 | 5.74e−10 | 2.44e−9 | 5.97e−11 | 1.87e−10 | 77.38 | 5345628 |
| svd | 末两扫改用直接奇异值分解 | 1.14e−5 | 2.45e−5 | 3.12e−7 | 2.68e−6 | 80.02 | 5384872 |

使用 [paired.sweep](../../fsdmrg/paired.py) 的单根测试参数 `per_block=2` 或零噪声档的 `decomp_type="SVD"`。block2 的 `TruncationTypes.KeepOne * 2` 与默认 Physical 标志相或，勿再同时加入 KeepOne。keep2 的末态最大键维从 5613 到 5646。此例支持块内保留方向不足的解释，尚不能定位具体缺失方向或推广至其他尺寸。

初版 `1a4d4c8` 读过比较文件的原始字节以计算 SHA-256，没有解析或传入参考值。`cc611a3` 将入口校验限定为预测输入，另可用 `PYTHONPATH=. python -B tests/replay_verify.py OUT_PARENT current SCRATCH --reduced --diagnostic keep2` 在独立进程用 QR 重测 `OUT_PARENT/keep2`。这条诊断路径不读取比较文件。

隔离复跑 43539（原附件 N08-01-J-isolated.json） 仅在 `dev-j8-isolated-01` 暂存上述三类输入，目录内无比较文件、论文表或 ED 向量。keep2 升档后全构型 H、L²、C₂、P 残差分别为 7.72×10⁻¹⁰、2.53×10⁻⁹、7.62×10⁻¹¹、2.09×10⁻¹⁰。先保存预测文件摘要，再启动 QR 复核，最大字段绝对差 2.06×10⁻¹³。二者共用物理模型和同一末态。求解进程 133.4 秒、峰值 5355612 KiB，其中 10 次扫描共 72.8 秒。独立复核进程 19.9 秒、峰值 1611296 KiB。该点的已知答案不能恢复为未知，原 N08-01 的失败及后续样本的冻结选择均不变。

## 论文系列的归档参考

[paper_reference.py](../../scripts/paper_reference.py) 复用[论文表 VI](https://arxiv.org/pdf/2611.20214) 对应的[正式数据 v1.0.0](https://github.com/dantengs/dqcp-vst-mixing-data/tree/v1.0.0)，DOI [10.5281/zenodo.24073249](https://doi.org/10.5281/zenodo.24073249)。先封存本尺寸四份预测。在参考侧运行 `python scripts/paper_reference.py pack ROOT N OUTDIR`，ROOT 为本地 `C:\projects\DQCP_vstmixing\dqcp-vst-mixing-data`，OUTDIR 必须全新。仅传送该尺寸的表行、原始谱、宇称和清单至 `paper_input/`。集群参考角色用 `check` 核验固定散列、能级次序、标签、残差、归一化，写 `reference/result.json`。N=10 用发布表的 v0.2.7 来源，旧 TOML 仅供历史查询。

原始谱 X 是分组交换标签。物理宇称 P 从 parity.csv 的 block 窗口获得。J 在论文里取 (sA,sB)=(0,1)，对应 DMRG 的 (1,0) 简并分量。参考 L 是精确分块，未提供 L² 数值残差，谱序核对限于发布的块。预测仍须有 H、C₂、L² 和 P 全部残差。两个方法用各自的三能量独立定标。

## 跳过不压缩行数的 QR

[verify_reduced.verify](../../fsdmrg/verify_reduced.py) 的可选参数 `skip_wide=True` 只作用于每半链的中间块。将同一输出量子数扇区内的所有根和算符通道组成 h 行 w 列矩阵 B。若 h ≤ w，经济型 QR 的 Q 为 h 阶正交矩阵，R 与 B 同形，BᵀB = RᵀR。直接使用原行基底也保留全部列内积，包括不同根和通道的交叉项。后续仍按同一扇区共同变换。h > w 的压缩、中央通道求和与最终 QR 全部保留。算法不做奇异值截断。

- 随机态用 `PYTHONPATH=. python -B tests/test_verify_reduced.py 4 pair SCRATCH --skip-wide`。另测 current、N=5、常数项、粒子空穴变换与原态不变性。N=6 对已公开双根和 J 分别执行检查点回放。
- 已公开性能样本用 `PYTHONPATH=. python -B tests/replay_verify.py ../central01/open-43586-core32 pair SCRATCH --reduced --open-pair --skip-wide`。去掉末项得到原 QR。每个进程使用全新临时目录，读取同一个末代副本。逐根逐项与原 Fock 结果比较，容限 10⁻¹⁰。达到复现容限仍须单独核对 10⁻⁶ 残差线。日志中 failed_residuals 非空表示原样本未通过相应物理检查。
- 复核 43653（原附件 qr-wide-43653.json） 汇总 `optqr1`（d8c33f9）与 `optqr2`（d4ad5a2）。后者增加非有限参考值、残差跨线和回放目录检查。43643–43644 为随机态，43645–43647 为 N=6、7，43648 为 N=8 原、快、快、原四次，43649 为 43590 失败样本。43650–43652 独立复验日志与判定。原始输出和汇总脚本记录保存在集群。未接入现有封存核验。

## 早期独立参考与可选组件

[参考入口](../../scripts/reference.jl) 为 `julia --project=PROJECT scripts/reference.jl N g OUTPUT [--sparse]`。仅在隔离的参考角色使用。N=4–8，N≥7 自动选稀疏路径，输出新 JSON，按 E0、Es、EJ 排列。模型沿用 用户的谱程序（原附件 so5_dqcp_spectrum.jl） 和 [FuzzifiED 的 SO(5) 示例](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/examples/so5_dqcp_spectrum.jl)。`GetDenIntTerms(N,4,[1.0])` 加 `GetPairIntTerms(N,4,[-g],omega)`，此处 omega 取 i−j=2 的单边矩阵，与 Python 相转置。只在当前接触相互作用下，交换两个产生指标和两个湮灭指标的负号相消。不可直接外推到任意配对势。

- **独立选态**　`Confs(4N,[2N,0,0,0],qnd)` 配合 `Basis(cfs,labels,symmetries)`。标签依次为 PH、两组味旋转、组间交换与绕 y 轴旋转 π。标量取 `[1,1,1,1,1]`，流取 `[1,1,-1,0,-1]`，其中 0 表示不再分解交换。参考用 Lz=0 的流分量。通过 `GetL2Terms(N,4)`、`GetC2Terms(N,4,:Sp)` 再判别。
- **稀疏谱窗**　`h=OpMat(Operator(basis,terms))`。[GetEigensystem](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/src/core/opmat.jl#L129-L138) 返回本征值与列向量。`low_spectrum(h,target,rng)` 对目标扇区请求 24+1 根，其余取最低根，维数不大于 Krylov 空间大小时转完整稠密解。逐根检查原始残差、Gram 秩，再在原空间用广义本征问题重对角化并复核谱与正交性。部分谱丢弃边缘能级簇，`select_label` 检查子空间封闭性，`labeled_states` 依次分解 L²、C₂、H。缺根、简并未解、秩亏或残差超标均停止。
- **公开样本回归**　`0bba630` 的稀疏入口在 N=4–6 与原三能量对照通过（作业 43436–43438）。`c6759ec` 的半串生成与旧枚举在 N=4–6 共九个扇区逐项对照通过（43439）。两项据开发会话记录，覆盖范围与 [独立试验登记表](../../results_cluster/v0.3.0/trials.tsv) 分开。更大 N 整体验收查登记表。
- **源码候选，仅作独立诊断**　取 `reference` 中同一组对角量子数 `qnd`，将表中任一目标传给 [Confs](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/src/core/confs.jl#L48)。`cfs.conf` 为第 o 模对应第 o−1 位的 Int64 列表，`Basis(cfs)` 保留构型顺序。与 Python 比较要显式对齐顺序及振幅。用 [Operator(bs,terms)*v](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/src/core/operator.jl#L46-L85) 可直接作用于单列，无需组装矩阵。[GetLzLpTerms](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/src/models/opterms.jl#L245-L256) 返回 `lz,lp`，跨扇区用 `Operator(bsJ,bsJ0,lp')*v`。实向量的 PH 可对照 [Transf(bs,GetParityQNOffd(N,4,[3,4,1,2],Dict(1=>-1,2=>-1)))*v](https://github.com/FuzzifiED/FuzzifiED.jl/blob/99756e54656d316868042c340182c3c29fe49934/src/core/transf.jl#L37-L69)。不要把这里的 Julia 数据回流给盲测预测。
- **大尺寸候选**　[旧版 mps_parity_sparse](../../../../older/pre-split/v0.0.2/src/parity_sparse.jl) 在四个单模站点上收缩 16 项置换门。[旧版 observable](../../../../older/pre-split/v0.0.2/src/solver.jl) 用 [ITensorMPS](https://docs.itensor.org/ITensorMPS/stable/MPSandMPO.html) 的 `inner(A,psi,A,psi)` 测二阶矩。两者均需适配双 SU(2) 约化基底。block2 有 [expectation(...,stacked_mpo=...)](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py#L7205-L7264)，该路径不支持 MPI。须在公开小样本检查算符乘积、常数、相消误差和内存，尚不能替代冻结的全向量验收。

**版本核对**　research-cluster 使用 Julia 1.11.7，安装源位于 `/work/example/dqcp_dmrg/depot/packages/FuzzifiED/TI4R3/src/`。[Julia 注册表](https://github.com/JuliaRegistries/General/blob/master/F/FuzzifiED/Versions.toml) 的 1.3.0 树 `1098d72c41271978ecb1053b137cf374f8b21824` 对应 [提交 99756e54](https://github.com/FuzzifiED/FuzzifiED.jl/tree/99756e54656d316868042c340182c3c29fe49934)。已核对 `core/confs.jl` 和 `core/operator.jl` 与该提交文件 SHA-256 一致。按此提交查源，避免误套其他版本接口。

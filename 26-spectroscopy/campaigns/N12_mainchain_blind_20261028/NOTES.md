# N12 主链盲分析：数据就绪与来源缺口

核对日期：2026-10-28。仅做本地文件与远端小型日志、配置、SHA的只读核对；没有集群写入、Julia计算、导出作业、提交或取消，也没有取GB本征向量。

## 结论

主链3889、ope3 3663与宇称3675均有真实完成收据。**3675已经处理完成后的统一主链12个块，无需因旧交接记录而重做一次宇称。** 但已定位的fullQ仍来自旧shadow；当前本地staged KK/OPE输入也仍是shadow，因此还不能据此直接宣称新的主链OPE盲分析输入就绪。

| 内容 | 核实状态 | 下一步 |
|---|---|---|
| 3889 spectrum/KK | 主链12blocks，411 projected states，阶段均done | 新的只读导出并绑定源身份 |
| 3675 parity | 12block+12target窗口，1072raw行，411KK模式，0mixed | 直接复用新宇称表并在导出中绑定 |
| 3663 ope3 | mainchain输入、r4及halfL3已完成 | 接收新的归一化/命名通道小表；保留v023身份 |
| 5537 fullQ | 仍绑定旧shadow，758行/13边 | 新主链fullQ缺口；不能将旧矩阵更名当新结果 |
| 本地N12输入 | KKmeta仍记录N12_shadow_20261024 | 新建有版本的输入根，不覆盖初步版 |
| 两套raw分类门槛 | 延续0.9/.85 | 输入缺口闭合后独立新配置、新结果运行 |

## 3675可复用的实证

实际脚本`review/parity_20261013/N12.sbatch`传入：

`results/supp_v0116_20261012/N12/coverage_run.toml`

而不是旧shadow配置。实际日志逐个列出三个整数扇区的L0–3共12个block，以及12个target窗口，随后打印：

- PARITY_KK modes=411，mixed_at_0.25=0。
- PARITY_DONE rows=1072，vacuum_raw=1，max_residual=1.4230589135094317e-10。
- OPE3_PARITY_JOIN rows=234，conflicts=0，unmatched_half=0。

`parity_summary.toml`的run字段明确指向主链；其N=12、g=1.0092383457693275，411模式与主链最终manifest一致，更新时间为10-28 03:21:59 CST。旧shadow宇称是840raw行、389KK模式，不能混用。

新表位置：

- `/nfs/work/researcher/Tcc_v0.0.1_20261011/results/parity_20261013/N12/parity.csv`
- 同目录`parity_kk.csv`及`parity_summary.toml`。

raw与KK模式是不同域；fullQ应绑定`parity_kk.csv`，盲分类读取`parity.csv`。各自SHA在JSON中分别记录。此宇称收据没有额外的逐本征系统SHA清单，新导出仍应核对窗口能量、C2、列顺序/规范及来源digest；若输入改变或核对失败，才需重新评估宇称，不能跳过身份检查。

## ope3的v023/v027兼容性

独立读取了远端两版SHA及diff，确认方法文档第9节的记录：

- `edges.jl`、`ZhouGenerator.jl`、`model.jl`、`seglib.jl`、`kkstage.jl`逐字节相同。
- `src/ope3.jl`仅新增half_only选项和默认false的提前返回分支。
- `bench/ope3_run.jl`只在half_only=true时跳过整数基，及调整相关打印。
- 3663实际opts没有half_only，走完整路径；日志命令确实使用code_v023。

因此在所查文件范围内，3663完整运行路径与v027兼容，不需要因为版本标签不同就重跑。历史producer仍应记v023，不能改标v027。此源码兼容结论不是对每个历史缓存边payload身份的独立认证。

## fullQ缺口为何仍然存在

已查`results/fullQ_20261024/N12/run_manifest.toml`仍记录：

- run=`results/N12_shadow_20261024`。
- rows=758，edges=13，rank_max=3。
- parity SHA是旧shadow的KK宇称，非3675的新表。
- 更新时间10-25 15:45，早于主链3889、3663与3675完成。

当前本地`blind_pd_pipeline/inputs/kk_export_20261021/export/N12/meta.json`同样仍指向shadow；OPE meta仍来自该旧fullQ。named ope3表及halfL3完成并不自动提供blind fullQ/StageB所需的原始矩阵边。

若想复用部分旧fullQ边，必须逐边证明source_Q、target projection、raw列顺序/规范及窗口digest一致；同g或能量接近不足以直接复用。不能将旧shadow fullQ与新统一KK混接后作为新主链结果。这里仅核对了已知路径及本地staged输入，没有声称已穷尽所有未登记远端输出根。

## 剩余物理覆盖限制

3889补齐了(0,0)L3→L4的边，不能继续原样沿用旧shadow“18个unknown”的计数。新分析需按新守护源逐态分类；当前记录仍指出该块C2=14没有guarded source，缺信息不可填零。

N12主链仍只覆盖(0,0)/(0,1)/(0,2)的L≤3 source，并非全部SO(5)或角动量扇区。部分L4数据仅作target守护。3663虽算完halfL3，但本地现有blind StageB half输入仍仅N5–11，不能把“half谱已完成”写成“half12 blind export已具备”。主链整数盲分析可明确维持half N5–11，若另纳half12需独立准备其导出。

本次没有执行任何缺口补算。完整远端路径、SHA、时间和本地来源记录见同目录`provenance_notes.json`。

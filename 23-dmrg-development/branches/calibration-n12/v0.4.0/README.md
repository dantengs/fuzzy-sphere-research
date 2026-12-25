# SO(5) DQCP 多目标 DMRG v0.4.0 与有限尺寸定标

本工作树汇总 `feature/dqcp-dmrg-n10-calibration`、`feature/dqcp-dmrg-n12-calibration` 和 `feature/dqcp-dmrg-n14-calibration`。按物理能量检查应力张量 T 的归一化，把标量 S 留作独立预测。

- [N=10 两端定标与独立冷启动](../../../main/v0.4.0/results_cluster/calibration_n10/README.md)、[N=6 小尺寸检查](../../../main/v0.4.0/results_cluster/calibration_n6/README.md)及[运行顺序](../../../main/v0.4.0/scripts/calibration/README.md)。
- [低阶扫描与线性外推](../../../main/v0.4.0/results_cluster/calibration_n14/低阶扫描.md)、[N=12 四点](../../../main/v0.4.0/scripts/cal12/PLAN.md)、[N=14 方案](../../../main/v0.4.0/scripts/cal14/PLAN.md)和[直接预测标量维数](../../../main/v0.4.0/scripts/cal14/SCALAR.md)。
- [跨尺寸预测与单点修正](../../../main/v0.4.0/results_cluster/finite_g/README.md)及[标量局部插值与留出检验](../../../main/v0.4.0/results_cluster/scalar_response/README.md)。自 2026-12-23 19:48 起 ED 只读取既有数据，后续数值工作使用 DMRG。
- [耦合、键维与扫数联动](../../../main/v0.4.0/results_cluster/fastg/README.md)、[跨点恢复与复核](../../../main/v0.4.0/scripts/fastg/README.md)及[三项分支试验的取舍](../../../main/v0.4.0/docs/定标成本与优化取舍.md)。

从 `feature/dqcp-dmrg-v0.4.0-joint` 保留[严格 L=0 整扫对照](../../../main/v0.4.0/docs/joint_benchmark.md)和 [S/T 分离检查](../../../main/v0.4.0/docs/joint_kernel.md)。通过 `tests/joint_sweep.py` 运行成对测试。主程序默认采用 P0，严格联合原型未用于 N=10 的定标。

本版面向半填充的真空和标量 S。DMRG（密度矩阵重整化群）在一个共同基底上优化两根。开发分支 `codex/dqcp-dmrg-v0.4.0`，起点 `557a3eb`。它与 [v0.3.0](../../../main/v0.3.0/README.md) 并存，旧版仍提供模型、原生乘法执行器、独立核验和公开基线。

- [可开发项目和否决记录](docs/可开发项目.md) 按 P0、P1、P2、P3 排列。
- [组件库](docs/components/README.md) 按用途定位实现、来源和测试。
- [验证和性能报告](../../../main/v0.4.0/docs/P0验证.md) 包含小 N、N=10 及实验限制。[比较口径](../../../main/v0.4.0/docs/benchmark.md) 定义严格验收与历史非劣。
- [早期测试原件](../../../main/v0.4.0/results_cluster/qa/README.md) 和 [环境重放](../../../main/v0.4.0/results_cluster/fastenv_replay/README.md) 保留了开发中的失败样本。

## 约化和截断

每个完整轨道的四个费米子模式组成一个站。单轨道按粒子数 0 到 4 分解为 1、4、1⊕5、4、1。切口标签为 `(n,a,b,2Lz)`，其中 n 是该块粒子数，(a,b) 是 Spin(5) 最高权，最后一项是轨道磁量子数的两倍。全局半填充有 2N 个粒子。配对块的标签是 `(2N−n,a,b,−2Lz)`。每个内部多重态只存重数空间的系数。交换耦合顺序时显式保留相位和费米子符号。

求解固定总磁量子数为零，局部对角化用 $H+8L^2$。$H=H_d-gH_p$ 采用旧版的密度与配对约定，$L$ 为轨道角动量。内部对称性严格投到单态，轨道旋转群 SO(3) 的约化尚未完成。不得用辅助能量替代物理能量。当前未求流 J，不能由此给出三目标盲测结论。

1. P0.1 顺着左右环境递推约化算符，借用 v0.3.0 的分块矩阵乘法计划做局部作用。矩形更新只压缩输入腿，用于构造未截断的两轨道物理像。
2. P0.2 对真空、S 等权，按各块拼接矩阵的奇异值选共同方向。重数空间已包括归一化单态耦合，排序权重为每个奇异值平方的一半。求解后的保留上限按多重态副本数计。每一单向扫穿过 N−1 个相邻完整轨道对，记录两根在每个切口的弃重。
3. P0.3 对迁移后的两个向量取共同张成空间的正交投影 $P$。两侧先保留现有支撑，再用 $(1-P)H\psi_i$ 在完整两站窗口内补充方向。两根可能尚未正交，投影用实测 Gram 矩阵。扩充后求解，再按共同上限截断。局部残差只用于选方向，最终残差由另一个进程在全态空间核验。

`--krylov` 冷启动从所有轨道都占据相同两个味道的行列式出发。由于泡利不相容，轨道升降算符均将它湮灭。Spin(5) 单态投影与轨道转动对易，投影非零时得到 $L=0$ 的向量 $F$。初始基容纳 $F$ 和 $HF$，再补可达扇区及固定种子的随机正交列。它没有读取精确对角化（ED）参考态。仅在初态中加入这个方向不能保证求解全程保持 $L=0$。

## 在 research-cluster 复现

从干净检出目录 `dqcp_dmrg/v0.4.0` 运行 `bash tools/stage.sh <新目录名>`，进入脚本打印的快照目录。脚本只导出已提交源码，复用已编译的原生动态库，先核对 C++ 源码。若库不可用，可在独立旧版源码副本按 [原构建命令](../../../main/v0.3.0/tests/native_action.sbatch) 构建。批处理使用既有 venv_block2、block2 0.5.4、NumPy、SciPy、OpenMP 和 MKL。原生库和命令所需文件均列入 inputs.sha256。正式快照保留原始字节，重新检出后即使只有换行变化也应新开目录。

以下命令按组执行。先看计算节点余量，每个 start 完成后再 verify。小 N 核验通过才运行 N=10。示例与本轮实际配置一致，作业号用自己的结果替换。本段命令仅覆盖小尺寸和 N=10。新 N=12 作业使用独立的 scripts/cal12 入口，不能指向旧版盲测目录。

```bash
sinfo -p normal -N -o "%N %C %e" | grep epyc9755
sbatch -c 4 --mem=3G scripts/run.sbatch -m spin_dmrg.run start 6 k6 --krylov --init 128 --cap 256 --extra 256 --count 8
sbatch -c 4 --mem=3G scripts/run.sbatch -m spin_dmrg.run verify 6 k6
sbatch -c 8 --mem=5G scripts/run.sbatch -m spin_dmrg.run start 8 k8 --krylov --init 480 --cap 2400 --extra 1600 --count 6
sbatch -c 8 --mem=5G scripts/run.sbatch -m spin_dmrg.run verify 8 k8
sbatch -c 16 --mem=10G scripts/run.sbatch -m spin_dmrg.run start 10 k10 --krylov --init 640 --cap 3000 --extra 2100 --count 6
sbatch -c 16 --mem=18G scripts/run.sbatch -m spin_dmrg.run verify 10 k10 --generation 6
sbatch -c 1 --mem=1G scripts/run.sbatch tools/compare_scan.py k10/verified-${verify_job}.json --archive /work/example/dqcp_dmrg/v0.4.0/verify-dev-01
```

- `--init` 是冷启动各键的初始副本上限。`--extra` 是左右每侧的临时候选数上限。`--cap` 是求解后保留的副本上限。这三个数的含义不同，扩充时局部问题的维数会更大。N=10 要求有界预扩充。小 N 取 `--extra 0` 可以做完整两站对照。
- `--count` 是本次追加的单向扫数。把 start 改为 resume 即可在原快照续算，保留相同的物理参数、初态选项、扩充数、子空间、核数和源摘要，可增大保留上限。默认恢复最新有效完整代，损坏时有警告。核验时显式指定代号会拒绝损坏代。
- 结果位于运行目录的 config.json、checkpoints/generation_*/、verified-*.json 和上一级 job-*.out。核验在每根上检查物理能量、对称性、全态残差和重构一致性。比较器复核日志、每代摘要、所有切口、真实局部残差、计时及峰值。回滚过的轨迹需单独审计，不可把遗弃开销计为零。
- 资源限制是调度申请。实际求解和核验峰值分别采自 Linux 进程最高常驻内存。重新扫描更大的键维时仍需独立观察峰值。

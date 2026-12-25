# DQCP v2 单核计时与物理回放方法

本目录仅供性能和一致性实验。所有候选都通过独立进程在内存中挂接到冻结版 Python 驱动。没有覆盖生产包、旧检查点、原有 Slurm 作业或生产共享库。N=8、12 只覆盖 Stage-1 主组，g=1，Δτ=0.04，Gaussian 场，两个重要性桥，全通道测量。电流单通道、不同锚点、不同场分布和多节点吞吐要另测。

## 数据与计时

- ResearchCluster 上轮冻结目录为 `/scratch/researcher/dqcp_v2_native_bench_20261211.F99AKB`，本轮目录为 `/scratch/researcher/dqcp_profile_20261212.t7Zn3I`。运行环境为 `epyc7j13-256-1`，GCC 11.5.0，Python 3.9.25，NumPy 2.0.2，OpenBLAS 单线程，C++17、`-O3 -march=znver3 -ffp-contract=off`。未启用 fast-math。源码与库散列见 manifest.json。
- [上轮驱动](../../../../01-so5-pqmc/20261211-v2/results/so5_v2_native_cluster_20261211/release_driver/benchmark_native_chain.py) 负责读取点计划。N=8 为链 (0,1) 和 (2,3) 两个双链 worker，根种子 2026121101，268 片、84 对端点、800 次热身。N=12 为链 0 和 1 两个单链 worker，根种子 2026121301，328 片、104 对端点、1000 次热身。每条链都有 720 次生产 sweep，每隔两扫测量一次，120 次测量一块，共三块。随机流由根种子、`stage1_N{N}_g1.0_main` 和链号共同确定。
- [函数计时](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/profile_chain.py) 记录调用次数、含子调用的秒数和扣除直接子调用后的净秒数。主表从父项扣除子项再汇总，避免重复相加。大量细计时本身有成本，整链比值另用 [三核对照](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/rotate.py)，每 10 秒轮换一次，每进程只使用一个物理核。结束早的进程退出，其余进程继续轮换。每组计算均值后再取时间比。每个版本有计时器、轨迹记录和 CPU 迁移成本，未计入 JIT、文件保存、排队以及集合统计。
- [三组整链](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/trial.py) 的 current 用上轮最终版，sampler 仅换采样热循环，both 在 sampler 上加测量端 C++ QR 历史及自旋收缩。每组根目录为 `paired/case{0..3}/{current,sampler,both}/N{N}_r{0,1}/greens`。各组 `timing.json` 中的 greens 指继承的基准驱动配置，具体挂接版本看目录和 `trial.json`。case 0、2 为 N=8，1、3 为 N=12。
- 两次双核轮换将 both 作为共同对照，分别检验 [仅按分量触发的扩展精度](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/guarded/spin_guard.cpp) 和 [兼顾 M 平均的改进版](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/mean/spin_guard.cpp)。前者结果在 `guarded/case*`，后者在 `mean/case*`，对应普通版在 `guard_comparison/case*` 和 `mean_comparison/case*`。各轮扩展精度库另见对应目录 `case*_guard.json`。对照两次重复的所有数组都纳入精确检查。跨轮速度比只作辅助参考。
- [原生调用计时](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/diagnose.py) 另在相同链前 16 个 sweep 用 [计时构建](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/build_timed.py) 包裹每个 BLAS/LAPACK 调用。前缀中对照无计时构建的场、局部接受、目标和重加权。占比的分母是这 16 次采样时间，三次集体重叠检查仍由 Python 调 NumPy，未列入原生调用数。

## 数值约定

1. [采样](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/native_hooks.py) 使用原先逐链 NumPy 随机流。每片仍按 Gaussian 后 uniform 的顺序抽样，先批量计算局部候选层，每片旧场在该片接受前不变，步长到扫尾才调整。集体候选从完整局部扫描后的场生成。[有序接受循环](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/sampler_probe.cpp) 逐片更新三个分支的已接受前缀，严格在中点插入旋转。先分别算旧、新混合权重，再按接受位选择，省去第三次 logsumexp。桥权重系数仍为 1、1/8、1/8，观测使用裸权重除以混合权重。
2. 所有相关 QR 均为复数薄 QR。重叠与 R 保留 SVD、条件数上限 10¹⁰、正最小奇异值或重叠下限、QR 残差门槛 10⁻¹¹。局部推进和历史的残差分母分别下限取 1 和 double 最小正规数。沿用原集体近阈值重算与中点失败恢复。局部判定距离小于等于 `64 ε L (1+|log π_old|+|log π_new|)` 时实验直接报错，未做静默接受或拒绝。这个阈值用于排查数值敏感性，不能保证所有路径的严格舍入界。生产化应保存该扫随机流和原始场，以便在此处回退到参考实现。
3. 多端点 Green 只替换历史生成。J 伪幺正、对偶、切面残差和行列式极差检查、三角求解、按链 DD 精化仍执行原逻辑。singlet 与等时能量仍用原有 Numba 实现。高精度矩阵乘仅用于抽查。
4. [自旋收缩](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/spin_probe.cpp) 令 X=JG，H↓=J G† J=J X†，单体算符 C=JA，故原迹为 tr(C† X C X†)。张量使用 C=JB，令 Y=XX†X 和 F(P,Q)=tr(C† P C Q†)，两个交换迹经循环置换分别为 F(X,Y) 与 F(Y,X)。[打包代码](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/spin_probe.py) 对每个算符逐列检查稀疏性、实性和与 J 对易，保留 8 个通道的 22 个 M 分量、两端一点和等权平均。代数化简、跨端点批处理及稀疏结构均计入实测。
5. 对 T 和 dT，当 ‖G‖_F⁴ 大于 4096 倍的 `max(1, min |分量或 dT 平均值|)` 时，第二版把该端点四个张量分量用 long double 重算，最后输出 complex128。这个经验触发条件与原 Green 的 DD 门槛相互独立。实验要求 long double 至少有 64 位有效尾数，采用 double 同精度 long double 的编译器需要另行实现。
6. [本地核验](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/verify.py) 检查散列、参数、每扫随机状态摘要、局部接受位、集体接受位、步长、末场、DD 标记、逐测量原始值与 B1–B3 权重和分子。现版集体接受由集体提议的首层矩阵和最终首层是否逐元素相同判定，在原型中与直接记录的集体接受位逐次交叉核验。严格对照包含诊断数组。不同算法间的普通对照只排除六个 `worst_*` 极值定位与诊断数组。整数、布尔、随机状态、场和步长必须相同。其余数组逐元素用 |x−y| / max(1, |x|, |y|) ≤ 10⁻⁹，另保留绝对差。
7. [前缀、Fock 和 DD](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/probe_checks.py) 包括小系统独立 Fock 构造。 [高精度复算](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/audit_mp.py) 对六条链各自保存的最大条件数场及历史 N=4 病态场，逐场选出张量分量偏差较大的一个端点对，用 50 与 80 位十进制精度直接乘给定的 binary64 传播矩阵，计算三支行列式、权重、G/H、密度和四个张量分量。 [固定端点](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/check_mean.py) 复核同一坐标。[最大观测偏差回放](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/replay_mean.py) 另从每组所有测量选出 T、dT 平均值中缩放差最大的一个，按保存的接受位和 RNG 重建场，核对每扫 RNG 摘要、末场和原始测量后做 50/80 位复算。这里的高精度参照不含从场重建任意精度单片矩阵，不能代替全路径误差证明。

## 集群记录和复核

| Slurm 数组 | 内容 |
|---|---|
| 23546 | 现版独立全长计时 |
| 23566 | 修正后的前缀、N=2/3 Fock 和 N=4 DD、固定场多重态计时 |
| 23575 | current、sampler、both 同核轮换 |
| 23579 | 7 场高精度参照 |
| 23587、23603、23602 | 第一版精度保护、同坐标复算与双核整链 |
| 23617 | 原生 BLAS 计时 |
| 23621 | 4 组最大张量平均值差异的整场回放 |
| 23625、23641、23633、23634 | 加入 M 平均判断后的双核整链、最大偏差场、固定场、Fock 与 DD |
| 23649 | 工作区同期新增的 DD 投影残差检查，两项测试与三条实际 DD 路径 |

早期作业 23555 的同名共享库遮蔽 Python 模块。23560 暴露双链场写回顺序与单体算符缺 J 的错误。23595 的复核脚本有变量重名，23613 的调用数断言误计了仍由 NumPy 调用的三次集体重叠。23626 的单场回放误加载了第一版保护库，23641 增加库哈希检查后重跑，逐个核实与整链观测完全相同。以上被替换的作业均未计入结果。

计时开始后，工作区的 [stabilization.py](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/live/stabilization.py) 新增了 DD 投影残差复查。23646 首次加载新旧模块时，两份同名异常类被识别为不同类型。23649 改为整模块导入，实际验证新异常路径和 [两项测试](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/live/test_dd_projector_residual.py)。[兼容性脚本](../../../../01-so5-pqmc/20261212-production/results/so5_v2_profile_20261212/live_check.py) 对每个真实 DD 场比较新旧检查下的完整密度、逐对 G 和 H，覆盖 N=8 链 0 (`replay_0.json`)、链 1 (`replay_1.json`) 与 N=4 历史场 (`replay_2.json`)。前两条没有需要二次乘法的切面，N=4 有一个。计时仍对应冻结源。

复查本地原始结果时，在本目录依次运行 `python -B verify.py`、`python -B summarize.py` 和 `python -B chart.py`。重新跑集群需新建独立目录，复制本目录的 Python、C++、构建和 Slurm 脚本及 [BLAS 头文件](../../../../01-so5-pqmc/20261212-production/cpp_cpu/blas_lapack.hpp)，保留 guarded 子目录。旧目录只读。以下命令说明构建和主要测试排列。精度脚本需先有相应原始文件，各种完整链不覆盖已有 case 目录。

```bash
old=/scratch/researcher/dqcp_v2_native_bench_20261211.F99AKB
py=/scratch/researcher/venv_dqcp_v2/bin/python
bash build.sh
g++ -std=c++17 -O3 -march=znver3 -ffp-contract=off -Wall -Wextra -shared -fPIC guarded/spin_guard.cpp -o guarded/libguard.so
"$py" -B build_mean.py
"$py" -B build_timed.py
node=epyc7j13-256-1
sbatch -w "$node" --array=0-3 profile.sbatch "$PWD" "$old"
sbatch -w "$node" --array=0-4 probe.sbatch "$PWD" "$old" probe_checks.py
# After all checks pass
sbatch -w "$node" --array=0-3 -c 3 --mem=12G probe.sbatch "$PWD" "$old" rotate.py
sbatch -w "$node" --array=0-3 -c 2 --mem=8G probe.sbatch "$PWD" "$old" rotate_mean.py
```

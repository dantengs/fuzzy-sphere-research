# LQ1　从同场 T 矩阵到相关多态联合拟合

本模块将格点量子色动力学（LQCD）常用的共享能谱拟合、协方差收缩和窗口模型平均用于投影量子蒙特卡洛（PQMC）。使用 [PP1 的三个 T 算符](physical.md)，即 SO(5) 内部对称无迹张量、空间角动量零的全局平方、偶极标量和局域接触双升。保留原 C++ 核心、采样约定和全部生产门槛。只分析有限投影下的最低**拟合指数**，不签发物理能隙。

[预登记](lqcd_protocol.md) · [执行锁](lqcd_lock.md) · [实测及反例](lqcd_results.md)

## 模型与限制

- 早端为 $O_j$，晚端取 $O_i^\dagger$。对同场重放的每块已重权矩阵，求和后取实对称部。整链分子 $x_c$、分母 $w_c$ 给出 $\widehat C=\sum_c x_c/\sum_c w_c$。保留所有带符号交叉项。三个算符的上三角按 00、01、02、11、12、22 排列，六个分量在全部时间点联合拟合。只在原方法对照取对数。原始虚部及反对称部分在归档中。
- 在源基态占优、目标态实重叠且不简并的模型下，$C_{ij}(j_t)=\sum_a v_{ai}v_{aj}q_a^{j_t-j_{\min}}$。时间索引 $j_t$ 的物理间隔为 $0.08j_t$，每次两端各移一片。$q_a\in(0,1)$ 是传播一步的衰减因子，$\Delta_a=-\log q_a/0.08$。$v$ 已吸收起点的半段指数，不能直接跨不同起点比较。每个指数贡献一个实秩一矩阵。简并谱、复杂相位或边界态可能破坏这一模型。每一态有四个连续参数。升序只在求解后排列，避免用能量先验定方向。相同尺寸同一通道共享能量的思路参考 [D 介子半轻衰变的联合拟合](https://arxiv.org/pdf/2212.12648#page=15)。
- 训练协方差用整链影响向量 $h_c=x_c-w_c\widehat C$ 计算，$\widehat\Sigma=n\sum_c h_ch_c^T/[(n-1)(\sum_c w_c)^2]$。取窗内子矩阵，非对角元乘 $1-\lambda$，白化后最小化平方残差。主方法 $\lambda=1/2$，另给 $1/4$ 和 1 两种敏感性对照，后者也是共享能谱的对角拟合。每次删除训练组都重算全部训练量。固定训练侧权重可避免留出侧改变模型选择。不同深度噪声未必按样本数缩放，故目标函数用作度量，标准误来自实测删组。背景见 [协方差估计比较](https://arxiv.org/pdf/2212.12648#page=65) 及 [多源对角联合拟合](https://arxiv.org/pdf/1903.05870#page=16)。
- 各候选的训练权重正比于 $\exp[-(Q^2+2k+2d_{\rm cut})/2]$，$Q^2$ 为窗内白化残差平方和，$k=4K$ 是 $K$ 个态的参数数，$d_{\rm cut}=6(j_{\min}-j_{\rm first})$ 是相对母窗丢掉的标量数。参考 [Neil、Sitison 式 (124)](https://arxiv.org/pdf/2208.14983#page=30) 及 [缪子反常磁矩计算的应用](https://arxiv.org/pdf/2412.18491#page=19)。有收缩和弱辨识时，这只是近似评分。对同一留出样本逐模型重拟合，最低指数按训练权重平均。各母窗独立归一化。报告同时给出加权模型间离散度及整个加权估计量的删组误差，二者不直接合并。
- 中心和每个删组用同一固定规则。一次只删一个角色的 1/16 链，其他角色保持不变。长短投影相减共享训练删组，两个留出删组分开累加方差。候选求解失败连带平均失败，包括权重下溢为零的项。局部弱辨识沿用 v4 雅可比判据，只是警告。近边界、近简并、多极小值可能使删组线性近似和局部曲率都失真。
- 按有限投影定义 (`physics.md#L59`)，总投影长度 $\Theta$ 下，源扇区一个能量为 $\delta$ 的激发态同时出现于两边时，它与目标能量 $\Delta$ 产生 $e^{-\delta\Theta}e^{-(\Delta-\delta)\tau}$。即便多个深度的最低指数一致，重叠仍可能带有显著源污染。[合成反例](../../../../02-so5-standalone/20261213-1402-singlet/tests/test_lqcd_fit.py) 在三个深度都返回真实最低能隙的一半。分开检查源端和中段激发的思路见 [Kuberski 等，§4](https://arxiv.org/pdf/2405.04506#page=9)。

## 复算

在独立仓库根目录执行，使用原 Ubuntu-24.04 和本机 PP1 二进制。下面的输出目录均须尚不存在。复现原数字的环境和文件摘要以执行锁及 plan.json 为准。代码快照取 e3ed4fe。校验、画图脚本在后续提交中，均不参与选择。运行目录必须在源码和输入目录以外。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PATH=$HOME/.dqcp_bench_venv/bin:$PATH
P=$(realpath ../dqcp_data/so5_pp1_20261213)
W=$(realpath ../dqcp_data/lq1_20261213)
R=$(mktemp -d)
python -m frontend.lqcd_study "$P" "$R/old" --jobs 16
python -m validation.lqcd_audit "$R/old" "$(cat "$R/old/COMPLETE")" "$P/results"
```

复算已封存的新投影数据直接用原链，无须重新采样。若从外层的 depth.tar 恢复，先确认归档摘要，解到空目录，再令 D 指向恢复的 depth。导出复核会检查封存链、重放包、分块和及运行身份。

```bash
D=$HOME/dqcp_lq1_20261213/depth
PIN=$(cat "$W/plan.sha")
SEAL=$(cat "$W/seal.sha")
python -m frontend.lqcd_study "$P" "$R/both" --jobs 16 --depth "$D" --pin "$PIN" --seal "$SEAL"
python -m validation.lqcd_audit "$R/both" "$(cat "$R/both/COMPLETE")" "$P/results" \
  --depth "$W/results" --depth-report "$(cat "$W/results/COMPLETE")" --table "$R/all_models.csv"
```

若要在相同本机环境从头重新生成相同流，使用下列入口。它产生同一批样本，不能当作新增统计量。中断时以相同计划摘要重新调用 run，保留所有尝试。计划绑定工具和 BLAS 摘要，运行中拒绝源码或环境变化。

```bash
EXE=$HOME/dqcp_so5_pp1_20261213/dyn/dqcp_cpu
BLAS=$HOME/.dqcp_bench_venv/lib/python3.12/site-packages/scipy.libs/libscipy_openblas-5f890258.so
D=$R/depth
PIN=$(python -m frontend.lqcd_depth freeze "$D" "$EXE" "$BLAS")
python -m frontend.lqcd_depth run "$D" "$PIN" --jobs 16
SEAL=$(python -m frontend.lqcd_depth seal "$D" "$PIN")
python -m frontend.lqcd_depth export "$D" "$PIN" "$SEAL"
```

## 输出和附加诊断

- report.json 给出两尺寸长、短及短减长的各项统计、分角色方差、失败次数和校正区间。n8_fits.json 与 n12_fits.json 按中心、训练删除、长删除、可选短删除、两种收缩对照排列。模型键为“母窗.起点.态数”，all、early、late 为全域和早晚半。avg 是平均，k1、k2、k3 是固定母窗首起点，pp5、pp8 为原三列方向的等权对数斜率。缺失记 null。训练权重、所有求解尝试、损失、物理单位能量、重叠与警告按行留存。
- validation.lqcd_audit 从原始分块独立核算六个分量的残差、广义本征方向、各侧删除、权重与区间。它直接使用小矩阵求逆作为独立核算，生产拟合用三角求解。
- 以下为开发诊断，不能修改主结果。重心化检验参考 [Christ、Eranki、Kelly 式 (19)](https://arxiv.org/pdf/2409.11379#page=19)。每个模型单独以其拟合均值 $f$ 为零假设，固定外部训练度量，将留出重抽均值平移为 $\widehat C^*-\widehat C+f$。每次重新求解，比较 $Q^2$ 右尾，采用加一修正。失败分别算入和不算入右尾，报范围。只检验单一候选，未校正跨模型检验。剖面以 $q=1/64,\dots,1$ 为网格固定最慢衰减、重拟合其他自由度，允许常数极限。剖面不提供置信区间。另用矩阵秩约束为单态的总训练权重估上界。

```bash
python -m validation.lqcd_gof "$P" "$W/old" "$R/gof" --jobs 4
python -m validation.lqcd_profile "$P" "$W/old" "$R/profiles"
python -m validation.lqcd_rank "$P" "$W/old" > "$R/rank_bound.json"
python -m validation.lqcd_synthetic "$R/synthetic" --jobs 3
python -m validation.lqcd_plot "$R/both" "$(cat "$R/both/COMPLETE")" "$R/figures" --font "Microsoft YaHei"
```

画图需要 Matplotlib 和所选中文字体，本机实际在 Windows 生成。合成数据全部由独立种子产生。正式包只出现在外层数据目录。单元及原生回归用 export DQCP_TEST_EXE=$EXE DQCP_TEST_BLAS=$BLAS 后执行 python -B -m unittest discover -s tests -t . 。

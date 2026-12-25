# 双算符与时间相关分析

**研发状态**　CF1 和 CF2 是两项探索实验。推荐保留原始测量，先看 [实验结果与反例](crossfit_results.md)。
这些入口不生成生产主值。原 盲分析 (`blind.md`)、归档重分析 (`masked.md`) 和 C++ 采样器维持冻结版接口。

## 怎么运行

从独立仓库根目录执行。需要 NumPy、SciPy，复算环境见结果页。新目录与已有输入、源码分开。
以下命令用 Bash。PowerShell 中可令 `$D = (Resolve-Path ..\dqcp_data).Path` 并把三个线程环境变量各设为 1。

~~~bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
D=$(realpath ../dqcp_data)
A="$D/var_scale_20261212"
python -B -m validation.crossfit "$A" "$D/cf1_repeat"
python -B -m validation.crossfit_synthetic "$D/synthetic_repeat" --workers 4
python -B -m validation.time_study "$A" "$D/cf2_repeat"
~~~

第一条分析命令末尾会打印本次 `report.json` 的 SHA-256，独立记录为 `P`。用
`python -B -m validation.crossfit_audit "$A" "$D/cf1_repeat" "$P"` 只读核对。该程序不导入拟合器，
直接从 native 块和重算原基，按保存的重叠和能量、训练协方差重建拟合损失、模型平均和整组删除。
它不能证明最优性、平衡或物理正确性。不同运行计时、依赖版本、前端文件清单会改变报告摘要。
历史归档的源清单摘要固定在代码中，无法通过命令行传入其他能谱、分组或模型。

也可以直接分析其他 v4 归档。以下三个入口互相独立，`RUNS` 和 `PROBES` 是 Bash 数组，
分别包含完整链或精简包目录，以及由 同场补测 (`variational.md`) 产生的各链补测目录。

~~~bash
python -B -m frontend.time_filter "${RUNS[@]}" --output "$D/finite_time.json"
python -B -m frontend.anchor_measure "${PROBES[@]}" --output "$D/anchors.json"
python -B -m frontend.probe_study "${PROBES[@]}" --output "$D/probe_study.json"
~~~

| 入口 | 要求与用途 |
|---|---|
| time_filter | 只需要原生单算符块和，正时间从一个间隔起均匀递增，至少 7 格。等时可选，按相同间隔平均锚点。报告 CF2 时间滤波和原基的配对差 |
| anchor_measure | 至少 6 条独立链，逐锚复矩阵、反射控制及逐链删除。见[推导与测试](anchor_measure.md) |
| probe_study | 需要等时和至少 7 个连续均匀正时间。对四通道同时输出 CF1、CF2、复矩阵均值与来源。保留逐锚检验须另跑 anchor_measure |

CF1/CF2 使用两个相等的折、每折 16 个等大组，总链数须为 32 的正整数倍。不能凑数重放、截链或复制缺失链。
这些是给符合该设计的既有样本的研发入口，生产盲分析的居中正时间网格通常不含等时，不能补零充当度量。
`python -B -m unittest discover -s tests -t .` 运行全套测试。Linux 可同时设定
`DQCP_TEST_EXE` 和 `DQCP_TEST_BLAS`。与求解器同路径的 `_fields` 和 `_spot` 用同一源码构建。
[已登记的小系统流程](crossfit_smoke.md) 由 `python -B -m validation.anchor_smoke NEW_DIR` 执行。
它会重放固定六条短链，重复运行没有新增独立统计量。

## 为什么这样估计

物理约定 (`physics.md`) 中四个升自旋通道的一点量由选择定则为零。晚端行、早端列，
对易子晚端用 $[O^\dagger,H]$。在有限投影上不可把对易子直接换成未知能隙。
张量两体基沿用变分算符定义 (`variational.md`)，无额外阶乘。四锚历史档的三块分子已乘桥权且平均过磁分量和锚点。
每链先加三块，权重只计一次。拟合取实对称部分，反射奇控制在对称化前计算。
所有能量按 $V_0=1$，时间按 $(b-a)\Delta\tau$。关联量没有做连续场归一化。

### CF1 投影、误差和相关拟合

[固定规则](crossfit_protocol.md) 中的投影同时考虑衰减和噪声，动机见
[Detmold 与 Endres](https://arxiv.org/abs/1409.5667)。原基 $e_0$ 和第一步慢模在 $C(0)$ 度量中同范数。
沿两者之间的 33 个归一化方向比较斜率方差。对固定方向，令 $X_i(t)$ 为链 $i$ 的投影加权分子。
$\log C(l)-\log C(r)$ 中公共权重分母相消。步数斜率影响量为

$$
d_i=\frac{X_i(l)/\sum_j X_j(l)-X_i(r)/\sum_j X_j(r)}{r-l},\qquad V=\frac n{n-1}\sum_i d_i^2 .
$$

对称割线法用同一中心的所有整数半宽，取一半经验协方差和一半对角，非负最小二乘求权重后归一。
方向和时间权重仅在训练侧居中窗估一次，向同一留出折各正时间窗平移。逐窗、全窗等权、中心和首末差都保留。
`v4_per_step` 是单独运行的两个原始 v4 分析，各自包含自适应窗口与训练删组重选，保持每格能量。
CF1 新结果没有继承 v4 的候选资格。

多态拟合沿用 v4 的两个起点和解析 Jacobian。每态含两个实重叠和一个正衰减能量。
同时拟合时间序列的 00、对称 01、11。训练侧对 $y=\sum_i X_i/\sum_i w_i$ 的协方差使用
$d_i=X_i-w_i y$ 的样本协方差除以 $n\bar w^2$。半收缩保持旧权重。
自适应收缩参考[相关矩阵收缩思路](https://arxiv.org/abs/1207.5322)，本实现单独处理随机桥权。
令 $z_{ij}=d_{ij}/\sqrt{\langle d_j^2\rangle}$，$R=\langle z z^T\rangle$，$b=\sum_i w_i z_i/\sum_i w_i$。
相关矩阵在经验分布上的影响为

$$
I_{ijk}=z_{ij}z_{ik}-z_{ij} b_k-z_{ik} b_j
 -R_{jk}\left[(z_{ij}^2+z_{ik}^2)/2-z_{ij}b_j-z_{ik}b_k\right].
$$

目标为单位相关矩阵，收缩率为 $\sum_{j\ne k}\langle I_{jk}^2\rangle/[(n-1)\sum_{j\ne k}R_{jk}^2]$，
限制在 $[1/n,1]$，分母为零时全收缩。留出重拟合仅输入该侧均值，协方差使用训练估计乘 $n_{训练}/n_{留出}$。
权重只由训练数据决定。所有预测都回到相同的全正时间格与训练半收缩度量，含窗外一步外推，
并除以标量项数和 $1+n_{训练}/n_{留出}$。这个预测损失未经卡方标定。

把时间窗列为模型的一部分，动机见 [Jay 与 Neil](https://arxiv.org/abs/2008.01069)。
本实验按全格训练残差平方加 $2\times3K$ 的经验分数作平滑平均，未赋予后验概率解释。
`spectrum.average` 对应六个自适应收缩的模型与窗口。任一必需拟合失败，相关行缺失。
弱辨识、边界模式、高损失、单一起点失败均保留警告。预测用训练曲线，能量用对侧重拟合，两者允许分别缺失。
精度和预测表现不能互相代替。

每次只删一折的一整组，另一折保留，两方向一起重算。若 $T_{fg}$ 是删折 $f$ 第 $g$ 组后的双向均值，
则 $s^2=\sum_f(15/16)\sum_g(T_{fg}-\bar T_f)^2$。同次删除先作差再估误差，缺一行不给 SE。
这包含方向、收缩、模型和窗口权重的样本变动。模型族之外的误差另论。各法数值及删组序列在
`projection`、`spectrum`，原始重叠、训练分数、求解状态和权重在 `fits`（每格单位）。
`failed_rows` 的 0 是中心行，1–16 和 17–32 分别是 A、B 折删除，`failed_deletes` 只对 32 个删除从零编号。

### CF2 两项补充实验

[补充规则](time_protocol.md) 在 CF1 之后登记。时间滤波只需 00。令 $b$ 是原窗口端点系数，
$P$ 的四列为缩放到 $[-1,1]$ 的时间的零至三次幂。对 $\log C$ 的影响矩阵
$D_{it}=X_i(t)/\sum_j X_j(t)-w_i/\sum_j w_j$，记 $V=D^TD$。在 $P^Ta=P^Tb$ 下最小化
$a^TVa+\sqrt{p/n}(a-b)^T\mathrm{diag}(V)(a-b)$，$p$ 为正时间点数。用 QR 的正交补解线性方程，
独立测试用带拉格朗日乘子的方程核对。对 $\log C=P\beta+u$，两种无噪声斜率相差
$(a-b)^Tu/\Delta\tau$。多态指数和的对数通常有非零余项，收益有偏差代价。
追加的 `log_variance_gain` 对 $\log(s_{原}^2/s_{滤}^2)$ 再做一层删组，在外层删除后保持原分组，
按所剩 15 或 16 组重算内层 SE。仅作敏感性估计。

时间移位使用[广义本征值与矩阵束方法](https://arxiv.org/abs/2004.10472)。
若平稳正谱假设成立，移位使每态重叠 $v$ 变为 $(v,e^{-Es\Delta\tau}v)$，由此得到 4×4 块 Hankel 矩阵。
先按首矩阵对角归一再保留三个正模，与未增广双算符比较。即使完全相同的早晚斜率，也可能漏掉弱最低态。
检查 `resolution` 中最小保留度量模和最大两个传递本征值之差、`held` 投影与 `warnings`。
未通过的行不转成候选。

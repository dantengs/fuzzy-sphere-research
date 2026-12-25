# PP1 物理算符与同场重放

这是 [固定算符比较](physical_protocol.md) 的实现。入口 [frontend/remeasure.py](../../../../02-so5-standalone/20261213-1402-singlet/frontend/remeasure.py) 新增
`measure --physical`。采样和原生 Green 继续使用冻结 v4。所有磁分量均通过真实的逐场解码、权重与原生观测检查。
旧版默认双算符测量不改格式。新包标记 `physical-probe/1`，旧拟合入口拒绝读取。
本研究比较有限时间相关函数，不能替代 生产盲分析 (`blind.md`)。

## 三个新算符

按 物理约定 (`physics.md`) 取自旋、轨道、谷的张量积顺序，$s_z,\tau_z$ 为 Pauli 矩阵。
令 $F^+_{\ell m}=Q_{\ell m}(\tau_z)$，$F^z_{\ell m}=c^\dagger (s_z\otimes Y_{\ell m}\otimes\tau_z)c$，
$J_{2M}=Q_{2M}(I)$。下表给出早端顺序，晚端取伴随。$T$ 是内部 SO(5) 对称无迹张量，空间角动量零。

| 通道 | 编号 | 矩阵列 | 早端 |
|---|---:|---|---|
| ∂J | 0 | J2 | $J_{2M}$ |
| ∂J | 1 | H_comm | $[H,J_{2M}]$ |
| ∂J | 2 | wedge | $W_M=(\{F^+_{00},F^z_{2M}\}-\{F^z_{00},F^+_{2M}\})/2$ |
| ∂J | 3 | pair_comm | $B_M=[\sum_t P_t^\dagger P_t,J_{2M}]$，$P_t=A_{03}^{(0,t)}+A_{12}^{(0,t)}$ |
| T | 0 | global | $(F^+_{00})^2$ |
| T | 1 | dipoles | $[F^+_1F^+_1]_{00}$ |
| T | 2 | contact | $T_c=-2\sum_t A_{01}^{(0,t)\dagger}A_{23}^{(0,t)}$ |

$W$ 对 SO(5) 向量的内部指标反对称化，$0\otimes2$ 固定 $L=2$。两个反对易子的一体收缩均因
$\{s^+,s_z\}=0$ 消失。若用有序乘积计算则需保留 $+2J_{2M}$。
$B$ 从完整作用量中抽出单态配对密度贡献，未乘 $-g$。两者均在 SO(5) 的 10 表示，
$\Delta S_z=1$，$T_{cc}=+$。在 $T_c$ 中，同一位置两次升自旋自动去迹，SO(5) 表示 14，
$\Delta S_z=2$，$T_{cc}=+$。令 $u$ 为单位球面相干态轨道向量，$f^+=N c_\uparrow^\dagger
(|u\rangle\langle u|\otimes\tau_z)c_\downarrow$，则 $T_c=(2N-1)\int (f^+)^2 d\Omega/(4\pi N^2)$。
球面平均只保留同一总磁量子数的 $k=0$ 相对轨道对。同谷双升为零，两个异谷项各给负号。
原始 $T$ 先对位置积分再平方。两种次序虽有相同量子数，却可有不同的态重叠。

[实现](../../../../02-so5-standalone/20261213-1402-singlet/frontend/physical.py) 按 $i<j,k<l$ 存正规序二体项。两个对易子共享外幂分块。
$W$ 的四线交换用一体矩阵乘积反对称化，反向交叉项需同时转置粒子线和空穴线。
同端旁观线用早端 $D_a$、晚端 $D_b^\dagger$ 收缩后再取晚端伴随。双升没有同端收缩。
保存每个场、每个端点对、每个 M 的完整复矩阵，轴序为 [测量,截面对,M,晚基,早基]。
原始数组未乘桥权。每个端点的 $00$ 对照原生逐 M 值，随后每条链先平均 M 再乘一次桥权。

## 在已有 v4 链上使用

下列变量使用绝对路径。源数据需含可重放的接受历史和权重，或完整 trace=2 Green。
旧的 new8.npz、new12.npz 只有分块和及摘要，缺少逐扫接受位，不能从中补测。
专用实验 PP1 要求完整 trace=1 和封存的全部输入，单独补测不自动进入 PP1。

~~~bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
make -j3 all fields spot OUTPUT="$B"
python -B -m frontend.remeasure measure "$RUN" "$PROBE" --physical \
  --fields "${B}_fields" --spot "${B}_spot" --blas "$BLAS"
~~~

Linux 构建需要 GCC、libquadmath 和 OpenSSL 开发文件。建议在本地设置私有 TMPDIR 以免每场写入网络盘。
临时区只保存重建中的单场，原始链和重放包保存在持久目录。trace=2 直接测量时省略三个工具选项。
每个结果包均含 matrices.npz、report.json 和 COMPLETE。失败的包不发布。

## PP1 固定实验与复算

[输入指纹](physical_lock.md) 和 [补充核查范围](physical_audit.md) 分开记录。重做以下步骤会按固定
ID 重放同一实验，不能计作额外独立数据。已有封存数据只需用原计划摘要、数据摘要及同版本运行环境执行
analyze，输出位置须全新。不能使用不同的本地 Python/NumPy/Scipy 版本悄悄替换已冻结环境。
为避免读取任何历史结果，执行目录只含 `git archive 8793713 Makefile backend frontend tests/fields.cpp tests/spot.cpp docs/physical_protocol.md` 所列内容。

~~~bash
P=$(python -B -m frontend.physical_study freeze "$STUDY" "$B" "$BLAS")
# 在启动前另外保存 P、提交号和运行环境。下两步只使用原先固定的 P。
python -B -m frontend.physical_study run "$STUDY" "$P" --jobs 16
S=$(python -B -m frontend.physical_study seal "$STUDY" "$P")
R=$(python -B -m frontend.physical_study analyze "$STUDY" "$P" "$S" "$RESULTS")
~~~

另存 S 和 R。运行中断时使用相同 run 命令，完成的链检查成功日志，不作空恢复。
已有的补测包不覆盖。任一缺失或不匹配都会阻止封存或分析。保留完整的 runs、probes、plan.json、n8.bin、
n12.bin 和 seal.json。下面的验证程序从含 validation 与 tests 的完整仓库执行。

~~~bash
python -B -m validation.physical_fields "$STUDY" "$P" "$S"
python -B -m validation.physical_audit "$STUDY" "$RESULTS" "$P" "$S" "$R"
python -B -m validation.physical_legacy "$STUDY" "$P" "$S" "$TIMINGS"
python -B -m validation.physical_diagnostics "$STUDY" "$RESULTS" "$P" "$S" "$R" > supplement.json
DQCP_TEST_EXE="$B" DQCP_TEST_BLAS="$BLAS" python -B -m unittest discover -s tests -t .
~~~

第一项需要原路径可用且工具摘要相同，独立用二项式配对、球面求积、完整二阶外幂复核实场。
第二项直接按链重算角色与投影，直接在重复的训练行上枚举笛卡尔积，并用 SciPy 广义本征问题、
设计矩阵伪逆和原始留出行复算两侧的全部重抽统计量。第三项以新进程依次运行旧 CLI 和扩展 CLI，
在各尺寸 0、1 号链上核对所有共有元素及 PP1 重现性。两个入口使用相同输出文件系统存放临时文件。
第四项是看过主结果后补做的描述性诊断。输出原生标量、按角色分解的删链误差、固定方向下各链
对均值误差的影响份额、全部反对称分量和等时训练度量。训练度量为正时，按对角归一为 R，
列出 Schur 补 `R[2:,2:] - R[2:,:2] inv(R[:2,:2]) R[:2,2:]` 的对角元，
即各新增列在两列旧基以外的平方范数占比。若度量非正则不报告。此比例不代表低能态权重。
所有验证均不接触 ED 数据，补充诊断不回写结果包。
合成接线测试、非零场 Fock 验证及独立复算程序的负例分见 tests/test_physical*.py。
裸试探态上 $T_c$ 湮灭，$W_M|\mathrm{tr}\rangle=2N J_{2M}|\mathrm{tr}\rangle$。
因此算符表独立无法保证实测度量满秩或信噪收益。

## 输出解读

- n{N}_blocks.npz 的轴为链、三块、17 个时间点、晚基、早基。矩阵已平均 M 且已加权，分母为 weight。
  顺序先训练再留出，各组内顺序来自 plan.json。n{N}_checks.json 有每链时长、接受率、重放误差、
  权重集中、原基中点与能量等自相关和两端块移动。自相关仅为有限序列诊断。
- n{N}_{channel}.json 含每一行的训练方向、警告、留出曲线、信噪、全部 12 个五点窗口、
  端点割线和配对差。同名 npz 的首轴依次为中心、128 个训练删一、256 个留出删一、
  8192 次两组内独立重抽。按 JSON 的 order 解释方法轴。v 为系数，curve 为留出相关函数，
  ols 为全窗口 log 直线拟合，secant 为端点，snr 为中点。非正信号、无效拟合和缺失用 NaN 或 null。
- summary.csv 为全部 44 行。单个数字表示原始第几列，gevp 和 snr 后的数字为子基。主比较
  snr0123 和 gevp012 只根据各自两个对照的校正区间和预设精度门给出 advantage。
  conditional_snr 是固定方向下留出均值与影响误差的比值，snr.se 是重抽后 SNR 本身的标准差。
  snr_gain 是 SNR 比值的平方，snr_gain_cost 扣除整套重放耗时，late_gain 比较晚窗方差。
  两者不能保证能量均方误差改善。T 的 reduction 是两项绝对漂移之差，正值有利。
  任何离散方向选择、绝对值变换的重抽区间仅为有限样本诊断。
  GEVP 取代数最大本征值。非正特征值或大于等于 1 的转移特征值触发警告。
  SNR 网格对单个候选二次型检查正性，不要求全基正定。

## 可视化复查

使用单独的目录和已保存的结果摘要执行
`python -B -m validation.physical_plot "$RESULTS" "$R" "$FIGURES" --font "Microsoft YaHei"`。
需要 Matplotlib 和指定的中文字体。只读核对报告与四个 JSON 的摘要，生成 PNG、PDF、174 行数据及版本和文件摘要。
每尺寸上排按 0、snr01、snr0123 列出所有时刻的条件信噪比，只有中点保存了信噪比本身的重抽误差。
下排按 0、gevp01、gevp012 列出全部五点斜率及误差。图形不做插补或选窗，缺值断开，失败单独打叉。
作图与配色检查参考 Kassis, Agarwal, He, Patel & Brueckner (2026) 的
[Scientific Agent Skills](https://arxiv.org/abs/2609.00065) 中的 scientific-visualization。
该工具只用于展示，不参与物理算符、采样或统计决策。

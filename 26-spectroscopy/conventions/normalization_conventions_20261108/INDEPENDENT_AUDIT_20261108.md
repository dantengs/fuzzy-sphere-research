# OPE 归一化转换表独立核验

2026-11-08。四个核心系数的转换因子和 15 个通道的群论因子均通过核对。当前表可按所定义的 \(f\) 约定使用。主要需要澄清的是 current 的固定分量与等距约定、stress 的 canonical 与 \(H\) 约定，以及换算前的三点张量取向。

## 群论与 crossing

从五维向量和 14 维对称无迹表示的 \(SO(5)\) 生成元独立构造张量积 Casimir，按本征子空间求表示维数和交换符号。由此复核了六类外场对中的 15 个通道。和固定 `AutoEqu_O5_VST.txt` 的 \(F/H\) 系数比较，投影到行空间后的最大元素差为 \(1.22\times10^{-15}\)。\(v t,v s,t s\) 的混合 crossing 还用恒等张量和 \(\sum_R P_R=I\) 检验了绝对比例，解析抵消成立。15 个通道 × 5 个自旋中，52 个允许项的表达式和数值、23 个禁戒项的标记均通过，群因子数值的最大舍入差为 \(4.63\times10^{-11}\)。 固定 crossing 源（原路径 `AutoEqu_O5_VST.txt`） · 全通道转换表（原路径 `fs_iso_to_vst_all_channels.csv`）

等距 CG 组装的投影子满足 \(\|P_R\|_F=\sqrt{d_R}\)。换成单位范数 crossing 张量时，乘积系数取得 \(\sqrt{d_R}\)，再按外场维数对相关函数作统一归一化。将系数因子分配给两个外场对，得
\[
G_{XY\to R}=\frac{\beta_{\rm vst}}{\lambda_{\rm iso}^{XY\to R}}
=\left(\frac{d_R}{d_Xd_Y}\right)^{1/4}.
\]
若球面端储存的是另一取向 \(X\otimes Y\to Z\)，先计算单位范数三点张量的系数 \(\lambda_{3j}=\sqrt{d_Z}\lambda_{\rm iso}^{XY\to Z}\)，并核对取向和相位，再用 \(\beta_{AB\to R}=\lambda_{3j}/(d_A d_B d_R)^{1/4}\)。表中 \(\lambda_{\rm iso}\) 需与该行所列外场对一致。 当前稿取向定义（原路径 `01_ope_normalization_and_conversion.tex:14`）

直接读取两套 \(vvvv\) 方程的 \(H\) 项，在 \(\mathbf1,\mathbf{14},\mathbf{10}\) 上混合方程与单关联子方程的张量系数比依次为 \(5,5\sqrt{14},5\sqrt{10}\)。恒等项系数在对应 \(H\) 行都是 1。由于这些系数乘 OPE 振幅平方，得到 \(\beta_{\rm vst}=\lambda_{\rm vs}/(\sqrt5\,d_R^{1/4})\)。卷积块代码已经乘入 \((-1)^\ell\ell!/(2\ell-1)!!\) 的三维 STF 因子，因此从单位空间张量系数转到解析后的 `Spectrum_*.m` 时无需额外乘自旋因子。 单关联子 crossing（原路径 `AutoEqu_SO5_v_n.txt:1`） · 求解器卷积块归一化代码（原路径 `write_spins.cxx:89`）

## 四个核心系数

| 交换 | `v singlet Spectrum` → \(f\) | `vst Spectrum` → \(f\) | 已按 \(\phi\phi\to R\) 配对的 \(\lambda_{\rm iso}\) → \(f\) |
|---|---:|---:|---:|
| \(s\) | \(1/\sqrt5\) | \(1\) | \(1/\sqrt5\) |
| \(t\) | \(1/\sqrt{14}\) | \((25/14)^{1/4}\) | \(1\) |
| \(J\) | \(1/\sqrt{20}\) | \((5/8)^{1/4}\) | \(1/\sqrt2\) |
| \(T_{\mu\nu}\) | \(1/\sqrt5\) | \(1\) | \(1/\sqrt5\) |

- **球面 \(s,t\)**。单态固定分量直接取单位张量系数。中性 \(t\) 极化的对应对角元为 \(2/\sqrt5\)，所以代码已在写入 `phi_phi_T14_Gamma2` 前乘了 \(\sqrt5/2\)。两条 \(s\) 插入路线各自保留。 球面字段定义（原路径 `ope3.jl:266`）
- **球面 \(J\)**。`ope.toml:f_phi_phi_J` 是本表的固定分量 \(f^{\rm comp}\)，代码已乘 \(Y_{10}\) 的 \(\sqrt3\)。反对称等距张量固定分量的模为 \(1/\sqrt2\)，所以 \(f^{\rm comp}=\lambda_{\rm iso}/\sqrt2\)。N12 存储值约 \(0.762349\)，等距系数约 \(1.078124\)，再换到混合 crossing 的 \(\beta\simeq0.857400\)。当前稿中用于 \(\beta=(2/5)^{1/4}f\) 的 \(f\) 是等距系数，应与本表固定分量 \(f\) 分开标注。 球面代码（原路径 `ope.jl:202`） · 稿件 \(J\) 约定（原路径 `01_ope_normalization_and_conversion.tex:27`）
- **球面 \(T_{\mu\nu}\)**。单位 STF 极化 \(Q=\operatorname{diag}(-1,-1,2)/\sqrt6\) 与归一化 \(Y_{20}\) 的角积分给出 \(\sqrt{2/15}\)。因此同一矩阵元比值 \(r_{20}\) 对应 \(f_{\rm can}=\sqrt{15/2}\,r_{20}\) 和生产字段 \(f_H=\sqrt{15/8}\,r_{20}\)。8 个尺寸都核对了 `phi_phi_stress_canonical` 与 `ope.toml` 对应半值的关系。Zhou 等的 \(H=\tfrac12 x^2 z\cdot I\cdot w\)，自旋 2 两点结构为 \(H^2\)，其式 55 对应 \(f_H=f_{\rm can}/2\)。README 开头关于采用同一 \(f\) 定义的表述应单列这个例外。 球面角因子（原路径 `ope3.jl:275`） · [Zhou 等附录 C，式 35–38、55](https://arxiv.org/html/2306.16435v3)

对于 \(\Delta=3\) 的高秩根，\(\sqrt{\Gamma_{vv,vv}}\) 是同根总振幅，\(\Gamma\) 使用解析后谱的归一化。若从 `*_matrices.m` 的原始矩阵出发，须先应用 `Spectrum` 解析器的 prefactor。当前 \(0.349994\) 是同根总振幅，固定完整矩阵、共同 Ward 方向的半正定上限为 \(0.349770\)。README 中关于高秩根的用法应保留这一层区分。 当前 EFM 基准（原路径 `CURRENT_EFM_BASELINE.md`） · 谱解析器（原路径 `AutoCB3.m:888`）

## 原始数值复算

直接读取 \(\Lambda=23\) 两套谱，在单关联子谱按固定外部 \(\Delta_s,\Delta_t\) 找相应的孤立行，在混合谱用 `V$theta` 和保存比值恢复 \(s,t\)，应力使用同根各分量的平方和。 Skydiving v3 数据来源（原路径 `VERIFICATION.json`）

| 量 | vst → \(f\) | v singlet → \(f\) | 相对差 |
|---|---:|---:|---:|
| \(s\) | 0.319503137 | 0.319427463 | \(+2.36904\times10^{-4}\) |
| \(t\) | 1.255214019 | 1.255177489 | \(+2.91030\times10^{-5}\) |
| \(J\) | 0.767899376 | 0.768891962 | \(-1.29093\times10^{-3}\) |
| \(T_{\mu\nu}\) 同根比较 | 0.349993822 | 0.349456131 | \(+1.53865\times10^{-3}\) |

自由 O(5) 的 \(s,t\) 由 Wick 收缩得到 \(\sqrt{2/5},\sqrt2\)，单位 current 固定分量为 \(1/\sqrt2\)，\(C_T=5(3/2)\) 的 Ward 关系给出 \(f_{T,\rm can}=\sqrt{3/40}\)。这四个解析值与表一致。直接读到的近自由 L27 端点是 \(\Delta_v=0.5001,\Delta_s=1.00810848140\) 的谱，同样复现四个数值参考。`free_theory_reference.csv` 最后一列的近自由点校准因子，若按实际谱值写到六位小数，应为 \(0.452914,\ 0.268216,\ 0.223548,\ 0.447083\)。其中 \(s\) 在公开表 2 的 \(0.320\) 对应解析 \(1/\sqrt5\)，采用近自由点校准则得 \(0.324324\)。 近自由点谱（原路径 `Spectrum_0.500100000000_1.00810848140.m`） · [arXiv:2606.09985 附录 A](https://arxiv.org/html/2606.09985)

arXiv:2606.09985 式 (A.2) 的四个所谓 raw 数值与本地 L27 峰点谱中的**振幅平方**吻合，\(J,T,t,s\) 依次为 \(11.70958,\ 0.616187,\ 22.06952,\ 0.512772\)。表中的幅度转换因子作用于平方根。其 \(T\) 在解析校准或近自由点校准下都舍入为 \(0.351\)，由这一显示值无法区分具体采用的路线。 [arXiv:2606.09985 表 2 与附录 A](https://arxiv.org/html/2606.09985)

Zhou 等表 3 的 \(0.121(8)\) 与正文 \(C_T=6.561\) 按该文自身公式确实不一致。取文中 \(\Delta_\phi=0.584\)，后者对应 \(f_H=0.1710\)，前者的中心值对应 \(C_T=13.10\)。该数值核对不足以确定差异来源或为 \(0.121\) 指定开平方的解释。 [Zhou 等表 3 及其后 \(C_T\) 公式](https://arxiv.org/html/2306.16435v3) · [arXiv:2606.09985 表 2 脚注](https://arxiv.org/html/2606.09985)

## 数据和复现说明

- 逐行从原始 `ope3_named.csv`、`ope.toml` 核对了 N=5–12 的 8 行，`fs_native_extrapolations.csv` 的 20 个 \(a+b/N\) 截距独立重算后全部符合舍入值。`ttt_isometric/ttt_trace` 也逐尺寸符合 \(\sqrt{27/20}\)。
- 两个 `python -I` 脚本在独立临时目录逐字节复现了四张转换与参照表及两张球面数值表，共六份。`fs_iso_to_vst_all_channels.csv` 和 `compare_N10_ours_vs_Zhou.csv` 由另外的流程产生。
- `conversion_factors_key.csv` 中三个数值列都叫 `factor`。按表头读入时，`DictReader` 只保留最后一个同名列。三个数值列可分别命名为 `vsinglet_to_f_num`、`vst_to_f_num`、`lambda_iso_to_f_num`。 关键转换表（原路径 `conversion_factors_key.csv:1`）

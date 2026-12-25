# 自定 canonical-I stress 归一化结果

采用日期：2026年10月13日（北京时间）。规范 ID：`SO5_fixed_component_canonical_I_v1`。

本目录作为现有 stress 数据的 canonical-I 分析版本。原始矩阵元、历史输出和既有报告保留，以便追溯。新分析读取本目录中的 `lambda_unit_I` 或 `value_canonical_I_release`；不要再对这些列乘 2。原始 `finite_N_estimate`、`finite_N_magnitude` 等字段仍按来源含义保留。

## 固定自己的定义

外部 vector 使用单位两点函数 \(\langle\phi_i(x)\phi_j(0)\rangle=\delta_{ij}/|x|^{2\Delta_\phi}\)。内部 singlet 三点结构采用 \(\delta_{ij}\)，即固定风味分量，不引入等距 CG 的 \(\sqrt5\)。

stress 的单位两点结构定义为

\[
\langle T_{\mu\nu}(x)T_{\rho\sigma}(0)\rangle
=\frac{\mathcal I_{\mu\nu,\rho\sigma}(x)}{|x|^{2\Delta_T}},\qquad
\mathcal I_{\mu\nu,\rho\sigma}
=\tfrac12(I_{\mu\rho}I_{\nu\sigma}+I_{\mu\sigma}I_{\nu\rho})
-\tfrac13\delta_{\mu\nu}\delta_{\rho\sigma},
\quad I_{\mu\nu}=\delta_{\mu\nu}-2x_\mu x_\nu/x^2.
\]

三点函数中系数 \(\lambda_I\) 乘标准的 \(V_\mu V_\nu-\delta_{\mu\nu}V^2/3\) 结构，\(V\) 本身不含额外的 \(1/2\)。选择单位球谐 \(Y_{20}=\sqrt{5/(16\pi)}(3\cos^2\theta-1)\)、\(Y_{00}=1/\sqrt{4\pi}\)，以及单位张量态 \(Q=\mathrm{diag}(-1,-1,2)/\sqrt6\)。矩阵元角向依赖为 \(\lambda_I(3\cos^2\theta-1)/\sqrt6\)，从而

\[
r=\frac{|M_{20}|}{|M_{00}|}=\sqrt{2/15}|\lambda_I|,
\qquad |\lambda_I|=\sqrt{15/2}\,r.
\]

这个定义直接固定了自己的提取因子 \(\sqrt{15/2}=2.7386127875258306\)。旧来源列使用 \(\sqrt{15/8}\)，因此转换乘数是 **2**，系数平方的转换乘数是 **4**。这是规范转换，不表明旧矩阵元错误，也没有通过拟合 bootstrap 数值来选择乘数。

当前输出为系数的模；任意本征态相位下的有符号原始矩阵元原样保留。转换不认证 stress 守恒、primary 身份或有限 N 的共形对称性。

## 结果和覆盖

| N | 旧来源系数 | 当前 canonical-I 系数 |
|---|---:|---:|
| 5 | 0.0803671578 | 0.1607343156 |
| 6 | 0.0945351051 | 0.1890702102 |
| 7 | 0.1053232017 | 0.2106464033 |
| 8 | 0.1138968740 | 0.2277937479 |
| 9 | 0.1209425944 | 0.2418851887 |
| 10 | 0.1268928738 | 0.2537857475 |
| 11 | 0.1320186101 | 0.2640372202 |
| 12 | 0.1365108887 | **0.2730217774** |

N5–9 使用审计目录中的近期 Tcc 数据，N10/11 使用已审计的同模型点历史通道，N12 使用 Job 3285。各来源和 SHA 分别写入表格与输入清单；不是重新计算所有尺寸。

- `stress_N5_N12_canonical_I.csv`：8 个尺寸的 leading stress 模、平方和球谐因子。
- `OPE_existing_channels_canonical_I.csv`：64 条既有通道记录，包括已保存的 raw/projected 视图。仅 stress 数值转换，其他通道保持来源规范；各尺寸 OPE 覆盖仍有缺项。
- `N12_OPE_towers_canonical_I.csv`：保留全部 65 条塔记录，其中 8 条原始 spin-2 singlet 矩阵元估计转换为同一提取规范。高阶行仍是身份未定的估计，不能直接作为已认证 primary 的 CFT OPE。
- `stress_infinity_fits_canonical_I.csv`：24 个模型/窗口结果，包含 N≤11 与 N≤12 的比较。
- `input_manifest.csv` 与 `verification.json`：输入 SHA 和验证回执。
- `convert.py`：可重复的唯一转换入口；始终从明确的旧来源读取，避免重复乘 2。

## 外推

沿用 \(g_N\) 序列，采用 \(a+b/N\)、\(a+b/N+c/N^2\)、\(a+b/\sqrt N\)，起始尺寸为 5、6、7、8，终止尺寸为 11 或 12，至少保留一个残差自由度。所有系数已在 canonical-I 规范下重新拟合。

线性 \(1/N\) 外推：N5–12 得 \(\lambda_{I,\infty}=0.3502136305\)；N6–12 得 \(0.3549809255\)。二次 \(1/N\) 和线性 \(1/\sqrt N\) 的结果继续单独列出；模型漂移不是统计误差。规范转换不能消除有限尺寸效应。

## 验证与 bootstrap 边界

验证包括：单位张量范数、独立 Gauss–Legendre 球面积分、N5–9/N12 实际原始和投影矩阵元重放、N10/11 历史值交叉匹配、spin-2 塔逐行重放、拟合线性缩放、平方乘 4，以及转换前后 Ward 推算的 \(C_T\) 不变。全部输入在读取后再次检查 SHA，确认未被本脚本修改。

我们自己的 canonical-I block 可以定义为由上述两点/三点结构缝合所得的 block，不另加自旋相关乘数。在这一自定规范中不存在待选择的 \(b_2\)。但另一套 bootstrap 的实际 block 可能使用不同乘数，不能把它的 \(b_2\) 也直接设为 1。

如果以后转到等距 SO(5) CG 并采用我们的 canonical-I block，内部 singlet 系数为 \(\sqrt5\lambda_I\)；T14 scalar 系数为 \(14^{1/4}f_{\phi\phi t}\)。这个内部表示转换与本目录固定风味分量结果分开记录。外部 bootstrap 的比较仍需匹配 block 和表示规范。

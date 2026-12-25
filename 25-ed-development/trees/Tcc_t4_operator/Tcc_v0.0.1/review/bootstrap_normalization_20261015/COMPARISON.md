# Fuzzy-sphere trace OPE → 当前 simpleboot VSTT4 的归一化桥接

2026-10-15。只读检查 bootstrap 方程与配置；没有修改 crossing、gap 或运行作业。新核对记录放在 Tcc 测试分支。

## 结论

**用户给出的 N5–N11 表不能原样填入当前 bootstrap 的 OPE 坐标。需要按通道乘不同的、与轨道数 N 无关的因子。** 转换后可以在同一系数规范下比较，但有限尺寸、有限 bootstrap Λ、gap 假设、外维数和物理点的差别仍须另行处理。

源对话：梳理 v-s-t4 mixing crossing equation（历史讨论）。其中有两个不同设置：旧 `{v,s,t4}` 以 vvs 为分母，新 `{v,s,t,t4}` 以 vvt 为分母。以下主表适用于**新四外部 VSTT4，以 vvt 为分母**。

## 1. 当前代码的规范证据

实际生成链为 `generate_o5_vst4.py` → `o5_stt_crossing.py::crossing_matrix_cn` → `o5_vst4_mmatrix.wl` → `o5_vst4_generate.wl` → `AutoEqu_O5_VSTT4(_n).txt`。

- o5_stt_crossing.py:435（原路径 `o5_stt_crossing.py:435`） 明确为 unit-Frobenius / PPP2CN，449–453 行做表示维数换算。
- Birdtrack.m:614（原路径 `Birdtrack.m:614`） 把投影算符除以 `sqrt(dim R)`。
- Birdtrack.m:260（原路径 `Birdtrack.m:260`） 把各个 AA–BB 关联函数的恒等算符系数设成 1。
- SOn_projectorV1_prodgroup.m:42（原路径 `SOn_projectorV1_prodgroup.m:42`） 的 VVVV 单态结构为 δijδkl/5；197 行（原路径 `SOn_projectorV1_prodgroup.m:197`） 的 VVTT 单态为 δij P_T/sqrt(5×14)。
- Birdtrack.m:496（原路径 `Birdtrack.m:496`） 对三个外部腿的 β 直接排序，不另乘维数因子。在本任务唯一、实数、标量 STT 不变量扇区内，这与以下对称三点规范一致；附近历史 `HAVE BUG!!` 注释本身不证明当前扇区有错误。

这些定义一起等价于 bootstrap 表示分量的两点度量

\[
g_R=\frac{P_R}{\sqrt{d_R}},\qquad (d_v,d_t,d_{t4})=(5,14,55).
\]

因此不能只看到 `P_R/sqrt(d_R)`，就直接用 `d_R^(1/4)` 乘物理 OPE；那会漏掉外腿及恒等算符的归一化。

## 2. 一般换算式与推导

用 f 表示 fuzzy sphere 的 trace 系数：物理场的正交表示分量两点函数为 δ，三点内部结构为 `f_abc K_abc`。K 是原始 trace 全缩并不变量，**不是**单位 Frobenius 范数的三腿张量。

把场改为 `Ohat_a=d_a^(-1/4) O_a`，并取单位范数三腿结构 `T_abc=K_abc/||K_abc||_F`。bootstrap 的对称 β 满足

\[
\boxed{\beta_{abc}=f_{abc}\,
\frac{\|K_{abc}\|_F}{(d_a d_b d_c)^{1/4}}.}
\]

检验：两个单位三腿张量缝合时，内部两点逆矩阵为 `sqrt(d_R) δ`，结果恰为 `P_R/sqrt(d_R)`。若采用物理等距 CG 系数 `a_ab^c=f_abc ||K||/sqrt(d_c)`，同式也写成

\[
\beta_{abc}=a_{ab}^{c}\left(\frac{d_c}{d_a d_b}\right)^{1/4}.
\]

对于 vvt，\(\|K_{112}\|^2=14\)，所以

\[
\beta_{vvt}=\frac{14^{1/4}}{\sqrt5} f_{vvt}.
\]

最终所有比值都必须除以这个换算后的 vvt，而不是原始 f_vvt。

## 3. 精确因子

| 通道 | trace 不变量 | 完整不变量范数平方 |
|---|---|---:|
| vvt | v_i v_j t_ij | 14 |
| ttt | t_ab t_bc t_ca | 189/10 |
| ttt4 | t_ab t_cd u_abcd | 55 |
| t4t4t | u_abcd u_abce t_de | 1001/24 |
| t4t4t4 | u_abcd u_cdef u_efab | 17875/567 |
| t4t4s | δ_AB | 55 |

这里求和遍历完整正交表示基。e5 固定轴的 CG，如 `5/sqrt42`、`7/(6sqrt5)`，仅是 K 的一个分量；它们与本表的完整范数不是同一对象。之前固定轴 CG 没有算错，本次是补上到另一套 OPE 规范的桥接。

令 \(R^{FS}_{abc}=f_{abc}/f_{vvt}\)，\(R^{boot}_{abc}=\beta_{abc}/\beta_{vvt}\)。则：

| 比值 | `R_boot = k R_FS` 中的 k | 数值 |
|---|---|---:|
| t4t4s/vvt | √5 / 14^(1/4) | 1.155987114791 |
| t4t4t/vvt | √39 / 12 = √(13/48) | 0.520416499867 |
| ttt4/vvt | √5 × 55^(1/4) / 14^(3/4) | 0.841355712511 |
| ttt/vvt（trace） | √(27/56) | 0.694365074829 |
| t4t4t4/vvt | [528125/49509306]^(1/4) | 0.321375282875 |

此外 `sss/vvt`、`stt/vvt`、`svv/vvt` 的因子也都是 `sqrt5/14^(1/4)`。`TTT_isometric` 是另一种中间约定，不能仅凭改用该列就认为已对齐 bootstrap。

当前生成器在三外腿加一个 singlet 的唯一通道上，CN 张量精确等于 **+K/||K||**；`verify_bridge.py` 逐通道检查了这个相位，而不仅比较范数。因此上述 k 可取正。ttt4 与 t4t4t4 的物理符号仍取决于 t4 的场相位；用户旧表只给 |ttt4|，转换后也只能保留其绝对值。

## 4. 用户 N5–N11 表转换后的数值

下表输入来自用户本轮提供的五位小数比值，没有重新下载集群原始矩阵元；因此只显示相应精度。

| N | β_t4t4s/β_vvt | β_t4t4t/β_vvt | 绝对值(β_ttt4/β_vvt) | β_ttt/β_vvt |
|---|---:|---:|---:|---:|
| 5 | 2.44141 | 2.86154 | 0.66108 | 1.96057 |
| 6 | 2.30529 | 2.59931 | 0.75610 | 1.80780 |
| 7 | 2.20692 | 2.42522 | 0.81901 | 1.70746 |
| 8 | 2.13647 | 2.30355 | 0.86388 | 1.63742 |
| 9 | 2.08563 | 2.21526 | 0.89760 | 1.58635 |
| 10 | 2.04876 | 2.14941 | 0.92397 | 1.54789 |
| 11 | 2.02188 | 2.09920 | 0.94524 | 1.51816 |

新四外部任务的向量顺序见 任务文件:117（原路径 `SO5_vstt4_Gvstt4_3444_Gt32_Gother3_OPE_nvg.m:117`）：

```text
{svv/vvt, 1, sss/vvt, stt/vvt, ttt/vvt,
 ttt4/vvt, t4t4s/vvt, t4t4t/vvt, t4t4t4/vvt}
```

所以 N11 的三个 t4 相关条目按该顺序是 `{|0.94524|, 2.02188, 2.09920}`，而不是用户旧表的 `{|1.12347|,1.74905,4.03369}`。绝对值标记不能被忽略为确定的正号。

## 5. 旧 VST4 的分母与 bootstrap 数值身份

旧三外部任务 `{v,s,t4}` 的 `V$theta$OPE={1,sss,QQs,QQQ}` 固定 **vvs=1**，见 旧任务:114（原路径 `SO5_vst4_GStDt_Gvstt4_3444_Gt32_OPE_nvg.m:114`）。因此其中的 `2.323857313768`、`4.28248865388` 是以 vvs 为分母的坐标，不能直接和上述 vvt 表比较。

若只在**同一个 bootstrap 点**更换分母，应使用

\[
\frac{\beta_{QQs}}{\beta_{vvt}}
=\frac{\beta_{QQs}}{\beta_{vvs}}
\frac{\beta_{vvs}}{\beta_{vvt}},
\]

QQQ 同理。新任务 109–110 行确实用 `fixedOPEsvv=0.2942458445318098` 乘这两个旧种子来构造初值。但是这些旧种子和 frozen VST 点来自不同设置，该乘法是新初值的构造，不能据此把它们包装成同一个已收敛物理解。

指定对话也注明 QQs、QQQ 在部分 navigator 迭代中几乎未动、梯度极小。因此“初值/继承坐标”和“有稳定约束的最终 OPE”必须区分；本次不认证这些 bootstrap 坐标的物理收敛性。

## 6. 新算出的 444 与上一轮差异

前一轮 N4–N7 的 O55 结果也要乘 `0.321375282875`：

| N | 原 trace λ444/vvt | 当前 bootstrap 规范 β444/βvvt |
|---|---:|---:|
| 4 | 47.136192 | 15.148407 |
| 5 | 28.306574 | 9.097033 |
| 6 | 21.152161 | 6.797782 |
| 7 | 17.494943 | 5.622442 |

这些仍然是有限 N 微观插入估计。本次转换**不会消除同一通道 O55 与 Q_G 两条路线的差别**：两条路线都乘相同 k，其比值完全不变。N7 的 ttt4 两路线仍相差约 3.15 倍，t4t4t 仍相差约 9%；不能用规范转换解释掉这项物理系统误差。

## 7. 验证与适用范围

`verify_bridge.py` 做三项交叉验证：

1. 正交 STF 分量基中直接收缩完整 14、55 表示，数值计算所有不变量范数。
2. 使用 bootstrap 生成器的精确调和投影/高斯矩，得到有理数范数，与第 1 项吻合。
3. 在三腿加 singlet 的唯一通道检查生成器的 CN 结构符号为正。

另有独立审查用整数对称张量基和精确无迹投影，得到 `||K442||²=1001/24`、`||K444||²=17875/567`，与主计算一致。可复现证据为 `bridge_verification.json`、两份转换 CSV 和验证脚本。

完成的是当前标量外态系统的**系数规范对齐**，不是物理极限对齐。还需匹配 bootstrap 的外维数、gap、Λ/收敛状态及 fuzzy sphere 的有限 N/主态识别/插入依赖。例如当前 frozen VST 点的 Δs≈2.258 与现有 N11 fuzzy sphere 的 ΔS≈2.822 本身就不一致，不能只拿 OPE 的接近程度作同一 CFT 的证明。这里所有目标场的时空自旋为 0，不涉及 stress tensor 的另一个时空自旋归一化问题。

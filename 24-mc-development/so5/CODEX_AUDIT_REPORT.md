# `so5_sphere_qmc` 深度代码审查与联合修复报告

- **最终结论**：**通过（Consensus Sign-Off — 0 遗留缺陷，0 项超 2 轮未决问题）**
- **审查模型**：OpenAI Codex (`gpt-6.2-astra`, `effort="ultra"`) 与 Antigravity 双向独立审计
- **最终本地验证**：**71/71 单元测试全绿**（`32.750s`，单线程 BLAS，零 `RuntimeWarning`），**29/29 `.py` 文件通过 Python 3.9 AST 语法检查**，**14/14 独立对抗数值探针零异常**。
- **结构化数据**：codex_audit_report.json

---

## 1. 审计与修复流程总览

本项目经历了两个协作阶段：
1. **阶段一（只读多轮审查 R1–R5，热会话 `cdx-891a30f1`）**：由 Codex 对全部 16 个源码模块进行只读审计、我方修复并回归验证，全程复用同一热会话保持 **93.4% → 96.5% 输入缓存命中率**，累计定位并关闭了原始 44 项（`#1`–`#44`）及后续引入的回归问题，并明确了 8 项固有设计/精度边界（`accepted_design_scope`）。
2. **阶段二（Codex 直接写修复 + Antigravity 逐行 diff 独立审计，Fix R1–R2）**：按新策略切换为 Codex 在 `workspace_write` 沙箱直接审查并修改源码、我方逐行审阅全部 diff 并执行全量测试与 14 项对抗数值探针：
   - **Fix R1**（`cdx-4cd3ddd5`）：Codex 一次性修复了 R5 留下的 10 项边界缺陷（引入整数 dyadic 晶格精确归约、标度无关 jackknife SE、序保持 crossing 分支追踪、居中 SVD 线性拟合等），但在收尾验证时触及 1500s 超时。我方独立审计 diff 并运行 14 项探针，检出 **4 项具体遗留/回归（F1–F4）**。
   - **Fix R2**（`cdx-f837775f`，缓存命中率 **96.8%**）：Codex 在严格限定范围内完整修复全部 F1–F4。我方逐行审计全部 5 个修改文件的 diff、重跑 14 项对抗探针与全量 71 项测试，**零新问题、全部通过**（任一问题最大返修次数仅 **1 次**，远低于 2 次终止阈值）。

| 轮次 | 会话 / 作业 ID | 模式 | 耗时 | Input / Cached Tokens (命中率) | 关键产出 |
|---|---|---|---:|---|---|
| Audit R1 (Turn 2) | `cdx-891a30f1` / `9a72d500...` | `verify_readonly` | 430.1s | 5.64M / 5.27M (**93.4%**) | 发现原始 44 项问题（`#1`–`#44`）；本地全修（47/47 tests OK） |
| Audit R2 (Turn 3) | `cdx-891a30f1` / `93bba78a...` | `verify_readonly` | 788.8s | 9.10M / 8.62M (**94.7%**) | 15 项关闭，29 项部分，12 项新问题；本地全修（48/48 tests OK） |
| Audit R3 (Turn 4) | `cdx-891a30f1` / `6bbe40cc...` | `verify_readonly` | 609.7s | 14.43M / 13.87M (**96.1%**) | 8/12 R2 关闭，+11 原始关闭，7 项 `accepted_design_scope`，11 项回归；本地全修 |
| Audit R4 (Turn 5) | `cdx-891a30f1` / `a8e22974...` | `verify_readonly` | 654.6s | 17.31M / 16.65M (**96.2%**) | 引入 `_xfloat.py`、schema v5、$O(C)$ VEV、fail-closed provenance（49/49 tests OK） |
| Audit R5 (Turn 6) | `cdx-891a30f1` / `cc896442...` | `verify_readonly` | 383.1s | 19.98M / 19.27M (**96.5%**) | `#40` 接受为设计边界，R4 主体全关，定位 10 项极端数值/校验边界 |
| Fix R1 + Diff Audit | `cdx-4cd3ddd5` / `a3d5d32a...` | `workspace_write` | 1510.4s | 超时前完成 12 文件编辑 | 修复 10 项主体（66/66 tests OK）；我方 diff 审计与探针检出 F1–F4 |
| Fix R2 + Diff Audit | `cdx-f837775f` / `4a7c3472...` | `workspace_write` | 653.8s | 2.00M / 1.94M (**96.8%**) | F1–F4 全修（5 文件）；我方 diff 审计 + 14 探针 + **71/71 tests 全绿** |

---

## 2. 核心物理与数值缺陷修复汇总

### 2.1 解释并消除早期 PQMC 与 ED 偏差、谱振荡与负能隙/负标度维数
1. **单态通道与非对角连通关联函数（`correlators.py`）**：
   - 修正多锚点时间对构造的严格反射对称性、按精确时间片记录 1-point 期望值，并使用基于精确整数 dyadic 晶格的 **$O(C)$ 跨链无偏/加权比 VEV 扣除**（消除自关联偏置、大权重抵消和极值下溢）。
   - 替换数据依赖的短 $\tau$ 拟合权重为严格 SNR 门控（`rel_se <= 0.25`）平台窗口上的**等权对数线性拟合**并显式记录 `fit_weights` / `fit_window_taus`；固定向量变分 GEVP 严格在训练点之外的 held-out 滞后（`src_i > id_ref` 且 `tau > t_d`）拟合，避免逐点最大本征值凸偏置与短 $\tau$ 振荡污染。
   - 禁止不规则 $\tau$ 网格执行固定下标差分，并强制 `tau_steps` 与物理 `taus` 坐标及步长增量一致。
2. **Richardson 外推与标度分析（`critical_analysis.py`, `__main__.py`）**：
   - 对 `fit_window_taus`、`fit_weights`、`n_anchors`、`min_buffer`、`gap_method`、`diff_shift_tau` 及 GEVP 参考滞后实行 **fail-closed** 溯源校验（且将关联函数元数据不匹配隔离，不破坏等时 `energy`/`m2`/`multipoles` 外推）。
   - 增加正定性与物理边界门控（`m2`/`s0`/能隙/标度维数拒绝非正或低 SNR 外推，无量纲比值门控 `[0, 1]`，并允许 $N=1$ 精确零偶极 `0 ± 0`），杜绝负能隙与负标度维数混入结果。
   - crossing 寻找改用扫描窗相对去重阈值（`1e-6 * width`）与基于全部实根（含窗外根）的**斜率方向 + 序保持分支追踪**；线性漂移拟合与 `linear_limit` 改用居中缩放 SVD 与精确二点截距（消除 `1e-170` 下溢与 `1.7e308` 溢出）。
3. **采样稳定性、权重重加权与 MALA（`afqmc.py`, `mala.py`）**：
   - 修正非对易矩阵指数 Fréchet 导数力项与零权重桥接隔离，增加基于 Weyl 扰动界 + 跨时间片行列式一致性的 **$J$-度量数值稳定性监控**，防止高条件数下静默 QR 精度崩塌。
   - 修正极端桥接权重下子正规下溢与原始物理权重尺度契约（`bridge_weight <= 1e100` 保持精确物理权重，仅极端 `> 1e100` 记录显式 `weight_log_scale`）。
4. **高精度扩展指数归约与并行检查点（`_xfloat.py`, `parallel.py`, `angular.py`）**：
   - 新建 `_xfloat.py`，采用 IEEE-754 `frexp`/`ldexp` 扩展指数 `(mantissa, exp2)` + 精确整数 dyadic 晶格 + 一阶双精度余项 `(W_lo, WY_lo)` + 非负正交 OLS 流式矩分解 `(W, WY, sU2, sQ, beta, sE2)`：
     - 彻底消除混合极值权重（如 `[1e-200, 1e160, 1e160]` 配 `[1e300, 0, 0]`）分子丢失、大偏移（`2**53 + [0,2,2,2]` 跨批合并与 `[2**53, 2**53+2]` / `[-2**53, -2**53]` 近抵消链）舍入误差、jackknife SE 极值下溢/溢出，以及跨批次 recentering NaN。
   - 并行 `tau_int` 上移至 coordinator 按全局池化均值计算，实现 **worker 划分不变性（`#36`）**、**单位缩放不变性（`±1e-200`）** 与 **粗化零抵消（`R4-6`）**；移除无界增长的死列表 `block_energy_means` / `block_m2_means`。
   - 检查点升级为 **schema v5**：强校验 `weight_log_scale`、非负历史权重、`int64` 原始 dtype（禁止浮点截断）、规范 `(m, e)` 编码、无桥接精确单位权重不变量及 Cauchy-Schwarz / $U_2 = Q + W^2/n$ 代数一致条件，并兼容读取无 `*_lo` 字段的早期 schema-5 检查点。
   - `angular.py` 消除 `1e-30` 绝对分母下限，并在比值/SE 溢出时 fail-closed 返回 `(None, None, "nonfinite_ratio")`。
5. **精确对角化校验与工程边界（`ed_correlators.py`, `resources.py`, `transfer_check.py`, `requirements.txt`）**：
   - `ed_correlators.py` 对 `tau == 0.0` 强制精确零间隔，对 `tau > 0` 使用基于端点的 IEEE-754 减法噪声容差（兼容 `dt=1e-5` 中心插入对并拒绝超大 $\Theta$ 下的畸形间隔）。
   - 修复并发检查点目录锁清理、worker 单线程 BLAS 检测、`ResourceMonitor` 内存上界、`--qmc-only` 随机数不变性，以及 `scipy>=1.9` 依赖声明。

---

## 3. 双方确认的设计边界（`accepted_design_scope`）

共 8 项（`#2, #4, #10, #12, #19, #31, #32, #40`），均非程序缺陷，并在代码/元数据中显式标注：
- **`#2` (`afqmc.py`)**：float64 下的 $J$-度量 fail-fast 监控（Weyl 界 + 跨片行列式校验），而非任意精度 UDV。
- **`#4` (`afqmc.py`/`angular.py`/`correlators.py`)**：固定物理投影时间 $\Theta$ 下单指数 Trotter/HS 分裂累积为 $O(\Delta\tau)$（需配合 Richardson $\Delta\tau \to 0$ 外推）。
- **`#10` (`mala.py`)**：有限步长 MALA 漂移与步长合法性契约。
- **`#12` & `#19` (`correlators.py`)**：单 $\Theta$ 有限投影污染警告属启发式，固定向量 GEVP jackknife SE 条件于样本窗选。
- **`#31` (`resources.py`) & `#32` (`transfer_check.py`)**：资源外推方法匹配要求与 Sobol 截断正态分位数范围。
- **`#40` (`parallel.py`)**：显式记录 `checkpoint_timing_mode="pre_final_write"`——单次原子落盘前采集累积墙钟/CPU 快照（同进程后续检查点自动计入前序写入耗时；因果上单文件无法包含其自身落盘完成后的耗时）。

---

## 4. 最终修改文件清单与验证结果

### 核心修改模块
- [\_xfloat.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/_xfloat.py)
- [afqmc.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/afqmc.py)
- [angular.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/angular.py)
- [correlators.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/correlators.py)
- [critical_analysis.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/critical_analysis.py)
- [ed_correlators.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/ed_correlators.py)
- [mala.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/mala.py)
- [model.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/model.py)
- [parallel.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/parallel.py)
- [resources.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/resources.py)
- [summarize.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/summarize.py)
- [transfer_check.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/transfer_check.py)
- [\_\_main\_\_.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/__main__.py)
- [requirements.txt](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/requirements.txt)

### 测试套件
- [test_angular.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/test_angular.py)
- [test_correlators.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/test_correlators.py)
- [test_critical_analysis.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/test_critical_analysis.py)
- [test_fixes.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/test_fixes.py)
- [test_parallel.py](../../01-so5-pqmc/20261212-production/so5_sphere_qmc/test_parallel.py)

### 最终自动化验证命令与结果
- **全量单元测试**：`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B -m unittest discover -s so5_sphere_qmc -t . -v` → **Ran 71 tests in 32.750s — `OK`**
- **Python 3.9 语法检查**：29/29 `.py` 文件 `ast.parse(..., feature_version=(3, 9))` → **0 errors**
- **对抗数值探针**：14/14 项独立探针（跨批/续算 `2**53+[0,2,2,2]`、近抵消链、粗化 `R4-6` `tau_int`、worker 划分不变性、$\pm 50000$ 指数关联函数、比值溢出、`1.7e308` 拟合、大下标网格）→ **0 findings**

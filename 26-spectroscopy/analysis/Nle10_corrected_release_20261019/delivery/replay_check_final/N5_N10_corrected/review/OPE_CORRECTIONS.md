# 修正 v1：OPE 规则、科学依据与测试收据

本文件对应本修正目录内的 `code/ope.py`、`code/signed_cg.py`、`inputs/cg/signed_cg_certificates.json` 和 `tests/test_ope_corrections.py`。旧包、旧审计及集群状态保持不变。本工作只运行合成夹具和冻结的 107 行审计回归；正式 N5–10 fullQ 处理及 97 通道闭合由总入口执行。

## 规则及字段

| 内容 | 修正规则 |
|---|---|
| diagonal-T | 先除有证明的 signed CG，再逐 N 拟合；组件符号、原始 `me_1/me_2` 均保留。 |
| signed CG 未核实 | 数值保留为明确的 magnitude-only；`signed=False`、`coefficient_kind=magnitude_only_unknown_signed_CG`、physical 字段为空。 |
| 内部重数未解析 | 继续 blocked，数值系数为空，不能标零或禁戒。 |
| odd-T | 全局物理发布关闭；minus、plus 数值诊断和可正规化响应仍保存；`status=ok` 仅表示数值可用。 |
| Bose 不允许的 odd-T primary | 保留响应并标 `Bose_primary_forbidden_response_retained`；新 `diagnostic_named_responses.csv` 不混入常规 named core。 |
| 未固定场相位的比较 | 对有限 N 的矩阵系数先取模再拟合，不能对负的拟合截距取模。 |
| RouteDiff | 只比较不同微观插入（a.route != b.route），共同主尺寸、同一单位；双方均为认证有符号不变量时比较有符号系数，否则比较“逐 N 模长后拟合”的截距之差。没有不同插入比较时为空。 |
| 反向一致性 | 同一微观插入的 Hermitian 反向差单列 `reverse_consistency_diff` 和状态；不作为插入路线不确定度。 |
| 模型差 | 调用共享 `fit_policy.extrapolate_policy`；二次与 sqrt 采用与主拟合相同的实际主尺寸。全尺寸替代模型另列。 |
| 全部误差单位 | SE、窗口差、主误差、模型差、同窗截距/SE、RouteDiff、反向一致性差同时提供 3j/iso/trace 版本；缺失不填零。 |
| 输入 | 整数源必须为 `full_saved_KK_Q_sources_no_tail_drop_v1`，捕获权重=1、丢弃权重=0、完整源范数=1；无旧裁尾 fallback。 |
| 命名 | `operator_key` 与旧别名不变；增加 `name_status`/`alias_scope`，prime 名称明确只是 parity-resolved 能量排名的 KK 候选别名。`S_minus` 保持 P− 单态基础名。 |

`physical_publication_allowed=True` 仅表示相应有限窗口数值没有被当前已识别的规范/选择规则门阻止。**它不是 CFT primary 或连续 CFT 系数认证**。所有输出明确 `certified_CFT=False` 和 `estimate_scope=finite_window_local_operator_proxy_CFT_uncertified`。原有 54 个 named-core 数值在此意义下仍是有限窗口估计；其中 odd-T 物理字段应为空，不能以名称或稳定拟合补回认证。

## 通用 signed CG 证明

取 SO(5) 表示 R 的正交数值张量基 B_R，令 Q 是五维实对称无迹矩阵。定义

`A_R(Q) = B_R^T [sum_over_tensor_slots Q] B_R`。

此构造在 SO(5) 作用下协变为 14 表示。本次逐一验证 B_R 的正交性、Casimir、十个生成元对子空间的封闭性，以及 A_R 的协变性。再独立计算 R⊗14 的 Casimir 目标本征空间维数，只有 R 重数为一且 A_R 非零时才使用该构造。

对完整正交 14 基 E_A，Schur 引理给

`sum_A A_R(E_A)^T A_R(E_A) = s_R^2 I_R`。

因此 `U_(x,A),z = A_R(E_A)_(z,x)/s_R` 是单位等距 CG。其总体相位明确固定为 **正的 projected tensor-sum**，插入方向为 `G=diag(−1,−1,−1,−1,4)/sqrt(20)`。对于对称无迹 R，这与旧 trace 不变量的正 zonal 相位一致；对 10、35p 则是本包明确采用的唯一不变量相位约定，并未把旧模长表假定为正。

同时对角化 SU(2)_A/B Casimir 得到整个 SO(4) sector 子空间。要求其维数恰等于 `(2sA+1)(2sB+1)`，再检验 A_R(G) 在该子空间内为标量。该标量除以 s_R 即 signed CG。它不依赖某个权重向量的任意复相位，也不依赖 N、矩阵元大小、拟合值或单独的数据行。

证书覆盖九个输入表示、七种 sector，共 63 个有明确状态的键；其中 16 个为非零、重数一、几何认证键，属于 5、10、14、30、35p、55。35×14→35 和 81×14→81 仍有两份，全部保持未解析。sector 缺失与组件为零另有状态，均不冒充 OPE 为零。

所有已有 CG 模长都逐键交叉核对，最大差为 `7.22e−16`。数值基仅通过 `np.load(..., allow_pickle=False)` 读取；SHA-256 保存在证书中。主分析运行期只读 JSON，不运行几何求解，也不需要 SciPy。

## 107 行回归与新增证明

冻结审计夹具的 107 条 diagonal-T 分量全部获得一般几何证书，其中 77 条曾进入 route fit。原 60 条独立符号证明全部逐条吻合，包含原 24 条负 CG。其余 47 条也得到证明，其中另有 6 条负 CG，故 107 行共有 **30 条负 signed CG**。

测试直接以保存的组件矩阵元和正规化值重新调用新 `normalize()`，与逐行 signed-CG 预期结果比较，容差为 `1e−10 max(1,abs(x))`。该测试不是将原符号规则硬编码到每条数据行：全部符号来自 `(representation,sector)` 的可再生证书。

例如 R=14 的 signed CG 为：s0_s0 `+1/sqrt(3)`、half `+1/(2sqrt(3))`、s1_s1 `−1/(3sqrt(3))`。旧相反组件符号在除以这些 signed CG 后给出相同不变量系数。额外的通用键包括 `35p|14|35p|s0_s2=−0.408248290463863` 与 `10|14|10|s0_s1=−0.218217890235992`；正式输入是否存在对应行由总入口统计。

## odd-T 和负截距

旧 SO(5) 跨 sector covariance JSON 继续登记为来源证据，但不再设置全局 `tensor_odd_sign_validated=True`。每个可正规化 odd-T 行保留：

- 当前 minus 的 `lambda_3j` 与 `lambda_*_tensor_minus_diagnostic`；
- plus 的 `lambda_*_tensor_plus_diagnostic`；
- `physical_publication_allowed=False`、明确的未核实状态和空 physical 字段。

对于因 Bose primary 条件不适用的非零 odd-T 响应，原矩阵量仍可记录为 finite-window response，不能重新标 primary OPE。该变化还避免用缺失值静默丢弃已计算的数值。

负模长截距测试采用全部有限 N 值为正的 `1/N−0.05`。其截距必须保留 `−0.05`，与常数 `0.1` 路线的 RouteDiff 为 `0.15`。旧的 `abs(abs(intercept_A)−abs(intercept_B))` 会错误给 `0.05`，新测试明确拒绝该处理。真正有符号不变量的负截距则可保留为有符号数值，仍不能独立证明连续 CFT 身份。

发布前另修正一项误差语义：`route_comparisons.csv` 保留所有 pair 的数值和兼容的 `route_diff` 差值列，但新增 `comparison_type`。不同微观插入为 `different_insertions`；同一插入的正反向测量为 `same_insertion_reverse_consistency`。后者即使差值精确为零，也只说明同一测量的反向一致性，不能赋予 T×T→T_prime 等通道一个“路线不确定度为零”的结论。

各 route 的公开 `route_diff` 只从不同插入的可拟合 pair 聚合；若只有同插入正反向比较，则保持 NaN，状态为 `no_different_insertions_comparison`。若存在不同插入但共同尺寸不足，则仍为 NaN，状态为 `different_insertions_insufficient_common_sizes`。同插入差值单列 `reverse_consistency_diff`、`reverse_consistency_status`（同义 `reverse_consistency_diff_status`）及三套系数单位。TTS 的 S/T 和 φφS 的 phi/S 比较仍作为数值路线差。两类差均不并入主误差。

## 测试门及复现

首次先通过 31 个纯合成正负夹具，才生成最终几何证书；随后完整 36 项测试通过。发布前的路线误差语义修正另增加 6 个正负夹具，最终为 **37 个合成门禁、42 项完整测试**，均通过。其中含合成 fullQ end-to-end 小样本，验证 odd-T 响应仍进入 routes、physical 字段为空以及 Bose-response 标签；另验证 reverse-only 的零不能成为路线误差、不同插入的零是有效比较、缺少共同尺寸应为空，以及两类差的单位缩放。负截距保护保持通过。没有对正式新数据做局部或全局 processing。

数据测试 runtime 为 Python 3.12.14、NumPy 2.3.5、pandas 3.0.1。证书生成 runtime 为 Python 3.14.6、NumPy 2.4.6。均显式选用已有环境，没有安装或修改全局依赖。

从本修正目录执行（PowerShell）：

```powershell
$env:PYTHONIOENCODING='utf-8'
$env:OPENBLAS_NUM_THREADS='2'
$env:OMP_NUM_THREADS='2'
& 'C:\Users\researcher\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' tests/test_ope_corrections.py --fixtures-only
python code/signed_cg.py --basis inputs/cg/signed_cg_numeric_bases_v1.npz --cg inputs/cg/cg_factors.json --out inputs/cg/signed_cg_certificates.json
& 'C:\Users\researcher\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' tests/test_ope_corrections.py
```

JSON 证书随交付包保存。正常解压复算直接使用它；跨 NumPy/BLAS 重生成证书的浮点末位可能变化，应比较科学容差与状态，而不要求重新生成的证明 JSON 字节相同。正式数据分析使用保存的证书时不受此项影响。

`OPE_fixture_gate.json`、`OPE_test_receipt.json` 与 `OPE_scientific_receipt.json` 保存测试及来源摘要。本轮不改变 root 负责的 97 通道闭合、P/D 分类、工作簿和 ZIP 流程，也不把这些局部测试替代其最终全局验收。

# 逐项审计裁决

原答复见 evidence/。
部分条目审查用户引述或科学前提。
较强推论不伪称旧答复原话。

| ID | 范围 | 待审命题 | 裁决 | 更正 | 证据 |
|---|---|---|---|---|---|
| V01 | 版本 | N5–10使用Tcc v0.2.7 | 已验证 | 发布标签与生产源码一致。30个源码逐字节匹配。96个基础输入匹配。另查全部fullQ/half输入。 | provenance_summary.json（原路径 `provenance_summary.json`）、supplementary_provenance.csv（原路径 `supplementary_provenance.csv`） |
| V02 | 版本 | Tcc_v0.0.1就是当前最新分支 | 需限定 | 它是历史分支名。其提交与v0.2.7相同。另有更晚分析分支。生产内核没有差异。 | git_refs.csv（原路径 `git_refs.csv`）、provenance_summary.json（原路径 `provenance_summary.json`） |
| V03 | 版本 | N5–11最新结果均标为v0.2.7 | 需限定 | N11复用了v0.1.16基底。后续记录为v0.2.7。复用本身不等于错误。分阶段来源必须保留。 | N11_producer_stages.json（原路径 `N11_producer_stages.json`） |
| V04 | 版本 | N12后续任务版本尚未统一 | 已验证 | 实际脚本包含v023/v024/v026。v027未覆盖整条链。本轮没有修改这些任务。 | job_script_versions.csv（原路径 `job_script_versions.csv`）、fresh_remote_snapshot.json（原路径 `fresh_remote_snapshot.json`） |
| S01 | 文献覆盖 | TableVI共有129项 | 已验证 | 独立解析PDF后逐项一致。P23、D76、空白30。空白中包含真空。 | tableVI_independent_comparison.json（原路径 `tableVI_independent_comparison.json`）、tableVI_independent_pdf_inventory.csv（原路径 `tableVI_independent_pdf_inventory.csv`） |
| S02 | 文献覆盖 | N10复现TableVI全部129行 | 已验证 | 同打印精度的能谱对应成立。最大差约4.99625e-4。它不认证全部表示身份。 | tableVI_independent_comparison.json（原路径 `tableVI_independent_comparison.json`）、paper_identity_audit.csv（原路径 `paper_identity_audit.csv`） |
| S03 | 文献覆盖 | N5–10具有对应记录，身份仍是假设 | 已验证 | 对应采用量子数及能序。跨N算符身份仍是假设。不能改称波函数连续追踪。 | [scientific_review.txt](../../reviewer/scientific_review.txt) |
| S04 | 谱与身份 | 共有359条轨迹，稳定15条 | 需限定 | 它们满足已定数值规则。稳定不是CFT身份认证。10条含文献或标定依据。标定锚点不是独立证据。 | common_tracks.csv（原路径 `common_tracks.csv`）、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| S05 | 谱与身份 | 旧61条都是已识别primary | 错误 | 旧规则只支持候选轨迹。能序与平滑性不能认证P。混合及跨N错配仍需保留。 | [scientific_review.txt](../../reviewer/scientific_review.txt)、previous_claims_thread.json（原路径 `previous_claims_thread.json`） |
| K01 | KK | 目前没有可可靠宣称新确定的P/D | 需限定 | 严格CFT认证尚未建立。但原文空白态已有KK支持。此前漏汇总了混合投影。 | [SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md)、corrected_cross_N_tracks.csv（原路径 `corrected_cross_N_tracks.csv`） |
| K02 | KK | 35′是最清楚的有限尺寸primary识别 | 需限定 | 可保留为有限窗候选。严格零有降能mask机制。不能升级为独立身份认证。 | [SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md)、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| K03 | KK | 共有19条新增候选轨迹 | 错误 | 应拆成7空白与11原表外。另1条原文存在但身份未决。前两类共18条候选。一条C2=15仍有表示歧义。 | corrected_cross_N_tracks.csv（原路径 `corrected_cross_N_tracks.csv`）、paper_existence_label_corrections.csv（原路径 `paper_existence_label_corrections.csv`） |
| K04 | KK | 四个重点候选具有低K支持 | 已验证 | 所列有限窗数字成立。四阈值支持也成立。它们仍是有限N候选。 | highlighted_N10_modes.csv（原路径 `highlighted_N10_modes.csv`）、primitive_reconstruction_summary.json（原路径 `primitive_reconstruction_summary.json`） |
| K05 | KK | 35′标量K²=0、权重1、展宽0 | 已验证 | 有限窗数字已独立重建。其降低目标不存在。零列由严格降能mask强制。它不独立验证生成元。 | structurally_automatic_lowK.csv（原路径 `structurally_automatic_lowK.csv`）、35prime_structural_zero.csv（原路径 `35prime_structural_zero.csv`） |
| K06 | KK | 保存的KK投影算术正确 | 已验证 | 467边及180投影独立重建。9885模式全部通过门槛。没有重新施加微观算符。 | primitive_reconstruction_summary.json（原路径 `primitive_reconstruction_summary.json`） |
| K07 | KK | 四个阈值都有主导低K支持 | 已验证 | 阈值支持数字成立。它只检验同一保存矩阵。不能把它改称窗口收敛。 | [SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md) |
| K08 | KK | 低K模式作为primary候选 | 需限定 | 24个paper-D记录也过门。它们涉及8条轨迹。不能据此翻转原文D。高K也不能自动改判D。 | paper_D_lowK_conflicts.csv（原路径 `paper_D_lowK_conflicts.csv`）、[SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md) |
| K09 | KK | 非零展宽模式属于混合primary候选 | 需限定 | 413候选中302有非零展宽。σΔ不是拟合误差。混合态不能直接称scaling态。 | independent_metrics.json（原路径 `independent_metrics.json`）、[SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md) |
| K10 | KK | 目前没有新确认的descendant家族 | 已验证 | 尚缺归一化P/K家族连接。整数能隙只提供假设。此结论仅限当前证据。 | independent_paired_fits.csv（原路径 `independent_paired_fits.csv`）、[SCIENCE_REPORT.md](../../kk/SCIENCE_REPORT.md) |
| K11 | KK | 真空、J及tuned stress列作标定态 | 已验证 | J用于尺度标定。stress用于调g。不能重复作为独立共形检验。 | [scientific_review.txt](../../reviewer/scientific_review.txt) |
| O01 | OPE规范 | canonical-I stress需乘2 | 已验证 | 球谐及两点结构独立推导。λI=√(15/2)r=2fH。它不是作者漏因子的证明。 | geometry_checks.json（原路径 `geometry_checks.json`）、paper_equation_pages.json（原路径 `paper_equation_pages.json`） |
| O02 | OPE规范 | 0.1578048284是候选换算值 | 需限定 | 数值乘法本身成立。但绝对系数规范未定义。该CG量应置于明确比值中。还需确定目标block规范。 | geometry_checks.json（原路径 `geometry_checks.json`）、[REPORT.md](../../ope/REPORT.md) |
| O03 | OPE规范 | √2只是原文内部一致性线索 | 已验证 | 原文数值代入确有矛盾。它不能定位错误环节。也不能据此修补N12。 | [REPORT.md](../../ope/REPORT.md) |
| O04 | OPE规范 | 对角T的模长CG约化保留有符号λ | 错误 | 分量符号不等于不变量符号。清单含107条对角T记录。24条已证明CG负号。主s0最低TTT锚仍可保留。 | geometry_checks.json（原路径 `geometry_checks.json`）、affected_signed_tensor_components.csv（原路径 `affected_signed_tensor_components.csv`）、component_sign_summary.json（原路径 `component_sign_summary.json`） |
| O05 | OPE规范 | 两标量三点总只有一个系数 | 需限定 | 时空结构可以唯一。内部SO(5)仍可有重数。35×14→35有重数2。81×14→81也有重数2。 | geometry_checks.json（原路径 `geometry_checks.json`） |
| O06 | OPE规范 | S偶宇称投影可以恢复禁戒零 | 已验证 | 2245条异宇称记录独立核验。d−8p最大约1.08e-12。零值适用于S_even。原始S组合并不全为零。 | PH_forbidden_S.csv（原路径 `PH_forbidden_S.csv`）、primitive_summary.json（原路径 `primitive_summary.json`） |
| O07 | OPE规范 | tensor_odd_sign_validated=true | 需限定 | plus和minus均满足PH零。PH不能单独选择符号。有限窗跨sector协变支持minus。全局物理认证应关闭。 | odd_tensor_PH.csv（原路径 `odd_tensor_PH.csv`）、primitive_summary.json（原路径 `primitive_summary.json`） |
| O08 | 旧OPE数据 | 旧620通道已完成统一总表 | 需限定 | 620是记录数，不是认证数。旧收缩截去了混态源尾。97条preferred曲线受影响。必须用fullQ重新约化。 | legacy_source_comparison.csv（原路径 `legacy_source_comparison.csv`）、primitive_summary.json（原路径 `primitive_summary.json`）、legacy_620_affected_channels.csv（原路径 `legacy_620_affected_channels.csv`）、legacy_620_join_summary.json（原路径 `legacy_620_join_summary.json`） |
| O09 | 当前OPE数据 | fullQ保留全部保存Q系数 | 已验证 | N5–10共14951整数矩阵行。源丢弃权重均为零。它不保证原始谱窗完备。 | supplementary_counts.csv（原路径 `supplementary_counts.csv`）、supplementary_provenance.csv（原路径 `supplementary_provenance.csv`） |
| O10 | OPE解释 | TTS路线差唯一源自S污染 | 错误 | 该说法来自用户引用旧回复。路线差确实存在。还可含有限N与外推偏差。不能唯一归因于S。 | primitive_core.csv（原路径 `primitive_core.csv`）、ope_model_sensitivity.csv（原路径 `ope_model_sensitivity.csv`） |
| O11 | OPE解释 | 与论文前三个leading值相容 | 需限定 | 主模型同约定下数值接近。误差不是完整统计区间。模型与路线差不能省略。 | independent_fits.csv（原路径 `independent_fits.csv`）、ope_model_sensitivity.csv（原路径 `ope_model_sensitivity.csv`） |
| O12 | OPE解释 | 与bootstrap已高精度一致 | 未核实 | 尚缺完整规范及固定点匹配。不能据数值接近定归一化。系统误差仍未封闭。 | [REPORT.md](../../ope/REPORT.md)、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| F01 | 外推 | 现有线性外推算术可以复现 | 已验证 | 1531项当前拟合独立重算。另核9605项旧谱拟合。566项旧OPE截距也通过。最大差均低于1e-10。 | fit_summary.json（原路径 `fit_summary.json`）、historical_fit_summary.json（原路径 `historical_fit_summary.json`） |
| F02 | 外推 | err_main与route_diff分列报告 | 已验证 | 计算定义及分列方式成立。err_main不是完整物理误差。它也不是统计置信区间。模型与路线差必须同时保留。 | fit_summary.json（原路径 `fit_summary.json`）、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| F03 | 外推 | 85项旧谱完成N≤11与N≤12外推比较 | 已验证 | 保存尺寸及拟合算术成立。跨模型漂移仍显著。它描述指定调g路径。不能称精确CFT极限。 | historical_independent_fits.csv（原路径 `historical_independent_fits.csv`）、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| F04 | 外推 | 部分D条目的共形族间隔仍有张力 | 已验证 | φ二阶标量族差约0.316。其err_main约0.020。其他模型仍远离零。族归属及渐近区未确定。 | independent_paired_fits.csv（原路径 `independent_paired_fits.csv`） |
| F05 | 外推 | 当前数据是否建立真实CFT极限 | 未核实 | 这是科学前提，非原话引述。原论文讨论walking区。单一路径不足以拆分漂移。还需固定点及修正模型证据。 | [scientific_review.txt](../../reviewer/scientific_review.txt) |
| D01 | 覆盖与作业 | 30993条是矩阵记录，不是独立OPE | 已验证 | 这是历史快照的计数。含多N、多分量与零值。不能改称独立OPE数量。 | [REPORT.md](../../../xy_missing_submit_20261017/report_20261017_2141/REPORT.md) |
| D02 | 覆盖与作业 | N11已有旧半整数结果 | 已验证 | 旧J及有限窗数据确实存在。当前补算扩大能窗与角动量。此前已作相应澄清。 | primitive_half_core.csv（原路径 `primitive_half_core.csv`）、previous_claims_thread.json（原路径 `previous_claims_thread.json`） |
| D03 | 覆盖与作业 | 16/17路径完成，不代表全部需求已齐 | 已验证 | 它是历史路径验收状态。身份对应和6条记录仍待处理。N11扩窗属于另一未完成项。 | [REPORT.md](../../../xy_missing_submit_20261017/report_20261017_2141/REPORT.md)、job_script_versions.csv（原路径 `job_script_versions.csv`） |
| D04 | 覆盖与作业 | 旧47条范围外缺项全是S | 错误 | 其中5条实际为φ/T插入。另一条涉及6.6窗口边界。原分类已被更正。 | [REPORT.md](../../../xy_missing_submit_20261017/report_20261017_2141/REPORT.md) |
| D05 | 覆盖与作业 | 本次N12 Job3285续算已完成 | 已验证 | 旧日志有整链完成标记。它不是后续整条补算链。3888等属于不同作业范围。 | slurm-3285.out（原路径 `slurm-3285.out`）、fresh_remote_snapshot.json（原路径 `fresh_remote_snapshot.json`） |
| D06 | 覆盖与作业 | 4221_11为64线程300GiB | 已验证 | 脚本与Slurm配置一致。128逻辑CPU不等于128线程。历史RSS只代表当时采样。 | fresh_remote_snapshot.json（原路径 `fresh_remote_snapshot.json`） |
| D07 | 数据包 | 最终ZIP已解压复算，主要表一致 | 已验证 | 本轮又核验两包完整摘要。回放一致只证明软件一致。它不能认证物理前提。原包保持不变。 | archive_integrity.json（原路径 `archive_integrity.json`）、[scientific_review.txt](../../reviewer/scientific_review.txt) |
| O13 | 旧OPE数据 | 旧裁尾收缩可当作完整KK源收缩 | 错误 | 完整源应使用V_raw乘全Q。裁尾改变804条共有矩阵行。97条旧preferred曲线受影响。纯态回归不能排除此误差。 | legacy_source_comparison.csv（原路径 `legacy_source_comparison.csv`）、legacy_620_affected_channels.csv（原路径 `legacy_620_affected_channels.csv`）、legacy_620_join_summary.json（原路径 `legacy_620_join_summary.json`） |
| N01 | 算符命名 | 旧1_l0#3被命名为S′ | 错误 | N5–11该条宇称均为负。N11维数为5.321189。它应保留为S_minus候选。不能与正宇称S′混用。 | legacy_name_inventory.csv（原路径 `legacy_name_inventory.csv`）、[xy_analyze.py](../../../xy_ope_20261016/xy_analyze.py) |

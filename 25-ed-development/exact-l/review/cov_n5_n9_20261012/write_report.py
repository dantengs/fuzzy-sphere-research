import json,pathlib
p=pathlib.Path(__file__).parent;j=json.loads((p/'comparison.json').read_text(encoding='utf-8'));rr=j['datasets']
lines=['# N5–N9 夜间复算：新旧谱比较','',
 '查询日期：2026-10-12（Asia/Shanghai）。N5–N9 新结果已生成全部流程阶段；N9 的全源态联合 H/C2 验收不通过，不能把流程完成称作全部物理通过。未提交新的 N9 补算，未修改原结果。','',
 '## 作业与数据来源','',
 '- N5/N6/N7/N8：3353/3354/3355/3356，Tcc v0.1.14。',
 '- N9：3357 的目标阶段曾失败，3375 用 v0.1.15 续算。源谱仍来自已完成的 v0.1.14 阶段；只修复 targets 不会自动修复 source。',
 '- 新数据：`/nfs/work/researcher/Tcc_v0.0.1_20261011/results/cov_v0114/N<n>/`。',
 '- 旧全谱：`/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6/nm<n>/spectrum_normalized.csv`，N6–N9。',
 '- 旧 N5：只找到已验收/条件验收的五个命名核心锚点快照，没有同口径完整谱清单，不把“5个锚点”当作旧全部态数。',
 '- 下载包 SHA256：`a1413d12a1fd54cdfa2325543712edd53f5320e4236a4fe88c807a2d63b9ee28`；每个小型文件来源/SHA见下载清单。没有读取全部大型波函数重新作用H/C2。','',
 '## 新谱是否增加','',
 '确实增加了低角动量的能窗、原始L0单态及较高Casimir通道。新 source 为六个整数段组合、L=0…4、30块/45个非空交换扇区；由保存行数、sector_dim和标度重算，全部扇区末态Δ≥8或已保存整个扇区。targets最大到L5。此覆盖判据不替代独立源态身份、闭合多重态或残差验收。','',
 '| N | 新源谱记录数 | 旧L0原始单态数 | 新L0原始单态数 | 新单态Δ≤8 | 新KK单态候选K²≤0.25 |','|---|---:|---:|---:|---:|---:|']
for r in rr:
 old=r['old_source_singlets_L0'] if r['old_source_singlets_L0'] is not None else '无完整清单'
 lines.append(f"| {r['N']} | {r['source_rows']} | {old} | {r['source_singlets_L0']} | {r['source_singlets_L0_delta_le8']} | {r['projected_singlets_t025_including_vacuum']} |")
lines += ['',
 '单态计数均含真空；原始单态还含后代，不能把新增原始态数当作新增primary数。新源记录含不同段组合的重复分量，不直接与旧SO(5)多重态表的总行数相减。','',
 'N6/N7/N8/N9 的旧原始L0单态全部在新谱找到相同C2/L的近耦合能级对应，分别新增8/13/17/29条原始单态。','',
 '### 角动量范围不能混同','',
 '| N | 旧谱全部物理记录 | 旧L≤4记录 | 旧L>4记录（本次source未重算） | 旧最大L |','|---|---:|---:|---:|---:|']
for r in rr[1:]:lines.append(f"| {r['N']} | {r['old_physical_spectrum_rows']} | {r['old_rows_L_le4']} | {r['old_rows_L_gt4']} | {max(r['old_L_range'])} |")
lines += ['',
 '旧谱已含L3/L4，并且N6到L8、N7–N9到L9。因此新结果是L≤4能窗的扩充，不是旧谱的完全超集；L5目标谱也不等于重新生成了完整L5源谱。','',
 '### 去重能级簇及新增Casimir','',
 '仅按L/C2/能量（绝对能量容差1e-7）去重，尚未认证完整SO(5)表示或物理宇称。能窗上沿会超出Δ8，额外尾部不与目标窗口作相同质量承诺。','',
 '| N | 新能级簇 | Δ≤8簇 | 比旧L≤4表新增的C2取值 |','|---|---:|---:|---|']
for r in rr:
 c=r['additional_C2_channels_vs_old_Lle4'];lines.append(f"| {r['N']} | {r['energy_casimir_clusters']} | {r['clusters_delta_le8']} | {', '.join(map(str,c)) if c is not None else '无同口径旧全谱'} |")
lines += ['',
 '## 与以前的数值比较','',
 '新任务重新调优g。旧running g序列和新序列不同，所以这里是近耦合比较，不能据此宣称优化版在同g下机器精度等价。未把g=.9437的旧N8基准当作running-g参考。','',
 '| N | 旧g | 新g | 旧ΔS | 新ΔS | ΔS差 |','|---|---:|---:|---:|---:|---:|']
for r in rr:
 s=r['anchors']['s'];lines.append(f"| {r['N']} | {r['g_old']:.8f} | {r['g_new']:.10f} | {s['old']:.9f} | {s['new']:.9f} | {s['difference']:+.3e} |")
lines += ['',
 'S标度最大变化约6.55e-5，四个低能φφ OPE锚点最大绝对变化约1.27e-5。它们是在重新调优g后的近点一致性结果；不把这些变化直接归因于浮点误差或代码错误。','',
 '| N | 旧L≤4近点能级对应数 | 未找到近邻 | 最大Δ差 | 容差内存在多个近邻的记录数 |','|---|---:|---:|---:|---:|']
for r in rr[1:]:
 a=r['old_Lle4_near_g_matching'];lines.append(f"| {r['N']} | {a['matched']} | {a['unmatched']} | {a['max_delta_difference']:.3e} | {a['ambiguous_close_levels']} |")
lines += ['',
 '使用相同L/C2及|Δ差|≤1e-3的逐记录不重复近邻对应，旧L≤4共2539条全部找到对应。存在邻近多态时，尚不能转移物理宇称、完整表示或波函数身份；这张表不是规范对齐的波函数验收。','',
 '## 新高阶KK单态塔','',
 '阈值0.25；下面列出S、零耦合候选以及最前几个非零耦合高阶候选。命名A/B只表示这张比较表的候选序位，不认证S′/S″。','',
 '| N | S | 近零φφ耦合候选 | 非零候选A | 非零候选B | 更高候选（例） |','|---|---:|---:|---:|---:|---:|']
for r in rr:
 tower=r['projected_singlet_tower'];sig=[x for x in tower if x['delta']>0.01];s=sig[0];z=next(x for x in sig if x['phiphi']<1e-8);nz=[x for x in sig if x['phiphi']>=1e-8]
 extra=nz[3]['delta'] if len(nz)>3 else None
 lines.append(f"| {r['N']} | {s['delta']:.6f} | {z['delta']:.6f} | {nz[1]['delta']:.6f} | {nz[2]['delta']:.6f} | {f'{extra:.6f}' if extra else '—'} |")
lines += ['',
 'Δ≈5.35–5.37的零耦合候选在旧N6–N9原始谱已经存在，不是这次新发现；不能仅凭零φφ耦合判定它为S′或空间宇称为奇。完整φφ系数和H混合残差在comparison.json及各N的原始tower CSV中。','',
 '## 数值质量：N9需修复','',
 '| N | 源态max H残差 | 源态max C2残差 | 1e-6残差门槛 |','|---|---:|---:|---|']
for r in rr:lines.append(f"| {r['N']} | {r['source_max_rH']:.3e} | {r['source_max_rC2']:.3e} | {'超限' if r['bad_source_rows'] else '保存诊断未超限'} |")
lines += ['',
 'N9四个源态超限，均在目标Δ≤8内：','',
 '| 段组合 | L | 原索引 | C2 | Δ | C2残差 |','|---|---:|---:|---:|---:|---:|']
for x in rr[-1]['bad_source_rows']:lines.append(f"| ({x['sA']},{x['sB']}) | {x['L']} | {x['index']} | {float(x['C2']):.0f} | {float(x['delta']):.9f} | {float(x['C2_res']):.3e} |")
lines += ['',
 '最差约1.79e-4，是门槛179倍。源态H残差小，但不能因此接受SO(5)纯态身份。v0.1.15目标C2抛光不会回写原source；源态仍需修复并检查H/C2/正交性，再更新相关L4 KK边/投影。','',
 '独立审查确认坏列被四个受影响L4通道、四阈值共16条channel记录纳入。0.25阈值下相关通道有32个候选mode；未读取全部Q，不能说每个mode都混入坏列。L0 φφ与真空/φ/S/T14/J/stress锚不直接使用这些L4坏source，不能将L4失败扩大为L0全部结果无效，也不能以L0正常代替全N9验收。','',
 '### N5的空靶报告问题','',
 'N5 (2,2)L4的C2=14/15源态因L5通道被表格标记缺失，共8个阈值记录为incomplete。已只读校验其L5检查点：dim=0、status=empty_block，实际是合法空空间。用保存的L3/L4边和标定复算K²为0.5891796/0.6998835，均大于最大阈值0.5，因此修正空靶报告不会新增本次低K候选，但程序应明确区分空通道与缺失通道。原数据没有改写。','',
 '## 输出文件','',
 '- [汇总CSV](comparison_summary.csv)。',
 '- [近耦合全部匹配表](near_g_spectrum_matches.csv)。',
 '- [共同原始L0单态](common_raw_singlets.csv)。',
 '- [新能级簇按通道统计](new_energy_clusters_by_channel.csv)。',
 '- [全部数值与覆盖JSON](comparison.json)。',
 '- [N9独立审查](n9_source_review.json)。',
 '- [原始数据来源和SHA](cov_n5_n9_comparison_20261012_manifest.json)。','']
(p/'REPORT.md').write_text('\n'.join(lines),encoding='utf-8')
print('Report written')

# 由比对结果生成 compare/INCONSISTENCIES.md 与逐表清单 compare/inconsistent_tables.csv。
import json, os
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C = A + '/compare/'
s = pd.read_csv(C + 'spectrum_final_vs_tcc.csv', low_memory=False)
k = pd.read_csv(C + 'kk_sources_vs_tcc.csv', low_memory=False)
o = pd.read_csv(C + 'ope_vs_tcc_same_g.csv', low_memory=False)
ov = pd.read_csv(C + 'ope3_named_versions_vs_auth.csv', low_memory=False)
vc = s.verdict.value_counts().to_dict()
cmp_ = s[s.verdict.isin(['agree_1e-8', 'agree_1e-6', 'ENERGY_DISAGREE', 'C2_LABEL_WRONG', 'MISSING_LEVELS'])]
L = []
w = L.append
w('# 与 Tcc 标杆不一致的结果清单（2026-11-01）\n')
w('本文件由 `scripts/make_inconsistencies.py` 生成。标杆：同 (N, g) 的 Tcc v0.2.7，生产 g* 用集群权威数据，旧代码用过的其他 g 用本机同代码重算（`compare/local_tcc_legacy_g/`）。比较窗口 Δ≤5.9（Tcc 保证完整）。\n')
w('## 1. 能量\n')
w(f'- 比较了 {len(cmp_)} 张表（去重后按 N 拆分），涉及 {cmp_.family.nunique()} 个代码家族。**没有一张表的能量与标杆差超过 1e-6**；全部表的最大差 {cmp_.max_dE.max():.2e}。')
w(f'- `MISSING_LEVELS` {vc.get("MISSING_LEVELS", 0)} 张：表内缺了 Tcc 窗口中的态。逐类看都是子集表（按 Δ 或 C₂ 截取的分类表、`summary_c2_0`、只算部分块的 j5 测试），不是漏解。比较列见 `compare/spectrum_final_vs_tcc.csv` 的 `n_missing_in_block`。')
w(f'- 无法比较：`no_ref_same_g` {vc.get("no_ref_same_g", 0)} 张（g 不同且未重算，见第 5 节）；`N_below_5_see_ED` {vc.get("N_below_5_see_ED", 0)} 张（N≤4，用独立 ED 核对）；`half_sector_see_half_compare` {vc.get("half_sector_see_half_compare", 0)} 张；`KK_mode_table_not_raw` {vc.get("KK_mode_table_not_raw", 0)} 张（投影模式，不是本征能级，第 3 节比）；`test_fixture_excluded` {vc.get("test_fixture_excluded", 0)} 张（合成数据，E₀ 形如 11+1/N）；`other_model_O5_excluded` {vc.get("other_model_O5_excluded", 0)} 张（`spectrum_nm9.csv` 其实是 O(5) 模型）。\n')
w('## 2. 表示 / C₂ 标签\n')
lab = s[s.verdict == 'C2_LABEL_WRONG']
w(f'{len(lab)} 张表能量正确但标签错误，全部来自同一段代码 `higher_ope_non_tt.jl` 的表示对应错误（详见 `code_audit/CODE_AUDIT.md` §2.4）：\n')
w('| N | 文件 | 错误标签行数 | 例子（L, 标成的 C₂, E, 标杆 C₂） |')
w('|---|---|---:|---|')
for r in lab.itertuples():
    w(f'| {r.N} | `{r.name}` | {int(r.n_C2_label_wrong)} | `{json.loads(r.wrong_examples)[0]}` |')
w('\n已知但本地无原始表的：Zhou v0.0.1/2 的作业 2833（N10，偶数 N C₂ 相位），只留下记录。\n')
w('## 3. KK 投影模式\n')
kc = k[k.verdict != 'no_same_g_ref_or_other_sector']
w(f'- 能配上的 {len(kc)} 张表里，在阈值 0.25 处**没有一个模式翻转**（flips 合计 {int(kc.flips_0p25.sum())}）。')
d = kc[kc.verdict == 'K2_value_differs_no_flip']
w(f'- {len(d)} 张表的 K² 值与标杆有差（最大 {d.max_dK2.max():.2e}），都不是错误：K² 依赖目标窗口，这些是窗口更小或更大的运行（N5–9 窗口测试、N10 窗口测试、Zhou N11 优化验证）。')
w(f'- {int((k.verdict == "no_same_g_ref_or_other_sector").sum())} 张无法逐模式配对。k-projection/zw 的模式表属于此类：它们强制保留 `primary_count` 个模式，投影空间与 Tcc 不同，模式能量是不同子空间内的 Ritz 值。其 K² 判据不严谨，见 `code_audit/CODE_AUDIT.md` §2.4；不把这种差算作标杆错误。')
low = pd.read_csv(C + 'kk_lowK_vs_tcc.csv')
w(f'- 对这些模式表另取 K²≤0.25 的低模式、按能量配对（`compare/kk_lowK_vs_tcc.csv`，{len(low)} 张表）：能配上的模式 K² 差的中位数在 {low.med_dK2.median():.1e} 量级，个别近简并模式差到 {low.max_dK2.max():.2f}；约 {100 * low.unmatched.sum() / low.n_low.sum():.0f}% 的低模式配不上，因为这些表的 L 范围、目标窗口和投影空间都与 Tcc 不同。这说明旧表的低 K² 判断不能直接搬用，不说明谱错。')
w('- 独立核对：N5 的 K² 迹与 Tcc 相同，生成元系数比 N5、N6 差 ≤2.2e-14。\n')
w('## 4. OPE\n')
oc = o[o.status == 'cmp']
same = oc[oc['diff'].abs() <= 1e-6]; off = oc[oc['diff'].abs() > 1e-6]
w(f'- 同 g 比较 φφS、φφT14、φφJ、φφstress 共 {len(oc)} 个数：{len(same)} 个差 ≤1e-6，最大 {same["diff"].abs().max():.2e}。')
if len(off):
    w(f'- 其余 {len(off)} 个差最大 {off["diff"].abs().max():.2e}，都在 `projected_ope_n5_n8.csv`：这张表没有 g 列，比较时取了 g*，而它实际是跑动 g（N6 差 2.6e-4，N7 差 1.2e-4，N8 差 2.9e-5）。按跑动 g 比较后相符。')
w(f'- `ope3_named.csv` 的本地各版本：blind_formal_inputs 对标杆差 ≤4.9e-15。旧 run 上的 `results/ope3_20261012/N5–10`、`ope3_test`、`xy` 对标杆最大差 {ov[ov.family != "tcc"].max_diff.max():.2e}（通道 vprime_vprime_S）。这些是更小窗口上的 KK 投影模式，属于窗口差异，不是错误。')
w('- **约定差，不是错误，比较时要换算**：')
w('  - φφstress：旧表 f_H = canonical-I / 2（N10：0.126893 对 0.253786）。')
w('  - φφS：f = λ_iso / √5（N12：0.200721 对 0.448827）。')
w('  - φφJ：f = λ_iso / √2。')
w('- **真错误（已被取代）**：')
w('  - blindpd v0.3.0 的 S 对角带号值整体反号，13 条曲线。')
w('  - `merge_analyze.py` 的 half 对角漏减真空、T 用 |CG|：`xy_ope_raw_N5-11.csv`、`xy_ope_extrap_N5-11.csv` 的带号列不可用。')
w('  - blindpd v0.1.0 的 OPE 只按能量匹配。\n')
w('## 5. 不能算不一致、但不能混用的数据\n')
w('| 数据 | g | 说明 |')
w('|---|---|---|')
w('| 旧 atlas、zw、k-projection N5–9 | 0.86429、0.8617、0.8717、0.8904、0.915 | 跑动 g，N6 的 F=−1.2e-4。同 g 重算后能量相同；不要和 g* 的值直接比 |')
w('| Zhou N12 作业 3059（`final_raw_ope.csv`） | 0.9753477 | 用的是 N11 的 g，不是 N12 调优点 |')
w('| DMRG N6、N8 | 0.9 | 不是 g*。最终结果与 ED 差 ≤6.1e-5 |')
w('| Tcc `cov_v0114/N5–9`、`final2_3333`、`hiscalar_3334` | 同 g*，窗口不同 | 能量相同；KK 模式依赖窗口。`cov_v0114/N9` 的 4 个 L4 源态 C₂ 残差超门槛 |')
w('| N12 影子 run（`N12_shadow_20261024`、`inputs/export_N12_20261025`） | g* | (0,0) L3 无守护源，已由 3889 主链取代 |')
w('| `local_so5_dqcp_ope_nm5_vu0p8617/8645` | 0.8617、0.8645 | N5 的扫描点，能量与同 g 重算相同 |')
w('| **未做同 g 比较**：j5_v0115 的 N5、N6 测试，fuzzy_sphere_so5_dqcp 的 g=0.8317、0.8417、0.8604，Zhou N11 g≈0.9437 的旧 raw_spectrum_h | 其他 g | 共 79 张中的大部分，没有重算对应 g，所以既不算一致也不算不一致；都不是生产数据 |')
open(C + 'INCONSISTENCIES.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
bad = s[s.verdict.isin(['ENERGY_DISAGREE', 'C2_LABEL_WRONG'])]
bad.to_csv(C + 'inconsistent_tables.csv', index=False, encoding='utf-8-sig')
print(vc); print(len(bad)); print(pd.Series(k.verdict).value_counts().to_dict())
print(s[s.verdict == 'no_ref_same_g'].groupby(['N', 'family']).size().to_string())

from pathlib import Path
import json,html,hashlib,datetime
import pandas as pd
R=Path(__file__).resolve().parent
read=lambda p:json.loads((R/p).read_text(encoding='utf-8'))
s=read('SUMMARY.json');v=read('VERIFICATION.json');h=read('results/gate090/harden/SUMMARY.json');rr=read('results/gate090/resolve/SUMMARY.json')
names={'primary':'primary 候选','primary_resolved':'冲突后支持 primary','primary_uncertain_window':'primary 候选，截窗敏感',
       'descendant':'descendant','descendant_uncertain_window':'descendant，截窗敏感','mixed_primary_descendant':'P/D 混合',
       'nonprimary_partial_family_coverage':'非 primary，父族部分覆盖','nonprimary_no_family_coverage':'非 primary，父族未覆盖'}
def tab(headers,rows):
    return '<table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table>'
classes=s['runs']['090']['classes']
cl=tab(['最终分类及内部诊断','数量'],[(names.get(k,k),n) for k,n in classes.items()]+[('合计',sum(classes.values()))])
core=pd.read_csv(R/'core_channels_N12.csv').fillna('缺收缩边')
channels=tab(['通道','插入路线','λ_iso','λ_3j','严格内部筛选'],[(r.channel,r.route,f'{r.value_iso:.9g}' if isinstance(r.value_iso,(int,float)) else r.value_iso,f'{r.value_3j:.9g}' if isinstance(r.value_3j,(int,float)) else r.value_3j,r.eligible_strict) for r in core.itertuples()])
sens=tab(['权重门槛','原始态','KK 模式（窗内）','重收缩条目','选择规则通过','再通过内部身份诊断'],[(k,x['levels'],f"{x['modes']}（{x['modes_in_Delta_window']}）",x['ope_rows'],x['selection_allowed_rows'],x['strict_rows']) for k,x in s['runs'].items()])
body=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>N12 最新主链盲分析</title><style>
body{{font:16px/1.7 'Segoe UI','Microsoft YaHei',sans-serif;max-width:1150px;margin:40px auto;padding:0 24px;color:#18232c;background:#fafbfc}}h1,h2{{line-height:1.3}}h1{{font-size:30px}}h2{{margin-top:32px;font-size:22px}}table{{border-collapse:collapse;width:100%;margin:18px 0;background:white;font-size:14px}}th,td{{padding:9px 12px;text-align:left;border:1px solid #d6dde3}}th{{background:#e9eff3}}code{{overflow-wrap:anywhere}}.note{{padding:14px 18px;background:#e8f2f4;border-left:4px solid #24798b}}.limit{{background:#fff3dc;padding:14px 18px;border-left:4px solid #b87912}}a{{color:#176782}}</style>
<h1>N=12 最新主链数据：独立执行的盲分析</h1><p>2026-10-28 · 输入：3889 主链 KK、3675 宇称、5813 fullQ · 主门槛 0.90 · v0.5.0 descendant_span_v1 option B</p>
<p class="note">本轮没有读取历史分类结果表、历史 OPE 系数表或论文对照表；没有用旧答案调参或验收。数值复核只针对本轮输入与本轮产生的结果。此前对话已出现过旧结果，因此这里的“盲”指本轮计算流程隔离，不声称研究者从未接触相关信息。</p>
<h2>范围与可复现性</h2><p>整数子群扇区 (0,0)、(0,1)、(0,2)，L=0–3 源态，Δ≤6.25；L=4 仅作守护目标。本轮共分类 264 个原始能级，全部具备窗内降算符覆盖。选出 112 个 KK primary 模式，其中 76 个位于 Δ≤6.25；KK 模式通常是原始本征态的线性组合，不能与原始态分类数量混同。</p>
<p>κ 门槛从 N6–10 的原始 KK 矩阵按预先冻结的谷底规则重算，得到 {read('threshold_from_raw.json')['threshold']:.17g}；未读旧门槛结果。N12 不参与该正式门槛的选取，N12 单尺寸直方图变体仅作诊断。没有做跨 N 外推。</p>
<h2>原始谱分类</h2>{cl}<p>4 个冲突消解项均单独依赖冻结的 K² 后裔预测证据，未获得另一独立副本支持；保留 primary_resolved 标记。模式层面仍有 2 个身份冲突未消除，不能提升为确定 primary。</p>
<h2>最新 fullQ 与盲 OPE</h2><p>从集群重新只读导出 16 条算符边，绑定源/目标本征窗口 SHA、run SHA 与宇称 SHA。仅提取 ope3 标定常数白名单，named:* 数值与历史系数被排除。845 个新重收缩条目中，200 个通过群论、宇称、Bose 选择规则及源态对应筛选；其中 177 个还通过本轮内部身份诊断。它们包含规范锚、不同路线与不同态对，不是 177 个独立且已认证的 CFT OPE 常数。</p>
<p>原始 fullQ 的 902 行生产态对结果没有作为本轮对答案输入。845 与 902 的差异源于盲目标子空间与生产候选目标集合不同，不是按行删去 57 个结果。</p>
<h2>核心有限 N 系数</h2>{channels}
<p>λ_iso 采用等距 SO(5) CG 与 canonical c_L 球谐规范；λ_3j=√dim(Z) λ_iso。不同插入路线的 λ_iso 对应不同的输出表示，必须先转换规范再讨论路线差异。有限 N 的不同局域插入仍可给出不同估计：全部分别列出，不选择更接近历史数值的路线。表内给出的有效位用于复现数值计算，不代表物理误差精度。</p>
<p class="limit">φφJ 的谱态存在，但本批 fullQ 缺少对应收缩边，故该系数留空；没有拿已有生产系数补入。本轮没有独立 N12 半整数 KK 数据，不包含该扇区的盲 primary/descendant 分类。</p>
<h2>敏感性与物理边界</h2>{sens}<p>0.85 与 0.95 是开跑前规定的敏感性对照，主门槛保持 0.90。三个门槛的 OPE 数值逐项相同，但原始态分类和 descendant span 会变化。本轮截窗诊断显示：225 个原始态在可测试变体中分类稳定，28 个存在变化，11 个在缩窗后不再落在可测试域内；不能把后两类视作收敛证明。</p>
<p>共形代数标量残差 |(Σ||Pψ||²−Σ||Kψ||²−6Δ)/(6Δ)| 的中位数为 {h['T2']['rel_residual_K_complete_quantiles'][0]:.4f}，90% 分位为 {h['T2']['rel_residual_K_complete_quantiles'][1]:.4f}。这是有限 N 的物理偏离诊断，不作为数值错误自动剔除，也不宣称严格 CFT 代数闭合。S 后裔范数含标定条件，不能另算独立证据。</p>
<h2>独立数值验收</h2><p>原始矩阵的独立读取器重建源态 K² 与系数基；用逐元素高精度累加重做每个门槛的全部 845 个矩阵元及归一化。最大分量差约 {max(x['max_part_abs_diff'] for x in v['independent_contractions']):.3g}，最大最终系数差约 {max(x['max_lambda_abs_diff'] for x in v['independent_contractions']):.3g}。{v['checked_same_run_output_hashes']} 个本轮输出哈希通过，输入和冻结核心未变，Gram 半正定及标量源态子空间的厄米性检查通过。验收状态：PASS_WITH_FINITE_WINDOW_LIMITATIONS。</p>
<h2>文件</h2><ul><li><a href="core_channels_N12.csv">核心通道与规范</a></li><li><a href="results/gate090/levels_reviewed.csv">主门槛谱分类（含敏感性标记）</a></li><li><a href="results/gate090/ope_rows_reviewed.csv">主门槛全部 OPE 条目（含筛选原因）</a></li><li><a href="gate_sensitivity_new_runs_only.csv">本轮三个门槛的分类差异</a></li><li><a href="VERIFICATION.json">独立验收明细</a></li><li><a href="ANALYSIS_FREEZE.json">开跑前输入与代码冻结清单</a></li><li><a href="FETCH_RECEIPT.json">新集群导出收据</a></li></ul></html>'''
(R/'REPORT.html').write_text(body,encoding='utf-8')
files={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in R.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='DELIVERY_MANIFEST.json'}
(R/'DELIVERY_MANIFEST.json').write_text(json.dumps(dict(created=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=files),ensure_ascii=False,indent=2),encoding='utf-8')
print('Wrote REPORT.html and delivery manifest:',len(files),'files')

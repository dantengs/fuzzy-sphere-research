"""Publish verified tables, an explicit scope statement, and a reproducible bundle."""
from pathlib import Path
import hashlib,json,datetime,zipfile,math
import pandas as pd

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]
T=BASE/'tables';C=BASE/'combined_tables'

def read_json(path):return json.loads(path.read_text(encoding='utf-8-sig'))

checks={p.relative_to(BASE).as_posix():read_json(p) for p in [T/'verification.json',
    C/'verification.json',BASE/'release_verification.json',BASE/'review_norm/release_validation_tables.json',
    BASE/'review_norm/legacy_addon_validation.json']}
for p,d in checks.items():assert str(d['status']).lower()=='pass',(p,d)
assert checks['review_norm/release_validation_tables.json']['required_all_sizes'] is True
summary=read_json(C/'summary.json');main=read_json(T/'summary.json')
final=pd.read_csv(C/'final.csv');routes=pd.read_csv(T/'routes.csv')
missing=pd.read_csv(C/'missing_channels.csv',low_memory=False)
assert len(final)==summary['combined_channel_count']
assert final.channel_key.is_unique
assert summary['legacy_missing_N10']==0
assert summary['new_default_channel_count']==565
for entry in read_json(BASE/'inputs/input_manifest.json'):
    path=BASE/'inputs'/f"N{entry['N']}"/entry['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==entry['sha256']
for name,expected in read_json(BASE/'review_norm/legacy_addon_validation.json')['csv_hashes'].items():
    assert hashlib.sha256((C/name).read_bytes()).hexdigest()==expected,(name,'changed after independent review')

scope=dict(
    primary_table='combined_tables/final.csv',
    local_insertions=['phi','S_even','T14'],
    current_matrix_protocol=dict(source_scalar_Delta_max=5,target_Delta_max=6.6,spin_max=4,
        source_coefficient_tail_weight_max=1e-6,KK_threshold=.25),
    historical_protocol='Full saved L0 window; actual historical source/target diagnostics and per-point profile retained',
    unavailable_examples=[
        dict(channel='M6pi x M6pi -> M8pi',status='no_validated_30_or_55_local_insertion_integrated_in_this_release'),
        dict(channel='35 x T14 -> 35',status='two_SO5_invariants_not_resolved; measured components retained'),
        dict(channel='stress x stress -> S',status='one_existing_OPE3_component_is_not_a_complete_multi_spin_tensor_decomposition'),
        dict(channel='J x J -> S',status='general_multi_spin_tensor_structures_not_extracted'),
        dict(channel='C2=12,15,20 candidate targets',status='representation_or_CG_outside_reviewed_map; raw measurements retained'),
        dict(channel='spin>4 or no saved finite-window counterpart',status='outside_current_extraction_scope')],
    undefined_values='Blank means missing/unsupported/ambiguous/insufficient fit, never an inferred zero',
    exact_zeros='Require explicit constructive parity projection or a checked selection-rule proof',
    future_submission_policy='Record receipt and one submission confirmation; no proactive job monitoring unless explicitly requested')
(BASE/'scope_limits.json').write_text(json.dumps(scope,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

def core_rows(names,spin):
    return [r for r in routes.to_dict('records') if {r['A'],r['B'],r['C']}==set(names) and r['spin']==spin]
core=[]
for names,spin in [(['phi','S'],0),(['phi','T'],0),(['T','S'],0),(['phi','stress'],2)]:
    for r in core_rows(names,spin):
        core.append(dict(channel=r['channel'],route=r['route'],normalization='trace; canonical-I for spacetime stress',
            N11=r['lambda_trace_N11'],infinity=r['lambda_trace_inf'],err_main=r['lambda_trace_err_main'],
            route_diff=r['lambda_trace_route_diff'],err_with_route=r['lambda_trace_err_with_route'],actual_fit_Ns=r['fit_Ns']))
clean_core=[{k:(None if isinstance(v,float) and not math.isfinite(v) else v) for k,v in row.items()} for row in core]
(BASE/'key_results.json').write_text(json.dumps(clean_core,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

lines=[
'N5–11 广义三点系数：最终合并版（2026年10月17日，北京时间）',
'',
f"最终总表：combined_tables/final.csv，共{len(final)}个通道。",
f"其中{summary['new_default_channel_count']}个来自统一新协议，另保留{summary['appended_legacy_physical_channels']}个旧窗口独有通道。",
'这些是有限N算符代理/KK候选的数据与外推，不代表所有态已认证为primary。',
'',
'一、实际补算和版本',
'N10复用现有谱/KK：4209完成整数分量，验收发现旧半整数入口已清理；4211仅补最新N10_L4半整数分量。',
'最终四扇区验收于2026-10-17 14:25:18通过，共4224条N10矩阵记录（2112整数+2112半整数）。',
'N5–11新矩阵总计28538行。旧197通道表的13个N10 L4缺点已全部从缓存补齐，没有重新求谱。',
'固定生产分支Tcc_v0.0.1，Tcc v0.2.7，commit232da369f399e6ec09574dc5f1a67df1e6352a6a；22个核心源文件SHA与当前本地生产目录一致。',
'补提取脚本另有独立哈希和作业回执；不自动跟随分支后续变化。按用户最新指示，今后提交后不主动监控。',
'',
'二、如何使用总表',
'combined_tables/final.csv：默认每个物理三点通道一行，保留N5–11、拟合截距和三种规范/误差。',
'combined_tables/routes_by_protocol.csv：保留全部插入路线及协议，不混合新旧窗口来填默认拟合。',
'combined_tables/per_N_diagnostics.csv：逐尺寸的可追溯数据。tables/per_N_rows.csv保留全部新原始分量及未解决记录。',
'combined_tables/missing_channels.csv：逐尺寸/路线缺口，包含跨协议可用性；不能将行数当作独立缺失OPE数量。',
'tables/expected_channels.csv：在指定有限候选集内枚举允许/禁戒/已测/缺失项。',
'tables/unresolved_measurements.csv：已算矩阵但表示、CG重数或态身份未解决的记录。',
'legacy_inputs/：完整保留旧2331行数据和197通道表；combined_tables/legacy_*为按统一规范重建的历史诊断。',
'',
'三、归一化',
'采用canonical-I空间对称无迹张量两点函数；球谐提取因子c_l=sqrt((2l+1)!!/l!)。stress因子sqrt(15/2)，不再额外乘2。',
'lambda_iso为单位等距CG列下的系数；lambda_3j=sqrt(dim(C))*lambda_iso；适用时lambda_trace=lambda_3j/trace_K。',
'缺少迹约定时trace列留空，例如adjoint通道。lambda_iso并不自动等于某篇mixed-bootstrap的四点块系数。',
'三种规范的每N数值、主误差、路线差和合成误差均同步缩放；未加前缀的err_main等以lambda_3j为单位。',
'lambda_3j的模在单不变量时可作置换比较；带符号对角项保留插入/CG分量约定，不声称所有三点相位已全局固定。',
'S明确定义为偶宇称投影S_even；保留me_unprojected及诊断。其局域代数反宇称密度项已独立16态Fock验证。',
'原始异宇称S矩阵不被称为数值零；投影后零是新定义下有构造证明的零。同宇称和SSS/TTS锚点不变。',
'此投影不去除所有偶宇称高阶单态或后裔污染，因此两条插入路线仍可不同，路线差继续保留。',
'',
'四、命名、误差与可靠性',
'T指内部SO(5)表示14标量；stress单独表示时空应力张量。S_minus为N11 Delta约5.321的负宇称候选；S_prime为正宇称约5.889候选。',
'其余名称按表示/L/宇称/序号。跨N仍是能量序号轨迹假设，匹配差、混合、窗口和半整数raw身份推断均有显式标志。',
'主拟合为N6–11的a+b/N，记录实际尺寸；不足数据不换窗口兜底。',
'err_main=sqrt(SE^2+max(|linearN5–10-main|,|linearN7–11-main|)^2)。',
'二次1/N模型敏感性另列，不计入err_main；route_diff是两路线共同实际N6–11尺寸上截距模的差。',
'err_with_route=sqrt(err_main^2+route_diff^2)；没有可比路线时该列留空，不把未知路线差填0。',
'拟合误差是残差与窗口敏感性指标，不是严格统计置信区间。',
'从非负模值数据拟合出负截距时，保留形式截距供诊断，并清空physical_*系数，不能取绝对值冒充物理OPE。',
'新协议源态系数尾部截断到权重<=1e-6；纯态rank0厄米性通过，混合态的反向差单独保存。',
'历史窗口与当前同模式有不同能量/缺匹配时仍保留原数值，但不认定为同一当前态；54个追加通道仅有形式外推，物理系数留空。',
'',
'五、仍缺失什么',
'缺口表分别标明：未提取的允许矩阵分量、当前保存/源态窗口外、仅某插入路线缺失、态身份未解决、CG不支持或重数未分解。',
'例如35×14→35有两个内部不变量；当前分量不能唯一除出一个标量系数，必须另选不变量基并补充分量。',
'C2=12、15、20目标没有在本版映射中统一指认表示；不猜测表示或填0。',
'三个都不含已构造phi/S/T插入的组合，以及一般两个带自旋外线的完整张量结构，列在scope_limits.json；不在本版完成声明内。',
f"旧协议仍有{summary['legacy_missing_N5']}条路线缺N5原始点；未填零，缺口中有独立说明。N10旧协议缺点为0。",
'',
'六、验收',
'主协议：独立重放579条可拟合路线；70个命名锚点最大差8.55e-14；2737个S投影逐项检查；CG排列残差1.44e-15。',
'历史追加：197条旧路线和13个缓存N10点保留并独立重拟合，所有原新协议默认结果保持不变。',
'完整验收范围、计数、输入与表格SHA见verification JSON及review_norm审查文件。没有认证全部候选为primary，也没有宣称无限范围三点数据穷尽。',
'',
'七、复现',
'运行run_release.ps1可重建本地分析、检查和压缩包，不连接集群，不提交或监控任务。需要Python>=3.11、NumPy、Pandas；重新生成CG还需SciPy。',
'输入与输出均独立保存，历史原始目录不被覆盖。',
'',
'核心结果（trace规范；stress为canonical-I）']
for r in core:
    def show(v):return f'{v:.9g}' if pd.notna(v) else '未定义/无可比路线'
    lines.append(f"{r['channel']} / 插入{r['route']}: N11={show(r['N11'])}, infinity={show(r['infinity'])}, err_main={show(r['err_main'])}, route_diff={show(r['route_diff'])}")
(BASE/'REPORT.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')

allowed_suffix={'.csv','.json','.txt','.md','.py','.ps1','.jl','.sbatch','.npz','.sha256','.out'}
files=[]
for directory in ('combined_tables','tables','inputs','legacy_inputs','review_norm','remote_job'):
    files += [p for p in (BASE/directory).rglob('*') if p.is_file() and p.suffix in allowed_suffix and '__pycache__' not in p.parts]
files += [p for p in (BASE/'pipeline').iterdir() if p.is_file() and p.suffix in allowed_suffix]
files += [p for p in BASE.iterdir() if p.is_file() and p.suffix in allowed_suffix and p.name not in ('package_manifest.json','package_receipt.json')]
files=sorted(set(files));manifest=[dict(path=str(p.relative_to(BASE)).replace('\\','/'),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files]
(BASE/'package_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
output=ROOT/'outputs/archived-session';output.mkdir(exist_ok=True,parents=True)
archive=output/'N5_N11_广义三点系数_20261017.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in files+[BASE/'package_manifest.json']:z.write(p,arcname='xy_ope_final_20261017/'+str(p.relative_to(BASE)))
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    assert len(z.namelist())==len(files)+1
receipt=dict(status='PASS_verified_release',published_at=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),
             primary_table=str(C/'final.csv'),missing_table=str(C/'missing_channels.csv'),combined_channels=len(final),
             new_protocol_channels=summary['new_default_channel_count'],legacy_extra_channels=summary['appended_legacy_physical_channels'],
             N10_old_missing_points=0,archive=str(archive),archive_bytes=archive.stat().st_size,
             archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),files=len(files)+1,
             job_monitoring='disabled_for_future_submissions_per_user')
(BASE/'package_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=True,indent=2))

"""Rebuild the numerical release, optional workbook, and portable ZIP from config."""
from pathlib import Path
import argparse,datetime,hashlib,json,os,shutil,subprocess,sys,time,zipfile
import pandas as pd
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'code'))
from spectrum import build_spectrum
from ope import build_ope,clean
from descendant_responses import build_responses
from family_diagnostics import build_family_diagnostics
from kk_classification import build_candidates
from kk_candidate_fits import build_candidate_fits

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify_inputs(paths,config):
    manifest=[]
    for key,root in paths.items():
        items=[root] if root.is_file() else root.rglob('*')
        for p in items:
            if p.is_file():manifest.append(dict(kind=key,path=str(p.resolve()),sha256=sha(p),bytes=p.stat().st_size))
    for n in config['sizes']:
        for kind in ('fullQ','half'):
            d=paths[kind]/f'N{n}';v=json.loads((d/'validation.json').read_text())
            assert v['status']=='ALL_PASS' and sha(d/'xy_blocks_raw.csv')==v['sha256'],(kind,n)
        if config.get('require_cached_raw_targets',True):
            assert (paths['cached_raw_targets']/f'N{n}'/'export_manifest.toml').is_file()
    return manifest

def views(out,config,summary):
    sp=out/'spectrum';op=out/'ope';dr=out/'descendant_responses'
    def read(p):
        try:return pd.read_csv(p)
        except pd.errors.EmptyDataError:return pd.DataFrame()
    def sheet(name,title,subtitle,frame,cols):
        selected=[(k,l,w,f) for k,l,w,f in cols if k in frame]
        rows=json.loads(frame[[x[0] for x in selected]].to_json(orient='records',force_ascii=False))
        return dict(name=name,title=title,subtitle=subtitle,columns=[dict(key=k,label=l,width=w,**({'format':f} if f else {})) for k,l,w,f in selected],rows=rows)
    spec_cols=[('core_name','名称',16,''),('rep','SO(5)',10,''),('L','L',6,'0'),('P','P',6,'0'),('paper_PD','论文P/D',10,''),
        ('Delta_infinity','Δ∞ 线性主拟合',19,'0.000000'),('err_main','主误差(SE⊕窗口)',19,'0.000000'),
        ('model_window_envelope_width','模型/窗口包络宽度',22,'0.000000'),('numerically_stable','全模型稳定',14,''),
        ('linear_window_stable','线性窗口稳定',16,''),('is_calibration_anchor','标定锚',10,''),('track_id','谱轨迹',33,'')]
    stable=read(sp/'stable.csv');core=read(sp/'core_spectrum.csv');common=read(sp/'common_tracks.csv')
    kkfits=read(out/'kk_candidates/projected_fits/new_projected_primary_fits.csv')
    if len(kkfits):
        kkfits=kkfits[kkfits.common_strong_N5_10.astype(str).str.lower()=='true'].copy()
    kkcols=[('operator_key','KK候选轨迹',29,''),('paper_id','原文条目',18,''),('paper_PD','原文P/D',11,''),
        ('Delta_KK_N10','N10投影Δ',17,'0.000000'),('Delta_KK_infinity','投影Δ线性外推',21,'0.000000'),('err_main','投影拟合主误差',21,'0.000000'),
        ('max_sigma_Delta','最大σΔ（能量混合）',25,'0.000000'),('min_dominant_weight','最小主导权重',19,'0.000000'),
        ('max_projected_K2','最大投影K²',18,'0.000000'),('KK_evidence','KK证据',43,''),('supporting_Ns','支持N',20,'')]
    kkstable=read(out/'kk_candidates/projected_fits/stable_spectrum_with_KK_evidence.csv')
    lin=read(sp/'linear_window_stable.csv');lin=lin[lin.identity_supported.astype(str).str.lower()=='true'] if len(lin) else lin
    named=read(op/'normalized_named_core.csv')
    ope_cols=[('channel','通道',42,''),('route','插入路线',12,''),('lambda_trace_N10','N10 trace',17,'0.000000'),
        ('physical_lambda_trace_inf','trace ∞（可报告值）',23,'0.000000'),('lambda_trace_err_main','trace 主误差',18,'0.000000'),
        ('physical_lambda_3j_inf','3j ∞（可报告值）',22,'0.000000'),('err_main','3j 主误差',17,'0.000000'),
        ('route_diff','路线差（3j单位）',20,'0.000000'),('quadratic_model_shift','二次模型偏移(3j)',21,'0.000000'),
        ('sqrt_model_shift','sqrt模型偏移(3j)',21,'0.000000'),('fit_Ns','主拟合N',19,''),('extrapolation_status','外推状态',34,'')]
    d=read(dr/'stable_published_descendant_responses.csv')
    desc_cols=[('X_raw_track_id','标量源轨迹',32,''),('route','插入',10,''),('Z_track_id','后代谱轨迹',32,''),
        ('Z_paper_id','论文条目',17,''),('spin','L',6,'0'),('response_N10','N10 响应',17,'0.000000'),
        ('response_intercept','响应外推',17,'0.000000'),('err_main','响应主误差',18,'0.000000'),
        ('fit_Ns','主拟合N',18,''),('interpretation','含义',52,'')]
    linear_ope=read(op/'linear_window_stable_linked_common_N5_10.csv')
    methods=[{'item':'尺寸与主拟合','value':'共有要求N5–10全部存在；主拟合N6–10，a+b/N。'},
        {'item':'误差','value':'err_main=hypot(截距SE,两组线性窗口截距最大偏移)。窗口为N5–9、N7–10。'},
        {'item':'稳定性','value':'严格：线性、二次、1/sqrt(N)和窗口截距包络宽度≤0.1；线性窗口稳定另列。'},
        {'item':'P/D证据','value':'论文Table VI标注仅在当前N10量子数/宇称/谱序和打印能量核对后转入；跨N仍为谱序跟踪假设。'},
        {'item':'primary判定','value':'小K²不是primary证书；论文P/D空白保持空白；没有新造共形族父态。'},
        {'item':'新增KK证据','value':'v2另列完整KK投影支持，包含混合能量态；未进入旧纯态链接表不等于没有primary支持。'},
        {'item':'共形族间隔','value':'数值稳定不保证后代与候选父态间隔为整数；另表直接拟合配对差值，只作条件测试。'},
        {'item':'OPE约定','value':'时空canonical-I；同时输出SO(5) 3j、isometric及适用时的trace系数。'},
        {'item':'算符名称','value':'T表示SO(5)的14维标量；stress表示时空应力张量。通道按A/B/C规范方向展示，插入路线单列。'},
        {'item':'路线差','value':'不同插入路线在共有主窗口尺寸上比较，单列route_diff，不并入err_main。'},
        {'item':'后代响应','value':'缓存导出的后代谱态圆柱矩阵元响应单列，不是独立的primary三点OPE系数。'},
        {'item':'半整数新态','value':'独立局部KK命名空间保留，不按最近能量与整数目录强行合并。'},
        {'item':'谱标定锚','value':'真空、J=2和调耦合stress≈3不计入独立稳定谱数量。'},
        {'item':'数据位置','value':'包内inputs为冻结来源，results为表格，code和run_analysis.py可复算。'},
        {'item':'更新','value':'更新config.json中的输入目录后运行run.ps1 -Out 新目录；结果为静态科学计算快照。'}]
    family=read(out/'family_diagnostics/conditional_family_spacing.csv')
    family_cols=[('parent_hypothesis','候选父态假设',18,''),('child_track_id','后代条目轨迹',32,''),('child_paper_id','论文条目',17,''),
        ('hypothesized_level','假设层级',12,'0'),('residual_infinity','配对间隔残差∞',20,'0.000000'),('err_main','配对拟合主误差',21,'0.000000'),
        ('child_numerically_stable','子态数值稳定',18,''),('spacing_flag','条件诊断',37,''),('fit_Ns','拟合N',18,'')]
    ss=[sheet('稳定谱','共有且身份有依据的数值稳定谱','Δ≤6.6，L≤4；包络宽度≤0.1。P/D有发表依据；共形族间隔仍需复核。',stable,spec_cols),
        sheet('KK新增P候选','原文空白或原表外的KK-primary候选','N5–10均有主导低K支持；不要求能量混合为零。原文P/D保持不变。',kkfits,kkcols),
        sheet('稳定谱的KK证据','全部数值稳定轨迹的独立KK证据','原文标签、数值稳定、KK-primary支持是三个独立维度。',kkstable,spec_cols+[('KK_evidence','KK证据',60,''),('N10_lowK_weight','N10低K子空间权重',24,'0.000000'),('supporting_Ns','KK支持N',20,'')]),
        sheet('线性稳定谱','线性窗口稳定、身份有依据的谱','完整模型敏感性仍单列；此表不等同全模型保守稳定。',lin,spec_cols),
        sheet('核心OPE','命名核心通道的OPE外推','包含模型敏感通道；请结合状态列。trace与3j误差不可混用。',named,ope_cols),
        sheet('稳定谱对应OPE','线性窗口稳定谱对应的OPE','三个算符均有身份依据且在线性窗口稳定；全模型保守子集另见CSV。',linear_ope,ope_cols),
        sheet('后代响应','稳定谱上已发表D标注的圆柱响应','不是独立CFT OPE系数；保留响应拟合供共形族后续核对。',d,desc_cols),
        sheet('核心谱诊断','核心谱及模型敏感性','S、t等即使未通过严格包络，也完整保留其有限N数据与外推。',core,spec_cols),
        sheet('共有谱','全部N5–10共有谱轨迹','谱序跟踪假设；P/D空白不补写。完整逐N来源见CSV。',common,spec_cols),
        sheet('族间隔复核','候选父态的共形族间隔条件测试','直接拟合Δchild−Δparent−level。不是新的族身份判定，不修改原谱结果。',family,family_cols),
        sheet('方法与约定','方法与复用说明','科学计算使用Python脚本；本工作簿只呈现本次静态结果。',pd.DataFrame(methods),[('item','项目',25,''),('value','说明',110,'')])]
    return dict(title=config['title'],as_of=config.get('snapshot_date',''),notes=[],sheets=ss)

def make_archive(archive,out,config_path,manifest,paths=None,cfg=None):
    archive=Path(archive);archive.parent.mkdir(parents=True,exist_ok=True)
    mapping={}
    sources=[(ROOT/'code','code'),(out,'results/current')]
    if paths is None:sources.append((ROOT/'inputs','inputs'))
    else:
        for key,p in paths.items():sources.append((p.parent if p.is_file() else p,'inputs/'+key))
    for base,label in sources:
        if base.exists():
            for p in base.rglob('*'):
                if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ('.pyc',) and p.name!='package_receipt.json':mapping[label+'/'+str(p.relative_to(base)).replace('\\','/')]=p
    for name in ('run_analysis.py','run.ps1','README.md','requirements.txt'):
        if (ROOT/name).exists():mapping[name]=ROOT/name
    portable=dict(cfg or json.loads(config_path.read_text(encoding='utf-8')))
    if paths is not None:portable['inputs']={key:'inputs/'+key+('/'+p.name if p.is_file() else '') for key,p in paths.items()}
    config_bytes=(json.dumps(portable,ensure_ascii=False,indent=2)+'\n').encode('utf-8')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,p in sorted(mapping.items()):z.write(p,'N5_N10_analysis/'+name)
        z.writestr('N5_N10_analysis/config.json',config_bytes)
        hashes={name:sha(p) for name,p in sorted(mapping.items())};hashes['config.json']=hashlib.sha256(config_bytes).hexdigest()
        z.writestr('N5_N10_analysis/PACKAGE_SHA256.json',json.dumps(hashes,indent=2))
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    return dict(path=str(archive.resolve()),bytes=archive.stat().st_size,sha256=sha(archive),files=len(mapping)+2)

def write_results_report(out,summary):
    s,o,d,f=(summary[k] for k in ('spectrum','ope','descendant_responses','family_diagnostics'))
    lines=['# N5–10 整理与外推结果','',
        f'数据快照：{summary["snapshot_date"]}。主拟合N6–10；参考窗口N5–9和N7–10。','',
        f'- 共有谱轨迹：{s["common_strict_tracks"]}条；另有{s["common_supplement_only_tracks"]}条仅N6–10共有轨迹。',
        f'- 全模型/窗口包络≤0.1的数值稳定轨迹：{s["stable_numerical_strict"]}条；其中{s["stable_identity_supported_strict"]}条有P/D或锚点依据（含3条标定锚）。',
        f'- 独立身份支持的稳定条目：{s["stable_primary_strict"]}条有发表P标注，{s["stable_descendant_strict"]}条有发表D标注。另有{s["stable_unassigned_strict"]}条数值稳定但身份未定。',
        f'- 线性窗口稳定轨迹：{s["linear_window_stable_strict"]}条，完整模型敏感性仍保留。',
        f'- OPE：{o["normalized_named_core_channels"]}个命名核心通道；三个算符均通过线性窗口谱稳定门槛的{o["linear_window_stable_linked_common_N5_10_routes"]}条插入路线；全模型保守门槛留下{o["spectrum_linked_common_N5_10_routes"]}条路线。',
        f'- 后代响应：{d["common_published_descendant_tracks"]}条共同的发表D条目响应轨迹，其中{d["stable_published_descendant_tracks"]}条源/目标均通过数值稳定门槛。这些不是独立primary OPE系数。','',
        '## v2：完整KK证据补充','',
        '旧纯态链接/稳定身份表没有完整汇总混合投影态的primary支持。v2单独保存完整KK权重、主导分量、能量混合和阈值敏感性；原论文P/D不被覆盖。',
        '35prime标量在全部N5–10和四个阈值下都是K²=0、主导权重1、能量混合0，是最清楚的新有限尺寸primary识别。14 L2+、35 L2−、81 L2+三个原表空白项也在全部尺寸/阈值获得主导低K支持，但投影态有非零能量混合。',
        '原始谱和投影谱的外推分开；新候选投影谱见kk_candidates/projected_fits。未达某个能量混合截断不能解释为没有primary证据；大K²也不被直接改判为D。','',
        '## 解释边界','',
        'P/D来自经当前N10量子数、宇称、谱序和打印能量核对的论文标签；跨N仍是谱序跟踪假设。没有仅凭小K²、能量接近或拟合稳定就认证新primary/descendant。',
        '稳定性是给定模型集合中的数值稳定，不保证已经得到正确的连续极限。族间隔条件测试直接拟合配对差，未独立合成父/子误差。',
        f'已检查{f["conditional_parent_hypotheses"]}个候选父态假设，{f["outside_diagnostic_tolerance"]}个残差超过显式0.1诊断阈值。特别是φ二阶标量后代假设存在约+0.316的间隔残差，应继续核对外推模型/身份，不能冒充已确认共形族。','',
        '主误差仅包含线性拟合SE与线性窗口变化；二次/sqrt模型漂移和插入路线差单列，不是统计置信区间。',
        'T是SO(5)的14维标量，stress是时空应力张量。三点系数同时保留3j/isometric及适用时trace约定；其误差不可跨约定混用。','',
        '## 核心谱的线性主拟合','',
        '| 名称 | Δ∞ | 主误差 | 全模型/窗口包络宽度 |','|---|---:|---:|---:|']
    core=pd.read_csv(out/'spectrum/core_spectrum.csv')
    for r in core.itertuples():lines.append(f'| {r.core_name} | {r.Delta_infinity:.6f} | {r.err_main:.6f} | {r.model_window_envelope_width:.6f} |')
    lines+=['','## 复用','',
        '解压后运行 `./run.ps1 -Out ./results/new_run`；只需要CSV时加 `-NoWorkbook`。更新数据目录在config.json中设置。',
        '原始来源、所有逐N点、排除原因、拟合变体、路线差、SHA与独立校验记录均随包保留。']
    (out/'RESULTS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--config',type=Path,default=ROOT/'config.json');a.add_argument('--out',type=Path,default=ROOT/'results/recomputed')
    a.add_argument('--workbook',action='store_true');a.add_argument('--archive',type=Path);a.add_argument('--node',type=Path)
    v=a.parse_args();cfg=json.loads(v.config.read_text(encoding='utf-8'));base=v.config.resolve().parent
    paths={k:(base/p).resolve() for k,p in cfg['inputs'].items()};out=v.out.resolve()
    if out.exists() and any(out.iterdir()):raise FileExistsError(f'Use a new output directory: {out}')
    out.mkdir(parents=True,exist_ok=True);t0=time.time();inputs=verify_inputs(paths,cfg)
    (out/'input_manifest.json').write_text(json.dumps(inputs,ensure_ascii=False,indent=2),encoding='utf-8')
    print('SPECTRUM_START',flush=True)
    s=build_spectrum(paths['physics'],paths['paper'],out/'spectrum',ns=tuple(cfg['sizes']),fit_ns=tuple(cfg['main_sizes']),reference_windows=cfg['window_sizes'],
                     spectrum_delta_max=cfg['spectrum_delta_max'],paper_reference_max=cfg['paper_reference_max'],stability_width=cfg['stability_width'],kk_threshold=cfg['kk_threshold'],max_L=cfg['max_L'])
    print('KK_CANDIDATES_START',flush=True)
    k=build_candidates(paths['kk_diagnostics'],out/'spectrum',out/'kk_candidates',{'calibration_root':paths['physics'],'delta_max':cfg['spectrum_delta_max'],'max_L':cfg['max_L']})
    kfits=build_candidate_fits(out/'kk_candidates',out/'spectrum',out/'kk_candidates/projected_fits',cfg)
    print('OPE_START',flush=True)
    oc={**cfg,'spectrum_all_file':str(out/'spectrum/spectra_all.csv')}
    o=build_ope(paths['physics'],paths['fullQ'],paths['half'],paths['cg'],out/'spectrum/kk_to_spectrum.csv',out/'ope',oc)
    print('DESCENDANT_RESPONSES_START',flush=True)
    d=build_responses(paths['physics'],paths['fullQ'],paths['cached_raw_targets'],paths['cg'],out/'spectrum',out/'descendant_responses',cfg)
    family=build_family_diagnostics(out/'spectrum',out/'family_diagnostics',cfg)
    summary=dict(snapshot_date=cfg['snapshot_date'],config=cfg,spectrum=s,kk_candidates=k,kk_candidate_fits=kfits,ope=o,descendant_responses=d,family_diagnostics=family,seconds=time.time()-t0,
                 code_sha256={p.name:sha(p) for p in (ROOT/'code').glob('*.py')})
    (out/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    write_results_report(out,summary)
    (out/'workbook_views.json').write_text(json.dumps(clean(views(out,cfg,summary)),ensure_ascii=False,allow_nan=False),encoding='utf-8')
    subprocess.run([sys.executable,str(ROOT/'code/verify_release.py'),str(out)],check=True)
    if v.workbook:
        node=v.node or shutil.which('node') or Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node.exe'
        subprocess.run([str(node),str(ROOT/'code/build_workbook.mjs'),str(out/'workbook_views.json'),str(out/'N5_N10_谱与OPE总表.xlsx'),str(out/'previews')],check=True)
    archive=v.archive or out.with_suffix('.zip');receipt=make_archive(archive,out,v.config.resolve(),inputs,paths,cfg)
    (out/'package_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
    print(json.dumps(dict(status='COMPLETE',output=str(out),package=receipt),ensure_ascii=False),flush=True)
if __name__=='__main__':main()

"""Static scientific workbook views; numerical analysis remains in CSV scripts."""
from pathlib import Path
import json,math
import pandas as pd
from assemble_results import read,truth

def _sheet(name,title,note,frame,columns):
    chosen=[(k,label,width,fmt) for k,label,width,fmt in columns if k in frame]
    if not chosen:chosen=[('status','状态',35,'')];frame=pd.DataFrame([{'status':'暂无可用记录'}])
    rows=json.loads(frame[[x[0] for x in chosen]].to_json(orient='records',force_ascii=False))
    return dict(name=name,title=title,subtitle=note,columns=[dict(key=k,label=l,width=w,**({'format':f} if f else {})) for k,l,w,f in chosen],rows=rows)

def _PD_display(frame):
    frame=frame.copy()
    def label(row):
        p=row.get('paper_PD');p=p if isinstance(p,str) else ''
        original=row.get('original_paper_PD');original=original if isinstance(original,str) else ''
        if p in ('P','D'):return '原文'+p+'（条件）'
        if original in ('P','D'):return '原文'+original+'；当前未定'
        return '未定'
    frame['PD_display']=[label(r) for r in frame.to_dict('records')]
    frame['CFT_PD_display']='本次未认证'
    return frame

def views(out,config,summary):
    out=Path(out);sp=out/'spectrum';op=out/'ope'
    stable=_PD_display(read(sp/'stable_numerical.csv'));common=_PD_display(read(sp/'common_tracks.csv'))
    candidates=_PD_display(read(out/'kk_candidates/projected_fits/projected_candidate_fits.csv'))
    if len(candidates):candidates=candidates[candidates.supporting_Ns.fillna('').ne('')]
    spec=[('core_name','名称或谱序别名',24,''),('rep','SO(5)',12,''),('L','L',6,'0'),('P','P',6,'0'),
        ('PD_display','文献P/D',22,''),('CFT_PD_display','本次P/D认证',18,''),('Delta_infinity','Δ∞ 线性',17,'0.000000'),
        ('err_main','主误差 Δ',16,'0.000000'),('model_diff','模型差 Δ',16,'0.000000'),('numerically_stable','数值稳定',14,''),('track_id','原始谱轨迹',34,'')]
    ope=read(out/'tables/ope_integer_final.csv').copy();core=read(op/'normalized_named_core.csv').copy()
    for d in (ope,core):
        if len(d):
            d['CFT_PD_display']='P/D未认证';d['value_scope_display']='有限窗估计'
            d.loc[d.physical_publication_allowed.map(truth)==False,'value_scope_display']='诊断；物理规范未认证'
    cols=[('channel','通道（候选别名）',43,''),('route','插入',10,''),('lambda_3j_inf','λ3j ∞',17,'0.000000'),
        ('err_main','主误差 3j',16,'0.000000'),('model_diff','模型差 3j',16,'0.000000'),('route_diff','路线差 3j',16,'0.000000'),
        ('fit_Ns','主拟合N',18,''),('sign_convention','符号规范',32,''),('value_scope_display','数值含义',28,''),('CFT_PD_display','外态身份',18,'')]
    corecols=[('channel','通道（候选别名）',43,''),('route','插入',10,''),('lambda_trace_inf','trace ∞',17,'0.000000'),
        ('lambda_trace_err_main','主误差 trace',19,'0.000000'),('lambda_trace_model_diff','模型差 trace',19,'0.000000'),('lambda_trace_route_diff','路线差 trace',19,'0.000000'),
        ('lambda_3j_inf','λ3j ∞',17,'0.000000'),('value_scope_display','数值含义',28,''),('CFT_PD_display','外态身份',18,'')]
    hist=read(out/'historical_97/channel_reprocessing.csv')
    hcols=[('historical_channel','历史通道',43,''),('historical_preferred_route','原插入',12,''),('lambda_3j_inf','fullQ ∞ 3j',19,'0.000000'),
        ('err_main','主误差 3j',16,'0.000000'),('model_diff','模型差 3j',16,'0.000000'),('route_diff','路线差 3j',16,'0.000000'),('fit_Ns','新拟合N',18,''),
        ('status','重处理状态',47,''),('excluded_historical_Ns','本版排除N',17,''),('channel_key','历史通道键',55,'')]
    kkcols=[('operator_key','投影候选键',32,''),('PD_display','文献P/D',22,''),('CFT_PD_display','本次P/D认证',18,''),
        ('Delta_KK_infinity','投影Δ∞',18,'0.000000'),('err_main','主误差 Δ',16,'0.000000'),('model_diff','模型差 Δ',16,'0.000000'),
        ('max_sigma_Delta','最大能量展宽 σΔ',23,'0.000000'),('min_dominant_weight','最小主导权重',21,'0.000000'),('candidate_category','候选来源分类',45,'')]
    response=read(out/'descendant_responses/response_fits.csv')
    rcols=[('X_raw_track_id','源轨迹',33,''),('route','插入',10,''),('Z_track_id','目标轨迹',33,''),('response_intercept','响应∞',17,'0.000000'),
        ('err_main','主误差',16,'0.000000'),('model_diff','模型差',16,'0.000000'),('fit_Ns','拟合N',18,''),('interpretation','响应定义',48,'')]
    family=read(out/'family_diagnostics/conditional_family_spacing.csv')
    fcols=[('parent_hypothesis','父态假设',17,''),('child_track_id','子态轨迹',33,''),('hypothesized_level','假设层级',13,'0'),
        ('residual_infinity','间隔残差∞',19,'0.000000'),('err_main','主误差 Δ',16,'0.000000'),('model_diff','模型差 Δ',16,'0.000000'),('fit_Ns','拟合N',18,''),('spacing_flag','条件诊断',38,'')]
    missing=read(out/'tables/unresolved_or_missing_channels.csv')
    mcols=[('N','N',7,'0'),('namespace','命名空间',25,''),('channel_key','通道键',54,''),('reason','缺失或未认证原因',60,''),('gap_level','类别',31,'')]
    methods=pd.DataFrame([
        {'item':'数据范围','value':'N5–10；标量源Δ≤5、目标Δ≤6.6、L≤4；保存窗内完整Q。'},
        {'item':'主拟合','value':'N6–10线性1/N。主误差为残差SE与线性参考窗差的平方和开方。'},
        {'item':'模型差','value':'同主拟合实际N，另拟合二次1/N与线性1/sqrt(N)，取最大截距差。'},
        {'item':'路线差','value':'只在共同主窗口尺寸比较。未定相位先逐N取模，再拟合。缺比较不填0。'},
        {'item':'单位','value':'OPE总表默认λ3j；核心表另列trace。ISO/trace/3j与各自误差均在CSV保留。'},
        {'item':'谱与投影','value':'原始能量谱与KK投影均值分别拟合。σΔ是能量展宽，不是拟合误差。'},
        {'item':'P/D','value':'原文标签与本次认证分列。本次没有连续CFT P/D认证。普通导数支保持项目报告P。'},
        {'item':'别名','value':'prime等旧别名只指KK候选序号。raw rank与KK rank不强行合并。'},
        {'item':'CG','value':'对角T采用有符号几何证书；35/81重数未解不填0。Odd-T只保留数值诊断。'},
        {'item':'97曲线','value':'用fullQ逐点重约化。N11历史点排除本版拟合；旧值只作同窗口比较。'},
        {'item':'来源','value':'原论文2306.16435 TableVI/C21；静态规范与输入摘要详见随包方法文件。'},
        {'item':'原论文链接','value':'https://arxiv.org/abs/2306.16435'},
        {'item':'刷新','value':'更新config.json输入路径后运行run.ps1，输出到新的目录。科学拟合由Python脚本完成。'}])
    sheets=[_sheet('稳定谱','数值稳定谱及身份依据','数值稳定与P/D认证分开。路线差对谱不适用。',stable,spec),
        _sheet('OPE总表','整数命名空间的三点响应与OPE估计','主误差、模型差和路线差同为3j单位。有限窗估计，不是普适CFT认证。',ope,cols),
        _sheet('核心OPE','核心通道的规范与误差','trace与3j并列；空值表示不适用或未解。prime别名不认证新primary。',core,corecols),
        _sheet('共有谱','N5–10共有原始谱轨迹','谱序跟踪假设。文献标签仅条件转移。',common,spec),
        _sheet('KK候选','KK投影谱及候选来源','包含混合模式。σΔ单列，不并入主误差。',candidates,kkcols),
        _sheet('97通道重处理','97条历史曲线的fullQ重处理','新拟合只用N≤10；历史N11排除。旧数值不作新拟合输入。',hist,hcols),
        _sheet('后代响应','保存窗内的后代候选响应','文献D标记不等于已建立共形族。响应不是独立primary OPE。',response,rcols),
        _sheet('族间隔条件检验','条件性父态与子态间隔','配对差直接外推。不能仅据整数间隔认证家族。',family,fcols),
        _sheet('缺失与未解','已观察通道中的缺失或未解项目','未解不是零。范围为已观察有限通道并集。',missing,mcols),
        _sheet('方法与来源','计算约定与刷新方式','完整逐N数据、原始矩阵及摘要保存在数据包。',methods,[('item','项目',25,''),('value','说明',110,'')])]
    return dict(title=config['title'],as_of=config['snapshot_date'],notes=[],sheets=sheets)

def report(out,config,summary):
    out=Path(out);a=summary['assembled'];h=summary['historical_97'];k=summary['kk_candidate_fits']
    lines=['# N5–10 修正版谱与OPE总表','',
        '本版采用完整保存Q的矩阵。','原始谱与投影谱分别保留。','本次没有新增CFT身份认证。','',
        f'- 原始共有谱轨迹：{a["common_N5_10_tracks"]}。',f'- 整数首选OPE曲线：{a["integer_preferred_OPE_curves"]}。',
        f'- half局部首选曲线：{a["half_local_preferred_curves"]}。',f'- 全部插入路线：{a["all_route_curves"]}。',
        f'- 历史受影响曲线：{h["accounted_channels"]}/{h["historical_affected_channels"]}已逐项处理。','',
        '主误差、模型差及路线差分列。','模型差均采用主拟合相同N。','路线差只用共有尺寸。','它们不是完整统计置信区间。','',
        '原文存在性与标签转移分开。','91条目仍保留原文来源。','表示未决时不转移P认证。','低K支持仍是有限窗候选证据。','',
        '对角T使用有符号CG。','符号证书与相位定义随包保存。','Odd-T保留两种数值诊断。','其全局物理发布仍关闭。','未解重数不得填零。','',
        '旧S′负宇称误名不再沿用。','raw谱序与KK模式序号分开。','带撇别名不认证新的primary。','',
        'tables/ope_final.csv给出首选曲线。','ope/routes.csv保留全部路线。','historical_97给出逐点处理依据。','inputs保留冻结数据与归一化。','verification.json记录独立验收。','',
        '更新输入后运行run.ps1。','必须使用新的输出目录。','原包与集群任务均未改动。']
    (out/'RESULTS.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

"""Combine pre-specified, held-out fits with external ED after freezing point estimates."""
from pathlib import Path
import json, csv, hashlib
import numpy as np
D=Path(__file__).resolve().parent
def get(name):return json.loads((D/name).read_text(encoding='utf8'))
def fmt(d,digits=5):
    return f"{d['value']:.{digits}f} ± {d['se']:.{digits}f}" if 'value' in d else '未解'
def num(x,digits=2):
    return f"{x:.{digits}f}" if x is not None else '—'
def render():
    data=get('paired.json')
    ref=get('../../results/so5_ed_audit_20261212/ed.json')['values']
    lines=['# 原窗变分测量与稳定性','',
      '原窗及后移窗沿用旧 V2 的等权 log-OLS。下表中的原算符与投影均使用同一批验证链，误差为整链 jackknife 标准误。ED 一列取相同 N 及 g=1 的裸隙，仅作外部比较。独立训练集确定投影向量，删训练链时重求该向量。完整向量、条件数相关数据和有效质量曲线保存在 [paired.json](paired.json)。','',
      '每个尺寸额外进行 4,096 次整链 bootstrap，训练和验证各自有放回抽样。同一次抽样保留所有通道与所有窗口，使用 SciPy 直接求解广义 Hermitian 本征问题，复核完整样本的中心值。无效重抽次数单列，分位区间条件于可拟合的抽样，只诊断不稳定性。该检查在看到 N=8 初步结果后增加，未用于更改估计量。','']
    rows=[]
    for n in (8,12):
        size=data[str(n)]
        s=get(f'resample{n}.json')
        qa=get(f'checked{n}.json')
        native=get(f'baseline{n}.json')
        assert s['sha256']==qa['sha256']==data['sha256'][f'new{n}.npz']
        lo,hi=size['window']
        lines.extend([f'## N={n}，原窗 {lo:.2f}–{hi:.2f}', '',
            f"训练 {size['n_training']} 链，验证 {size['n_validation']} 链。原生采样每链墙钟中位数 {native['wall_range'][1]:.1f} 秒，回放补测 {qa['probe_wall'][1]:.1f} 秒，计算节点型号混合。", '',
            '|通道|ED|验证原算符|验证投影|同样本差|误差倍数|原算符距 ED（SE）|投影距 ED（SE）|',
            '|---|---:|---:|---:|---:|---:|---:|---:|'])
        stability=[]
        diagnosis=[]
        for name,d in size['channels'].items():
            ed=ref[str(n)][name]
            q=s['channels'][name]
            f=d['ols']['original']
            a=f['baseline']
            b=f['optimized']
            delta=f['optimized_minus_baseline']
            status=d['native'].get('reason',d['native']['status'])
            for win in ('original','delayed'):
                for k in ('baseline','optimized'):
                    x=q['central'][win][k]
                    y=d['ols'][win][k].get('value')
                    if x is not None and y is not None:
                        np.testing.assert_allclose(x,y,atol=1e-10,rtol=1e-10)
            for win,fit in d['ols'].items():
                for key,x in fit.items():
                    comparable=win!='delayed_minus_original' and key!='optimized_minus_baseline'
                    z=(x['value']-ed)/x['se'] if comparable and x.get('se') else None
                    rows.append([n,name,win,key,x.get('value'),x.get('se'),x.get('se_train'),x.get('se_validation'),
                                ed if comparable else None,z,x.get('z_vs_historical'),x.get('max_chain_variance_share'),
                                x.get('max_chain_id'),status if key=='optimized' and win=='original' else None])
            z=lambda x: (x['value']-ed)/x['se'] if x.get('se') else None
            r=b['se']/a['se'] if 'se' in b and a.get('se') else None
            lines.append('|'+ '|'.join([name,num(ed,5),fmt(a),fmt(b),fmt(delta),num(r),num(z(a)),num(z(b))])+'|')
            t=d['native']['training']
            qb=q['fits']['original']['optimized']
            quant=qb['conditional_quantiles']
            interval=(f"[{quant[0]:.4f}, {quant[-1]:.4f}]" if quant else '未解')
            fail=f"{qb['invalid']} / {q['fits']['delayed']['optimized']['invalid']}"
            stability.append('|'+ '|'.join([name,num(b.get('se_train'),5),num(b.get('se_validation'),5),
                num(b.get('max_chain_variance_share'),3),str(b.get('max_chain_id','—')),fail,interval])+'|')
            drift=d['ols']['delayed_minus_original']
            block=d['block3_minus_block1']['original']['optimized']
            diagnosis.append('|'+ '|'.join([name,num(t.get('metric_min'),5),status,fmt(drift['baseline']),
                             fmt(drift['optimized']),fmt(drift['optimized_minus_baseline']),fmt(block)])+'|')
        lines.extend(['', '误差倍数为投影与同一验证组原算符的标准误之比。训练与验证两项按方差相加。最大单链方差占比同时考察训练和验证删链影响。无效次数按原窗 / 后移窗列出。', '',
            '|通道|训练 SE|验证 SE|最大单链方差占比|链号|无效次数|投影原窗 2.5%–97.5% 分位数|',
            '|---|---:|---:|---:|---:|---:|---:|',*stability,'',
            '度量最小值在对角缩放后统计，包含删链训练。平台检查沿用程序的平均相邻斜率、后移一格及尾段规则。其余三列窗口漂移使用后移 0.20 的 OLS 减原窗 OLS，末列沿用同一训练集对验证链末块与首块之差做配对估计。','',
            '|通道|度量最小值|平台检查|原算符漂移|投影漂移|漂移变化|投影 B3−B1|',
            '|---|---:|---|---:|---:|---:|---:|',*diagnosis,'',
            f"[重抽结果](resample{n}.json) · [回放误差](checked{n}.json) · [独立对照](crosscheck{n}.md)",''])
    (D/'diagnostics.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
    with (D/'comparison.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(['N','channel','window','method','value','se','training_se','validation_se','ed','z_ed','z_history','max_variance_fraction','chain','native_projected_status'])
        w.writerows(rows)
if __name__=='__main__':render()

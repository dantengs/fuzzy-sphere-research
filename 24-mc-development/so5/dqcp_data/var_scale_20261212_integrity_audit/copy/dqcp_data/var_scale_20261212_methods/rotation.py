"""Equal average of three overlapping estimates, recomputing all splits in joint deletions."""
import robust
from project import *
def rotate(data,n,key,start):
    # The j-th group is identical for all rotations. Each contains the
    # same number of IDs from each stratum, sorted exactly as in the archive.
    train,val=data
    full=np.empty((len(train)+len(val),train.shape[1]))
    strata=np.arange(len(full))%3
    full[strata==0]=train
    full[strata!=0]=val
    methods=['raw','gevp','cap1.50','later','M2']
    if key!='dJ':methods+=['M3']
    delete=[np.array([],dtype=int)]+list(np.split(np.arange(len(full)),32))
    est=[]
    flags={k:[] for k in methods}
    scores=[]
    for i,group in enumerate(delete):
        valid=np.ones(len(full),bool)
        valid[group]=False
        vals=[]
        losses=[]
        for f in range(3):
            A=full[valid&(strata==f)]; B=full[valid&(strata!=f)]
            q=tune(A,n)
            t=undo(B.sum(0))
            def slope(name,shift):
                sl,h=coeff(n,shift)
                c=project(t[sl],q[name])
                if np.min(c)<=0:return np.nan
                return h@np.log(c)
            rec=[slope(name,0) for name in methods[:3]]+[slope('cap1.50',5)]
            loss=[]
            for k in ([2] if key=='dJ' else [2,3]):
                r=robust.matrix(A,B,n,k,.1) if start==1 else robust.matrix(
                    np.column_stack([A[:,0],A[:,7:]]),np.column_stack([B[:,0],B[:,7:]]),n,k,.1)
                rec.append(r['energy'])
                loss.append(r['loss'])
                if r['flags'] or r['training_flags']:
                    flags[f'M{k}'].append(dict(delete=i,split=f,fit=r['flags'],predict=r['training_flags']))
            vals.append(rec)
            losses.append(loss)
        est.append(vals)
        scores.append(losses)
    est=np.array(est)
    if not np.isfinite(est).all():raise ValueError('undefined rotation')
    series={m:est[:,:,i].mean(1) for i,m in enumerate(methods)}
    series['cap_minus_raw']=series['cap1.50']-series['raw']
    series['cap_drift']=series['later']-series['cap1.50']
    if key!='dJ':
        series['M3_minus_M2']=series['M3']-series['M2']
        series['loss_change']=np.diff(np.array(scores),axis=2)[:,:,0].mean(1)
    return dict(split_values=est[0],names=methods,flags=flags,values=series)

def describe(x):
    return dict(value=x[0],se=np.linalg.norm(jk(x[1:])))
if __name__=='__main__':
    doc={}
    lines=['# 轮换训练组的联合删组复核','',
      '首次拟合后的探索性检查。把编号余数 0、1、2 各用作一次训练组，其余两组验证，三个能隙估计等权平均。数据有重叠，每次从全部链按 ID 连续等分的 32 组中删去一组，三个轮换同时删除相同链，重求投影、协方差、拟合和平均值。每组在 N=8 删除 12 链，在 N=12 删除 24 链。误差只含此联合删组的波动。','',
      '限制投影仍用原窗，后移量 0.20。矩阵拟合从 0.04 或 0.12 开始，收缩 10%。∂J 的三态模型在主分析失效，不对它做轮换平均。M3 预测变化相对二态，负值有利。预警数字为中心和 32 次删组的三轮中触发优化器警告的次数，训练和验证任一触发即计一次。残差不佳或高态数失稳时不能据此报主值。','',
      '|N|通道|原窗原算符|限制投影|配对改变量|限制投影后移差|M2|M3|M3 改窗差|M3 预测变化|预警|',
      '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|']
    for n in [8,12]:
        doc[n]={}
        for key,pair in arrays(n).items():
            full=rotate(pair,n,key,1)
            late=rotate(pair,n,key,3)
            vals={k:describe(v) for k,v in full['values'].items()}
            for m in ('M2','M3'):
                if m in vals:
                    vals[m+'_late']=describe(late['values'][m])
                    vals[m+'_drift']=describe(late['values'][m]-full['values'][m])
            warnings=[f'{m} {win} {len(fl)}/99' for win,run in [('全窗',full),('改窗',late)] for m,fl in run['flags'].items() if fl]
            doc[n][key]=dict(full=full,late=late,summary=vals,warnings=warnings)
            def fmt(k):
                if k not in vals:return '—'
                return f"{vals[k]['value']:.5f} ± {vals[k]['se']:.5f}"
            lines.append('|'+ '|'.join([str(n),key,*[fmt(k) for k in ('raw','cap1.50','cap_minus_raw','cap_drift','M2','M3','M3_drift','loss_change')],', '.join(warnings) or '—'])+'|')
            print(lines[-1],flush=True)
            write(OUT/'rotation.json',doc)
    (OUT/'rotation.md').write_text('\n'.join(lines)+'\n',encoding='utf8')

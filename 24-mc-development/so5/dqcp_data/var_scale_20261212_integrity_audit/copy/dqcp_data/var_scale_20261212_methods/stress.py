"""Training-group sensitivity of spectral matrix fits and holdout prediction test."""
import matrix_fit as m
import numpy as np
from project import D,OUT,write,read,summary,keys

def run(w,c,training,items,start):
    num=m.pack(c.sum(1)[:,start:]).reshape(len(w),-1)
    t=.04*np.arange(num.shape[1]//3)
    hold=~training
    yv=num[hold].sum(0)/w[hold].sum()
    splits=[training]
    for group in np.split(np.flatnonzero(training),32):
        mask=training.copy()
        mask[group]=False
        splits.append(mask)
    vsets=np.split(np.flatnonzero(hold),32)
    result={}
    for item in items:
        k=item['K']
        win=item['main' if start==1 else 'late']
        e0=win['E0']
        failures=[]
        pred_warn=0
        train_del=[]
        scores=[]
        held=[]
        for i,mask in enumerate(splits):
            raw=num[mask].sum(0)/w[mask].sum()
            scale=np.sqrt(raw[:3:2])
            weights=np.tile(m.pack(np.outer(scale,scale)),len(t))
            tr,cov=m.moments(num[mask]/weights,w[mask])
            white=np.linalg.inv(np.linalg.cholesky((.9*cov+.1*np.diag(cov.diagonal()))/hold.sum()))
            W=white*np.sqrt(mask.sum()/hold.sum())
            # No validation values, diagnostics or parameters in forecast.
            seeds=m.seeds(tr,k)
            training_fit,solver=m.fit(tr,t,W,seeds)
            pred_warn+=int(bool(training_fit['flags']))
            forecast=m.design(solver.x,t)
            def loss(y):
                return float(np.linalg.norm(white@(y/weights-forecast))**2/(1+hold.sum()/mask.sum())/len(y))
            scores.append(loss(yv))
            if i==0:
                np.testing.assert_allclose(training_fit['Q'],win['training']['Q'],atol=1e-6,rtol=2e-6)
                held=[loss((num[hold].sum(0)-num[g].sum(0))/(w[hold].sum()-w[g].sum())) for g in vsets]
                continue
            # The validation estimator uses its own full optimum and training mode as seeds.
            x=np.column_stack([win['full']['E'],np.array(win['full']['amplitudes'])*np.array(win['scale'])/scale]).ravel()
            out,_=m.fit(yv/weights,t,white,[x,solver.x])
            if out['flags']:failures.append([i,out['flags']])
            train_del.append(out['E'][0])
        all_e=np.r_[e0,train_del,[r['E'][0] for r in win['replicas']]]
        result[k]=dict(energy=summary(all_e,32),replicas=all_e,
                       losses=np.r_[scores,held],train_refit_warnings=failures,
                       forecast_warnings=pred_warn,validation_flags=win['full']['flags'],
                       convergence=not any('solver' in f for _,f in failures) and not win['jk_failed'])
    result['change']=summary(result[3]['losses']-result[2]['losses'],32)
    return result

if __name__=='__main__':
    answers={}
    reports=read(OUT/'matrix_results.json')['results']
    lines=['# 训练权重与矩阵预测检验','','此补充检验在首轮拟合后增加。对每次训练删组重算协方差及首点缩放，并重新拟合相同的验证数据。总误差合并训练与验证各 32 组的删组方差。若求解失败，原始数字只留在 JSON 中，不作为可用误差。训练拟合以训练数据的初值产生预测。损失是用两组均值差的预期协方差加权的平均平方预测误差，仅用于同窗比较。变化为三态减二态，负值表示三态的验证曲线预测更好。预测曲线变好仍可能伴随最低能量不可识别。','','|尺寸|通道|起点|二态 E₀|三态 E₀|二态损失|三态损失|损失差|预警|','|---|---|---|---:|---:|---:|---:|---:|---|']
    for n in (8,12):
        answers[n]={}
        with np.load(D/f'new{n}.npz') as z:
            ids=z['id']
            for key in keys:
                items=[r for r in reports if r['size']==n and r['channel']==key]
                answers[n][key]={}
                for start in (1,3):
                    rep=run(z['weight'].sum(1),z[key],ids%3==0,items,start)
                    answers[n][key][start]=rep
                    def fmt(e):
                        return f"{e['value']:.5f} ± {e['se']:.5f}"
                    def energy(k):
                        return fmt(rep[k]['energy']) if rep[k]['convergence'] else '未收敛'
                    flags=[]
                    for k in (2,3):
                        if rep[k]['train_refit_warnings']:flags.append(f"{k}态重训预警 {len(rep[k]['train_refit_warnings'])}/32")
                        if rep[k]['validation_flags']:flags.append(f"{k}态验证 "+','.join(rep[k]['validation_flags']))
                        if rep[k]['forecast_warnings']:flags.append(f"{k}态预测预警 {rep[k]['forecast_warnings']}/33")
                    lines.append(f"|{n}|{key}|{start*.04:.2f}|{energy(2)}|{energy(3)}|{rep[2]['losses'][0]:.3f}|{rep[3]['losses'][0]:.3f}|{fmt(rep['change'])}|{', '.join(flags) or '—'}|")
                    print(lines[-1],flush=True)
                for k in (2,3):
                    a,b=answers[n][key].values()
                    b[k]['drift']=summary(b[k]['replicas']-a[k]['replicas'],32)
        write(OUT/'stress.json',answers)
    (OUT/'stress.md').write_text('\n'.join(lines)+'\n',encoding='utf8')

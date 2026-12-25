"""Retest the four rows in which some of 18 starts reached the evaluation limit."""
from verify_joint import root,out,p,contextlib,functools,io,task,ProcessPoolExecutor,csv,json,opt
def retry(payload):
    old=opt.least_squares
    def extended(fun,x,**kw):
        if kw.get('max_nfev')==1200 and len(x)==4:
            kw['max_nfev']=12000
        return old(fun,x,**kw)
    opt.least_squares=extended
    try:return task(payload)
    finally:opt.least_squares=old
if __name__=='__main__':
    rows=list(csv.DictReader((out/'B_joint.csv').open(encoding='utf8')))
    jobs=[]
    for s in p.names:setattr(p.g,s,functools.partial(p.plan,jobs,s))
    with contextlib.redirect_stdout(io.StringIO()):p.g.main()
    raw={}
    for line in (p.Path('B3.txt')).read_text(encoding='utf8').splitlines():
        if line.startswith('JOINT_S1 '):
            win,v=line.split(': ',1)
            raw[win.replace('JOINT_S1 win=','')]=json.loads(v)
    reruns=[]
    for row in rows:
        if int(row['converged_starts'])==18:continue
        win,mode=row['window'],row['model']
        reruns.append((jobs[int(row['job'])],raw[win][mode],raw[win][mode.replace('_nofs','_fs_strict')],win))
    with ProcessPoolExecutor(max_workers=4) as ex:
        results=list(ex.map(retry,reruns))
    with (out/'B_joint_retry.csv').open('w',encoding='utf8',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(results[0]))
        wr.writeheader()
        wr.writerows(results)
    for x in results:print(x['job'],x['correct_chi2'],x['best_converged'],x['converged_starts'],x['max_penalty'])


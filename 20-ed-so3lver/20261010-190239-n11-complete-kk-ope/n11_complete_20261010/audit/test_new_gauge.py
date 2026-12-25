"""Actual N4/N6 reduced matrices under independent target-gauge sign changes."""
from pathlib import Path
import hashlib,json,tomllib
import numpy as np
from audit_v1 import near,need,save_json
from test_audit import matrix,rows,ROOT,HERE

def run(N):
    root=ROOT/'zhou_v0.0.5/n12_gstar_20261008/code/post_tests'/f'N{N}_final_v2_post/exports'
    edges={};maps={};rng=np.random.default_rng(7041+N);hashes={}
    for li,lf in [(0,1),(1,0),(1,1),(1,2),(2,1),(2,2),(2,3)]:
        d=root/f'kk_L{li}_L{lf}';meta=tomllib.loads((d/'identity.toml').read_text());s,t=rows(d/'source_states.csv'),rows(d/'target_states.csv')
        ms=[matrix(d/f'candidate{i}.csv',(len(t),len(s))) for i in (1,2)];edges[li,lf]=dict(meta=meta,ms=ms)
        for p in [d/'identity.toml',d/'candidate1.csv',d/'candidate2.csv']:hashes[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
        if li==lf:
            need(meta['source_sha']==meta['target_sha'],'Fixture same-L gauges must share eig payload')
            si,ti=meta['source_selected_indices'],meta['target_selected_indices'];maps[li]=np.array([[float(x==y) for y in si] for x in ti])
    # A sign is independently assigned to each target eigenvector. The source
    # original basis stays unchanged, exactly as when a target is solved again.
    signs={l:rng.choice([-1.,1.],size=B.shape[0]) for l,B in maps.items()}
    newmaps={l:signs[l][:,None]*B for l,B in maps.items()}
    for l,B in newmaps.items():near(B.T@B,np.eye(B.shape[1]),'Gauge map isometry')
    errors=[]
    for candidate in (0,1):
        M12=edges[1,2]['ms'][candidate];M21=edges[2,1]['ms'][candidate]
        A=maps[2].T@M12;R=maps[1].T@M21
        near(R,-np.sqrt(5/3)*A.T,'Actual N4/N6 L2/L1 reverse',atol=1e-8)
        fresh12=signs[2][:,None]*M12;fresh21=signs[1][:,None]*M21
        forward=newmaps[2].T@fresh12;reverse=newmaps[1].T@fresh21
        near(forward,A,'New-target gauge cancellation');near(reverse,R,'New-target reverse cancellation')
        near(reverse,-np.sqrt(5/3)*forward.T,'Gauge-aligned signed conjugacy')
        errors.append(float(np.max(abs(reverse+np.sqrt(5/3)*forward.T))))
        # Using the raw re-solved matrix as though its target index were original
        # is deliberately rejected whenever the nonzero sign pattern changes it.
        wrong=maps[2].T@fresh12
        need(np.linalg.norm(wrong-A)>1e-5,'Fixture needs a nontrivial target-gauge change')
    return dict(N=N,status='pass',max_gauge_aligned_conjugacy_error=max(errors),raw_index_relabel_rejected=True,input_sha256=hashes)

if __name__=='__main__':
    out=dict(tests=[run(4),run(6)],test_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    save_json(HERE/'test_new_gauge_results.json',out);print(json.dumps([{k:t[k] for k in ['N','status','max_gauge_aligned_conjugacy_error','raw_index_relabel_rejected']} for t in out['tests']]))

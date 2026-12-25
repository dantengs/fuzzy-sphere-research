exec(open(r'E:/CodeXFiles/fuzzy sphere计算事务/Tcc_manuscript_validation_20261106/astra/trace_phase.py',encoding='utf-8-sig').read().replace("print(json.dumps({k:v for k,v in report.items() if k!='inputs_read_sha256'},indent=2))",''))
from blindpd.io import read_f64
b=bases[2];j=67;i=int(b.to_blk[j]);ev=[]
def components(key):
 e=sd.edges[key];nt=e['nt'];ns=e['ns'];r=read_f64(str(Path(sd.export_dir)/e['bin']),e.get('bin_sha256'))
 return [r[z*nt*ns:(z+1)*nt*ns].reshape((nt,ns),order='F') for z in range(2)]
for Lx in (1,2,3):
 fk=(0,0,Lx,2);rk=(0,0,2,Lx)
 fs=components(fk);rs=components(rk);bx=bases[Lx]
 for part,(fm,rm) in enumerate(zip(fs,rs)):
  if sd.edges[rk]['target_status'] in ('reused_run_window','block_top_frontier'):revb=rm
  else:
   revb=np.zeros((len(bx.blockE),rm.shape[1]));ok=(bx.to_blk>=0)&~np.isnan(bx.sign);revb[bx.to_blk[ok]]=bx.sign[ok,None]*rm[ok]
  fr=fm[j];rv=revb[:,i]/conj_factor(Lx,2);ok=(abs(fr)>=1e-6)&(abs(revb[:,i])>=1e-6)
  ev.append({'partner_L':Lx,'operator_component':part+1,'max_forward':float(max(abs(fr))),'max_reverse':float(max(abs(revb[:,i]))),'eligible_source_indices':(np.flatnonzero(ok)+1).tolist(),'ratios':(rv[ok]/fr[ok]).tolist()})
report['component_and_same_L_evidence']=ev
report['meta_block']=sd.blocks['s0_s0_L2']
report['edge_metadata_keys']=list(sd.edges[(0,0,1,2)])
(out/'N11_phase_trace.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(ev,indent=2));print('edge keys',report['edge_metadata_keys'])

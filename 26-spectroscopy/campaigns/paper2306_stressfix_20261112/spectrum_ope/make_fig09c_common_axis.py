"""Original-narrative Fig.9c layout; only the 28 certified own finite-N points."""
from pathlib import Path
import csv,json,hashlib,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R.parent))
import paper_style as style
style.configure()
P=R/'outputs';source=P/'Fig09c_source.csv'
with source.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
assert len(rows)==28
spec=[('T','#3C5488','o',r'$|f_{\phi\phi T}|$'),('J','#42867A','s',r'$|f_{\phi\phi J}|$'),('S','#B7A146','^',r'$|f_{\phi\phi S}|$'),('stress','#B94F55','v',r'$|f_{\phi\phi\mathcal{T}}|$')]
fig,ax=plt.subplots(figsize=(103/25.4,86/25.4))
fig.subplots_adjust(left=.14,right=.975,bottom=.20,top=.965)
handles=[]
for channel,color,marker,label in spec:
    g=sorted((a for a in rows if a['channel']==channel),key=lambda a:int(a['N']),reverse=True)
    assert [int(a['N']) for a in g]==list(range(11,4,-1))
    x=[1/int(a['N']) for a in g];y=[float(a['f_paper_convention']) for a in g]
    ax.plot(x,y,color=color,lw=.8,marker=marker,ms=4,mew=.65,label=label)
    handles.append(Line2D([],[],color=color,lw=.8,marker=marker,ms=4,label=label))
ax.set(xlim=(0,.21),ylim=(0,1.30),xlabel=r'$1/N_{\rm orb}$',ylabel=r'OPE coefficient magnitude $|f|$')
ax.set_xticks([0,.05,.10,.15,.20]);ax.set_xticklabels(['0','0.05','0.10','0.15','0.20'])
ax.set_yticks([0,.2,.4,.6,.8,1,1.2])
ax.legend(handles=handles,loc='lower left',bbox_to_anchor=(.03,.24),ncol=1,handlelength=1.5,handletextpad=.6,labelspacing=.5,borderaxespad=0,fontsize=8)
fig.text(.14,.052,r'$T$: internal tensor; $\mathcal{T}$: stress tensor. Lines guide the eye.',fontsize=6.6)
fig.canvas.draw();ren=fig.canvas.get_renderer();bad=[]
for t in fig.findobj(matplotlib.text.Text):
    if t.get_visible() and t.get_text():
        b=t.get_window_extent(ren)
        if b.x0 < -1 or b.y0 < -1 or b.x1>fig.bbox.width+1 or b.y1>fig.bbox.height+1:bad.append(t.get_text())
assert not bad,bad
style.save(fig,P/'Fig09c_common_axis')
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
qa={'points':28,'N_range':[5,11],'channel_encoded_by_color_and_marker':True,'N_encoded_only_by_x':True,'x_limits':[0,.21],'y_limits':[0,1.3],'lines':'guides to the eye over observed interval only','fits_or_extrapolation_drawn':False,'text_outside_canvas':bad,'source_csv':'Fig09c_source.csv','source_sha256':sha(source),'outputs_sha256':{f'Fig09c_common_axis.{s}':sha(P/f'Fig09c_common_axis.{s}') for s in ['pdf','svg','png']},'visual_review':'pending'}
(R/'Fig09c_common_axis_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf8')
c=json.loads((R/'coverage.json').read_text(encoding='utf8'));c['Figure9c']['main_layout']='Fig09c_common_axis: four channels share axes; channel colors/markers, N encoded by x';c['Figure9c']['detail_layout']='Fig09c_four_OPE_channels retained as supplementary detail';c['artifact_files']=sorted(p.name for p in P.iterdir());(R/'coverage.json').write_text(json.dumps(c,ensure_ascii=False,indent=2),encoding='utf8')
print('Fig09c_common_axis ready: 28 points, no fitted extrapolation')

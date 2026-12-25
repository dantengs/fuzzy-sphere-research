"""Mechanical derivation from previously audited scripts; source paths are read-only."""
from pathlib import Path
import sys
if '--regenerate-initial-draft' not in sys.argv:
    raise SystemExit('Historical draft generator; final reviewed adapters include later fixes. No files changed.')
H=Path(__file__).resolve().parent
OLD=H.parents[2]/'n12_kk_ope_20261002/code'
COMP='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600'
def change(s,a,b):
    assert a in s,a[:100]
    return s.replace(a,b)
def common(s,nextfn):
    s=change(s,'192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da',COMP)
    s=change(s,'using .KKProjection, .ZhouGenerator','using .KKProjection, .ZhouGenerator\ninclude(joinpath(@__DIR__,"tuned_source_views.jl"))\nimport .TunedSourceViews')
    a=s.index('function compatible(');b=s.index(nextfn,a)
    s=s[:a]+'''compatible(a,b)=TunedSourceViews.physical_match(a,b)
window(root,a,b,l,model;source=false)=TunedSourceViews.load_window(root,a,b,l,model;source)
small(w)=TunedSourceViews.small_window(w)
'''+s[b:]
    return s
s=(OLD/'run_n12_postprocess.jl').read_text(encoding='utf-8')
s=common(s,'function energy_atol(')
s=change(s,'fixed-g-kk-ope-v1','tuned-g-kk-ope-source-view-v2')
s=change(s,'# N12 is pinned to g=0.9753477137817606. Other N require POSTPROCESS_EXPECTED_G.','# N12 uses accepted g=1.0092383457693275. Explicit low-N smoke uses g=.95.')
s=change(s,'run_n12_postprocess.jl','tuned_postprocess.jl')
s=change(s,'S=window(root,0,0,li,model);T=li==lf&&root==targetroot ? S : window(targetroot,0,0,lf,model)',
'''S=window(root,0,0,li,model;source=true)
    target_is_source=kind!="kk"
    T=li==lf&&root==targetroot&&target_is_source ? S : window(targetroot,0,0,lf,model;source=target_is_source)''')
s=change(s,'e.generator_sha==gsha && e.script_sha==rsha ||','e.generator_sha==gsha && e.script_sha==rsha && e.view_helper_sha==sha(joinpath(@__DIR__,"tuned_source_views.jl")) ||')
s=change(s,'if li==lf && S.sha==T.sha','if li==lf && S.view_sha==T.view_sha')
s=change(s,'overlaps=Ms,image_gram=G,basis_overlap=B,generator_sha=gsha,script_sha=rsha)',
'''overlaps=Ms,image_gram=G,basis_overlap=B,generator_sha=gsha,script_sha=rsha,
       view_helper_sha=sha(joinpath(@__DIR__,"tuned_source_views.jl")))''')
s=change(s,'ceiling=minimum(maximum(e.target.E)-energy_atol(e) for e in components)',
           'ceiling=minimum(TunedSourceViews.coverage_frontier(e.target,energy_atol(e)) for e in components)')
s=change(s,'((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))', '''((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))
        csv(joinpath(dir,side*"_full_states.csv"),["index","energy","C2"],((i,w.full_E[i],w.full_C2[i]) for i in eachindex(w.full_E)))''')
s=change(s,'toml(joinpath(dir,"identity.toml"),Dict("schema"=>SCHEMA', 'toml(joinpath(dir,"identity.toml"),merge(Dict("schema"=>SCHEMA')
s=change(s,'"image_gram_convention"=>"candidate-p by candidate-q for each individual source state; not cross-state Gram"))',
'''"image_gram_convention"=>"candidate-p by candidate-q for each individual source state; not cross-state Gram"),
        TunedSourceViews.view_fields("source",e.source),TunedSourceViews.view_fields("target",e.target)))''')
a=s.index('    model=checked_checkpoint(joinpath(root,"run.ckpt")).meta',s.index('function main'))
b=s.index('    mkpath(output)',a)
s=s[:a]+'''    model=TunedSourceViews.validate_run(root,N)
    segments=TunedSourceViews.validate_basis(root,model)
    isempty(targetroot)&&(targetroot=root)
    isempty(l3root)&&isdir(joinpath(targetroot,"blocks",key(0,0,3),"eig.ckpt"))&&(l3root=targetroot)
'''+s[b:]
s=change(s,'if edges[(1,0)].source.sha==edges[(0,1)].target.sha && edges[(1,0)].target.sha==edges[(0,1)].source.sha',
           'if edges[(1,0)].source.view_sha==edges[(0,1)].target.view_sha && edges[(1,0)].target.view_sha==edges[(0,1)].source.view_sha')
s=change(s,'current=small(window(root,0,1,1,model));GC.gc()','current=small(window(root,0,1,1,model;source=true));GC.gc()')
s=change(s,'fit=calibrate(edges[(0,1)],current);coeff=fit.coefficients', '''fit=calibrate(edges[(0,1)],current);coeff=fit.coefficients
    if N==12
        abs(fit.vacuum_energy-14.249922893434372)<1e-6&&abs(fit.current_energy-17.393037594566422)<1e-6||error("Tuned initial energy anchor mismatch")
    end
    views=Dict("s0_s0_L$(l)"=>TunedSourceViews.view_metadata(edges[(l,l==0 ? 1 : 0)].source) for l in 0:1)
    views["s0_s0_L2"]=TunedSourceViews.view_metadata(small(window(root,0,0,2,model;source=true)))
    views["s0_s1_L1"]=TunedSourceViews.view_metadata(current)
    toml(joinpath(output,"source_views.toml"),Dict("N"=>N,"g"=>model.g,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),
        "profile_sha256"=>sha(TunedSourceViews.profile_path()),"views"=>views,"source_count"=>sum(v["selected_count"] for v in values(views))))''')
s=change(s,'"N"=>N,"g"=>model.g,"R2"=>N,"threshold"=>threshold,', '"N"=>N,"g"=>model.g,"R2"=>N,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),"threshold"=>threshold,')
s=change(s,'"N"=>N,"g"=>model.g,"radius_squared"=>N,','"N"=>N,"g"=>model.g,"radius_squared"=>N,"R2"=>N,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),')
s=change(s,'"source_sha"=>e0.source.sha,"target_sha"=>e0.target.sha,','"source_sha"=>e0.source.sha,"target_sha"=>e0.target.sha,"source_indices"=>e0.source.selected_indices,"target_indices"=>e0.target.selected_indices,')
s=change(s,'"CFT_certification"=>"none; single fixed N and g; no coupling tuning",','"CFT_certification"=>"none; fixed accepted finite-N gap-matching coupling; no continuum claim",')
s=change(s,'"source_package_sha"=>model.package_sha,"comp_operator_sha"=>COMP_SHA,',
           '"source_package_sha"=>model.package_sha,"comp_operator_sha"=>COMP_SHA,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),"profile_sha256"=>sha(TunedSourceViews.profile_path()),')
(H/'tuned_postprocess.jl').write_text(s,encoding='utf-8')
s=(OLD/'current_kk.jl').read_text(encoding='utf-8');s=common(s,'function component(')
s=change(s,'fixed-g-current-sector-kk-v1','tuned-g-current-sector-kk-source-view-v2')
s=change(s,'current_kk.jl','tuned_current_kk.jl')
s=change(s,'S=window(root,0,1,1,model);T=window(targetroot,0,1,lf,model)','S=window(root,0,1,1,model;source=true);T=window(targetroot,0,1,lf,model)')
s=change(s,'source_diagnostic_sha=S.diagnostic_sha,target_diagnostic_sha=T.diagnostic_sha,',
           'source_diagnostic_sha=S.diagnostic_sha,target_diagnostic_sha=T.diagnostic_sha,source_view_sha=S.view_sha,target_view_sha=T.view_sha,view_helper_sha=sha(joinpath(@__DIR__,"tuned_source_views.jl")),')
s=change(s,'((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))', '''((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))
        csv(joinpath(dir,side*"_full_states.csv"),["index","energy","C2"],((i,w.full_E[i],w.full_C2[i]) for i in eachindex(w.full_E)))''')
s=change(s,'toml(joinpath(dir,"identity.toml"),extra)', 'merge!(extra,TunedSourceViews.view_fields("source",e.source),TunedSourceViews.view_fields("target",e.target))\n    toml(joinpath(dir,"identity.toml"),extra)')
s=change(s,'ceiling=minimum(maximum(e.target.E)-e.strict_lowering_energy_atol for e in components)',
           'ceiling=minimum(TunedSourceViews.coverage_frontier(e.target,e.strict_lowering_energy_atol) for e in components)')
a=s.index('    model=checked_checkpoint(joinpath(root,"run.ckpt")).meta',s.index('function main'))
b=s.index('    calpath=',a)
s=s[:a]+'''    model=TunedSourceViews.validate_run(root,N);expected=model.g
    compatible(model,checked_checkpoint(joinpath(targetroot,"run.ckpt")).meta)
    seg=TunedSourceViews.validate_basis(root,model)
    sha(joinpath(root,"segment_spaces.ckpt","payload.jls"))==sha(joinpath(targetroot,"segment_spaces.ckpt","payload.jls"))||error("Different complete segment basis")
'''+s[b:]
s=change(s,'18.416864416605975','17.393037594566422')
s=change(s,'"source_count"=>length(components[1].source.E),', '"source_count"=>length(components[1].source.E),"source_view_sha"=>components[1].source.view_sha,"source_indices"=>components[1].source.selected_indices,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),')
(H/'tuned_current_kk.jl').write_text(s,encoding='utf-8')

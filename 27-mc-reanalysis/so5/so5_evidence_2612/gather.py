"""Run next to the original workspace outputs once to gather data for this report."""
from pathlib import Path
from shutil import copy2
import hashlib, json
from zipfile import ZipFile
here=Path(__file__).resolve().parent
root=here.parent
data=here/'reproduction'
p=root/'literature_review_2612_27410'
sources=[root/'flow_source_v2.zip', root/'fixed_v3.zip',p/'reanalysis_2612_27410.zip',p/'reproduction/independent_impl_v0.1.zip',
         p/'reproduction/SOURCE_STATUS_ZH.md',p/'data_search_agent.md',p/'reanalysis/results/all_fits_index.csv',
         root/'flow_source_v2/audit/panel_b.csv',root/'flow_source_v2/audit/panel_fit.csv',root/'flow_source_v2/audit/panel_a.csv',
         root/'fixed_v3/ode/input.csv',root/'fixed_v3/ode/extra.json',root/'fixed_v3/ode/calibration.csv',
         root/'fixed_v3/ode/checked_profile.csv',root/'fixed_v3/ode/calibration.json',root/'flow_source_v2/direct/models.csv',
         root/'fixed_v3/ode/fits.json',root/'fixed_v3/ode/restart.json',root/'fixed_v3/ode/ordered.json',
         root/'fixed_v3/ode/anchor.json',root/'fixed_v3/step/fits.csv',root/'fixed_v3/local/smooth.csv',
         p/'reproduction/independent_impl/results/validation.json']
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
log={}
for s in sources:
    dest=data/s.name
    assert s.name not in log
    copy2(s,dest)
    assert sha(s)==sha(dest)
    if dest.suffix=='.zip':
        with ZipFile(dest) as z:assert z.testzip() is None
    log[s.name]={'path':s.relative_to(root).as_posix(),'sha256':sha(s),'bytes':s.stat().st_size}
(data/'sources.json').write_text(json.dumps(log,indent=2))

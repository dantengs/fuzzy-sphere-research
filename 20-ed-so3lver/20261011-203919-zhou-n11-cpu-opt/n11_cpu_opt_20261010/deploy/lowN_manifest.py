import json,sys
from pathlib import Path
out=Path(sys.argv[1])
manifest=dict(identity='n11_identity.toml',import_contract='import_contract.toml')
for n in (4,6):
    manifest[f'N{n}']=dict(baseline_smoke=f'reference_N{n}/acceptance.toml',candidate_smoke=f'candidate_N{n}/acceptance.toml',cache=f'cache_N{n}/acceptance.toml',sharing=f'sharing_N{n}/acceptance.toml',comparisons={p:f'comparison_N{n}_{p}.toml' for p in (('00',) if n==4 else ('00','01'))},gamma_fixture=f'gamma_N{n}/acceptance.toml',gamma0_ope=f'ope_N{n}_r0.json',gamma2_ope=f'ope_N{n}_r2.json')
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')

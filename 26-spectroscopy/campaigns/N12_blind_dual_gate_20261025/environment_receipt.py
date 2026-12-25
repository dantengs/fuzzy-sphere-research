from pathlib import Path
import sys,platform,json,hashlib,io,contextlib,importlib.metadata
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'source_snapshot'))
import numpy as np
import pandas as pd
import blindpd

assert sys.version_info[:3]==(3,10,12)
assert np.__version__=='2.2.6' and pd.__version__=='2.3.3'
assert Path(blindpd.__file__).resolve().is_relative_to(ROOT/'source_snapshot')
buf=io.StringIO()
with contextlib.redirect_stdout(buf):np.show_config()
data={'python':platform.python_version(),'executable':sys.executable,
      'numpy':np.__version__,'pandas':pd.__version__,'platform':platform.platform(),
      'blindpd':blindpd.__version__,'import_origin':blindpd.__file__,
      'python_executable_sha256':hashlib.sha256(Path(sys.executable).read_bytes()).hexdigest(),
      'packages':{d.metadata['Name']:d.version for d in importlib.metadata.distributions()},
      'numpy_build_config':buf.getvalue(),
      'scope':'version-pinned local Windows run; not the original Linux binary/BLAS environment'}
(ROOT/'environment_receipt.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
print({k:data[k] for k in ['python','numpy','pandas','blindpd','platform','import_origin']})

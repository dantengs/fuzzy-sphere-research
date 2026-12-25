import hashlib
import shutil
from pathlib import Path

old = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/dqcp_standalone')
new = Path('/nfs/work/researcher/dqcp_pilot_quad_20261212.9Y2zLc/dqcp_standalone')
shutil.copytree(old, new)
source = Path('/lib64/libquadmath.so.0')
library = new/'cluster/libquadmath.so.0'
assert hashlib.sha256(source.read_bytes()).hexdigest() == 'bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2'
shutil.copyfile(source, library)
assert hashlib.sha256(library.read_bytes()).hexdigest() == 'bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2'
script = new/'cluster/chain.sbatch'
text = script.read_text()
marker = 'exe=$release/build/dqcp_cpu\n'
assert text.count(marker) == 1 and '#SBATCH --time=72:00:00' in text
text = text.replace(marker, 'export LD_LIBRARY_PATH="$release/src/cluster"\n' + marker)
script.write_text(text)
print('prepared', new, hashlib.sha256(script.read_bytes()).hexdigest())

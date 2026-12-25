import hashlib
import shutil
from pathlib import Path

old = Path('/nfs/work/researcher/dqcp_pilot_quad_20261212.9Y2zLc/dqcp_standalone')
new = Path('/nfs/work/researcher/dqcp_pilot_rpath_20261212.EAYLCB/dqcp_standalone')
shutil.copytree(old, new)
lib = new/'cluster/libquadmath.so.0'
assert hashlib.sha256(lib.read_bytes()).hexdigest() == 'bfd9a0db6102cce56bc4821e4c4a91da1ca26481d7579e37cce9099e9bf5ebe2'
makefile = new/'Makefile'
text = makefile.read_text()
marker = 'LDLIBS := -lcrypto -lquadmath -ldl\n'
assert text.count(marker) == 1
text = text.replace(marker, "LDLIBS := -lcrypto -lquadmath -ldl -Wl,-rpath,'$$ORIGIN/../src/cluster'\n")
makefile.write_text(text)
script = new/'cluster/chain.sbatch'
text = script.read_text()
marker = 'export LD_LIBRARY_PATH="$release/src/cluster"\n'
assert text.count(marker) == 1
text = text.replace(marker, '')
text = text.replace('#SBATCH --time=72:00:00', '#SBATCH --time=00:20:00')
script.write_text(text)
print('prepared', new)

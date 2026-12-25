"""Add the dT mean to the existing guard's scale test. Preserve all earlier binaries."""
from pathlib import Path
import subprocess
src=Path('guarded/spin_guard.cpp').read_text()
line='    if(norm2*norm2<=4096.*std::max(1.,smallest)) return;'
assert src.count(line)==1
dst=Path('mean')
dst.mkdir(exist_ok=True)
(dst/'spin_guard.cpp').write_text(src.replace(line,
    '    smallest=std::min(smallest,std::abs((output[19]+output[20]+output[21])/3.));\n'+line))
subprocess.run(['g++','-std=c++17','-O3','-march=znver3','-ffp-contract=off','-Wall','-Wextra','-shared','-fPIC',
                'spin_guard.cpp','-o','libguard.so'],cwd=dst,check=True)

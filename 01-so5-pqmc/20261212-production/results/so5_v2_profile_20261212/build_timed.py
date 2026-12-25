"""Instrument exact BLAS entry points in a private copy for the 16-sweep prefix only."""
from pathlib import Path
import subprocess
p=Path('diagnostics')
p.mkdir(exist_ok=True)
src=Path('blas_lapack.hpp').read_text()
original='reinterpret_cast<void (*)(Args...)>(fn[idx])(args...);'
assert src.count(original)==1
src=src.replace(original,'''auto start=std::chrono::steady_clock::now();
        '''+original+'''
        costs[idx]+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        ++tallies[idx];''')
(p/'blas_lapack.hpp').write_text('''#include <chrono>
static double costs[9]={},tallies[9]={};
extern "C" void get_stats(double *times, double *counts) {
    for(int i=0;i<9;i++) {
        times[i]=costs[i]; counts[i]=tallies[i]; costs[i]=tallies[i]=0.;
    }
}
'''+src)
(p/'sampler_probe.cpp').write_bytes(Path('sampler_probe.cpp').read_bytes())
subprocess.run(['g++','-std=c++17','-O3','-march=znver3','-ffp-contract=off','-Wall','-Wextra',
    '-fPIC','-shared','-fvisibility-inlines-hidden','-fno-gnu-unique','-Wl,-Bsymbolic',
    'sampler_probe.cpp','-o','libtimed.so','-ldl'],cwd=p,check=True)

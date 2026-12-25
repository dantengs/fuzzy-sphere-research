set -eu
umask 077
printf '%s\n' environment > phase
"$P" -I -B -W error - <<'PY'
import os,sys,sysconfig,numpy,scipy
assert len(os.sched_getaffinity(0)) == 1 and len(os.listdir('/proc/self/task')) == 1
assert sys.version_info[:3] == (3,9,25) and numpy.__version__=='2.0.2' and scipy.__version__=='1.13.1'
print(sys.version, numpy.__version__, scipy.__version__, sysconfig.get_config_var("EXT_SUFFIX"))
PY
printf '%s\n' compiler > phase
g++ --version | head -n 1
cat > header_probe.cpp <<'CPP'
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <charconv>
#include <cmath>
#include <limits>
static_assert(PY_VERSION_HEX >= 0x03091900 && PY_VERSION_HEX < 0x03091a00);
static_assert(std::numeric_limits<double>::is_iec559);
static PyModuleDef mod = {PyModuleDef_HEAD_INIT, "header_probe", nullptr, -1, nullptr};
PyMODINIT_FUNC PyInit_header_probe() {return PyModule_Create(&mod);}
CPP
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared -I"$INC" header_probe.cpp -o header_probe.so
"$P" -I -B -W error -c 'import sys,os; sys.path.insert(0,os.getcwd()); import header_probe'
printf '%s\n' environment_ok > phase

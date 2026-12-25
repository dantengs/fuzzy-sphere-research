source "$R/staging/use_cc_v3.sh"
g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -c "$src/mc/afdet.cpp" -o "$T/afdet.o" >build.log 2>&1
g++ "$T/afdet.o" /usr/lib64/libpthread.so.0 /usr/lib64/libgomp.so.1 -o afdet >>build.log 2>&1
g++ --version >compiler.version
"$P" -I -B -c 'import numpy,scipy,sys,pathlib; print(sys.version, numpy.__version__,scipy.__version__);[compile(f.read_bytes(),str(f),"exec") for f in pathlib.Path(sys.argv[1]).glob("*.py")]' "$src/mc" >python.version

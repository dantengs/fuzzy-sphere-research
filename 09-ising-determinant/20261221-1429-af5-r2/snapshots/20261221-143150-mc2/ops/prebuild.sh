source "$R/staging/use_cc_v3.sh"
g++ -std=c++17 -O3 -march=native -fopenmp -c "$src/mc/af5.cpp" -o "$T/af5.o" >build.log 2>&1
g++ "$T/af5.o" /usr/lib64/libpthread.so.0 /usr/lib64/libgomp.so.1 -o af5 >>build.log 2>&1
g++ --version > compiler.version

# Probe only toolchain and OpenMP placement before paying for a long job.
source "$R/staging/use_cc_v3.sh"
cat >"$T/placement.cpp" <<'EOF'
#include <cstdio>
#include <fstream>
#include <string>
#include <set>
#include <utility>
#include <omp.h>
#include <sched.h>
static int item(const std::string& f, const char *p) {
    int id=-1; std::ifstream(f+p)>>id; return id;
}
int main(){
    std::set<std::pair<int,int>> places;
    int t=-1;
    #pragma omp parallel
    {
        std::string name="/sys/devices/system/cpu/cpu"+std::to_string(sched_getcpu())+"/topology/";
        int s=item(name,"physical_package_id"), c=item(name,"core_id");
        #pragma omp critical
        {
            if(s>=0 && c>=0) places.emplace(s,c);
            t=omp_get_num_threads();
        }
    }
    std::ofstream out("placement.txt");
    out << "threads " << t << " distinct_physical " << places.size() << " avx512f " << !!__builtin_cpu_supports("avx512f") << '\n';
    return 0;
}
EOF
g++ -std=c++17 -O3 -march=native -fopenmp -c "$T/placement.cpp" -o "$T/test.o" >build.log 2>&1
g++ "$T/test.o" /usr/lib64/libpthread.so.0 /usr/lib64/libgomp.so.1 -o "$T/test" >>build.log 2>&1
meter topology "$T/test"

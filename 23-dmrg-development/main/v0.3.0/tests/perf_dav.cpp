// Diagnostic-only hook in the pinned upstream Davidson header. Real, serial pair only.
#include <chrono>
#include <cmath>
#include <stdexcept>
#include "matrix_functions.hpp"

namespace {
using Clock = std::chrono::steady_clock;
struct Trace {
    double *out;
    int calls = 0;
    Clock::duration cost{};
    Clock::time_point start = Clock::now();

    template<class Vec, class Diag>
    void record(int it, int m, int ck, double qq, const Vec &b, const Vec &ab, const Diag &ld) {
        auto t = Clock::now();
        if (m < 2 || it > 4000) throw std::runtime_error("lost a root or exceeded trace size");
        double *r = out + 8*(it-1);
        r[0] = m;
        r[1] = ck;
        r[2+ck] = std::sqrt(std::abs(qq));
        // Accumulate the other Ritz residual directly, avoiding cancellation in ||Ab||²-E².
        const int j = 1-ck;
        double sum = 0;
        for (size_t k=0; k<b[j].size(); ++k) {
            double d = ab[j].data[k] - ld.data[j]*b[j].data[k];
            sum += d*d;
        }
        r[2+j] = std::sqrt(sum);
        r[4] = std::chrono::duration<double>(t-start-cost).count();
        r[5] = calls;
        r[6] = ld.data[0];
        r[7] = ld.data[1];
        cost += Clock::now()-t;
    }
};
thread_local Trace *active;
}

#include "trace_davidson.hpp"
#include "parallel_rule.hpp"

extern "C" __attribute__((visibility("default")))
int replay(int n, double *x, double *diag, int mode, int (*mv)(double*, double*), double *out) {
    using namespace block2;
    try {
        threading = make_shared<Threading>(ThreadingTypes::Global | ThreadingTypes::OperatorBatchedGEMM,32,32,1);
        using Mat = GMatrix<double>;
        vector<Mat> v{Mat(x,n,1), Mat(x+n,n,1)};
        GDiagonalMatrix<double> aa(diag,n);
        auto op = [mv](const Mat &a, const Mat &b) {
            if (mv(a.data,b.data)) throw runtime_error("action failed");
            ++active->calls;
        };
        auto kind = mode==2 ? DavidsonTypes::DavidsonPrecond :
                    mode==3 ? DavidsonTypes::NoPrecond : DavidsonTypes::Normal;
        int iter=0;
        Trace trace{out};
        active=&trace;
        IterativeMatrixFunctions<double>::davidson(
            op, aa, v, 0., kind, iter, false, (ParallelCommunicator<int>*)nullptr,
            1e-18, 0., 4100, 4000, mode==1 ? 4 : 2, 16);
        active=nullptr;
        return iter;
    } catch (const std::exception &e) {
        active=nullptr;
        std::cerr << e.what() << std::endl;
        return -1;
    }
}

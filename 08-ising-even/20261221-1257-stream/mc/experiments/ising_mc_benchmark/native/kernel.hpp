#pragma once

#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#ifdef __FAST_MATH__
#error "The Ising recurrence requires strict floating-point arithmetic"
#endif

namespace ising {

static_assert(std::numeric_limits<double>::is_iec559 && DBL_MANT_DIG == 53 &&
              DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,
              "Native binary64 operations are required");

struct NumericalError {
    const char* message;
};

struct Pair {
    double den;
    double num;
};

// Axis order is the folded trial basis. R is row-major and c = H t includes
// the final coordinate even though the corresponding trial amplitude is zero.
template<std::size_t N>
struct Kernel {
    static_assert(N == 3 || N == 4);
    static constexpr std::size_t groups = N - 1;

    std::array<double, N * N> R;
    std::array<double, N> t;
    std::array<double, N> c;

    Pair moments(std::uint64_t order, std::size_t label) const {
        if (label >= groups)
            throw NumericalError{"Invalid boundary label"};
        for (double x : R)
            if (!std::isfinite(x) || x < 0)
                throw NumericalError{"Invalid transfer matrix"};
        for (double x : c)
            if (!std::isfinite(x))
                throw NumericalError{"Invalid insertion"};
        for (std::size_t i = 0; i < N; ++i)
            if (!std::isfinite(t[i]) || (i < groups ? t[i] <= 0 : t[i] != 0))
                throw NumericalError{"Invalid trial support"};

        // Preserve the caller's environment. In particular, a previous
        // NumPy operation must not mask or manufacture a kernel exception.
        std::fenv_t env;
        if (std::fegetround() != FE_TONEAREST || std::feholdexcept(&env) != 0)
            throw NumericalError{"Round-to-nearest arithmetic required"};

        auto w = t;
        for (std::uint64_t step = 0; step < order; ++step) {
            std::array<double, N> next{};
            for (std::size_t i = 0; i < N; ++i)
                for (std::size_t j = 0; j < N; ++j)
                    next[i] += R[i * N + j] * w[j];
            w = next;
        }

        // All groups are singletons except the last, which has two terms.
        // One rounded addition of two rounded products equals fsum here.
        // The positive-zero initial value also gives fsum's sign at zero.
        const auto end = label + 1 == groups ? N : label + 1;
        Pair pair{0.0, 0.0};
        for (std::size_t i = label; i < end; ++i) {
            pair.den += t[i] * w[i];
            pair.num += c[i] * w[i];
        }
        pair.den *= groups;
        pair.num *= groups;

        const int failed = std::fetestexcept(FE_INVALID | FE_DIVBYZERO |
                                             FE_OVERFLOW | FE_UNDERFLOW);
        if (std::fesetenv(&env) != 0 || failed)
            throw NumericalError{"Floating-point failure in measurement"};

        for (std::size_t i = 0; i < N; ++i) {
            const bool positive = i < groups || order != 0;
            if (!std::isfinite(w[i]) || (positive ? w[i] <= 0 : w[i] != 0) ||
                (N == 3 && positive && !std::isnormal(w[i])))
                throw NumericalError{"Invalid propagated support"};
        }
        if (!(pair.den > 0 && std::isnormal(pair.den)))
            throw NumericalError{"Invalid denominator"};
        if (pair.num != 0 && !std::isnormal(pair.num))
            throw NumericalError{"Invalid numerator"};
        return pair;
    }
};

}  // namespace ising

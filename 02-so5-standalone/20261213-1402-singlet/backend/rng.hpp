// NumPy-compatible PCG XSL RR 128/64 and binary64 Ziggurat.
// See RNG_LICENSES.md. The four 64-bit state words include the odd stream
// increment. No normal variate is buffered between calls.
#pragma once
#include "ziggurat.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace dqcp {
class Pcg64 {
public:
    using Words = std::array<std::uint64_t, 4>;

    explicit Pcg64(Words words) : state(join(words[0], words[1])),
                                  increment(join(words[2], words[3])) {
        if (!(words[2] & 1U)) throw std::invalid_argument("PCG64 increment must be odd");
    }

    Words words() const noexcept {
        return {u64(state), u64(state>>64), u64(increment), u64(increment>>64)};
    }

    std::uint64_t next() noexcept {
        constexpr u128 multiplier = (u128(0x2360ed051fc65da4ULL)<<64) | 0x4385df649fccf645ULL;
        state = state * multiplier + increment;  // PCG64 outputs the updated state.
        const u64 mixed = u64(state >> 64) ^ u64(state);
        const unsigned r = unsigned(state >> 122);
        return (mixed >> r) | (mixed << ((64-r) & 63));
    }

    double uniform() noexcept { return double(next() >> 11) * 0x1p-53; }

    double normal() noexcept {
        using namespace ziggurat;
        for (;;) {
            const u64 word = next();
            const unsigned bin = word & 255;
            const u64 magnitude = (word >> 9) & ((u64(1) << 52)-1);
            const double x = ((word & 256) ? -double(magnitude) : double(magnitude))*wi_double[bin];
            if (magnitude < ki_double[bin]) return x;
            if (bin == 0) {
                // NumPy uses bit 8 of the magnitude for the tail sign.
                for (;;) {
                    const double a = -ziggurat_nor_inv_r*std::log1p(-uniform());
                    const double b = -std::log1p(-uniform());
                    if (2*b > a*a)
                        return (magnitude & 256) ? -(ziggurat_nor_r+a) : ziggurat_nor_r+a;
                }
            }
            const double y = (fi_double[bin-1]-fi_double[bin])*uniform() + fi_double[bin];
            if (y < std::exp(-.5*x*x)) return x;
        }
    }

private:
    using u64 = std::uint64_t;
    using u128 = unsigned __int128;
    static u128 join(u64 lo, u64 hi) noexcept { return (u128(hi)<<64) | lo; }
    u128 state, increment;
};
} // namespace dqcp

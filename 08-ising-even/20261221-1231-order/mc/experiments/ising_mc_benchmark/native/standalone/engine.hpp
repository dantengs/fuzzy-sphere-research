#pragma once

#include "../kernel.hpp"
#include "numeric.hpp"

#include <numpy/random/distributions.h>

#include <cstdint>
#include <limits>
#include <optional>

namespace standalone {

struct State {
    std::uint64_t state_hi, state_lo, inc_hi, inc_lo;
    bool has_uint32;
    std::uint32_t uinteger;
};

// PCG XSL RR 128/64. SeedSequence and stream initialization belong to
// preparation. Every adapter owns one live state, including its 32-bit cache.
class Pcg64 {
    using Wide = unsigned __int128;
    Wide value, increment;
    bool pending;
    std::uint32_t cached;

    static constexpr Wide join(std::uint64_t hi, std::uint64_t lo) {
        return (Wide{hi} << 64) | lo;
    }

    static std::uint64_t next64(void* p) { return static_cast<Pcg64*>(p)->u64(); }
    static std::uint32_t next32(void* p) { return static_cast<Pcg64*>(p)->u32(); }
    static double next_double(void* p) { return static_cast<Pcg64*>(p)->uniform(); }
    bitgen_t source{this, next64, next32, next_double, next64};

public:
    explicit Pcg64(State input)
        : value(join(input.state_hi, input.state_lo)),
          increment(join(input.inc_hi, input.inc_lo)),
          pending(input.has_uint32), cached(input.uinteger) {
        require((input.inc_lo & 1) != 0);
    }
    Pcg64(const Pcg64&) = delete;
    Pcg64& operator=(const Pcg64&) = delete;

    State state() const {
        return {std::uint64_t(value >> 64), std::uint64_t(value),
                std::uint64_t(increment >> 64), std::uint64_t(increment),
                pending, cached};
    }

    std::uint64_t u64() {
        constexpr auto multiplier = join(2549297995355413924ULL, 4865540595714422341ULL);
        value = value * multiplier + increment;  // unsigned modulo 2^128
        const auto mixed = std::uint64_t(value ^ (value >> 64));
        const auto rotation = unsigned(value >> 122);
        return rotation ? (mixed >> rotation) | (mixed << (64 - rotation)) : mixed;
    }

    std::uint32_t u32() {
        if (pending) {
            pending = false;
            return cached;
        }
        const auto word = u64();
        pending = true;
        cached = std::uint32_t(word >> 32);
        return std::uint32_t(word);
    }

    double uniform() {
        return static_cast<double>(u64() >> 11) * 0x1p-53;
    }

    std::int64_t poisson(double lam) {
        constexpr double max_int = double(std::numeric_limits<std::int64_t>::max());
        static const double limit = max_int - 10.0 * std::sqrt(max_int);
        require(std::isnormal(lam) && lam > 0 && lam <= limit);
        return random_poisson(&source, lam);
    }

    std::uint64_t label(std::uint64_t groups) {
        require(groups == 2 || groups == 3);
        std::uint64_t result;
        // Generator.integers(high), default int64, scalar, endpoint=False.
        random_bounded_uint64_fill(&source, 0, groups - 1, 1, false, &result);
        return result;
    }
};

struct Measurements {
    std::vector<double> den, num;
};

// Even the sum of INT_MAX signed int64 layer counts fits in a signed 128-bit
// accumulator. Keep signed, malformed sums available for scalar failure rows.
inline std::string half_text(__int128 total) {
    if (total >= 0 && total <= std::numeric_limits<std::uint64_t>::max())
        return std::to_string(std::uint64_t(total));
    char digits[42];
    char* p = digits + sizeof(digits);
    const bool negative = total < 0;
    if (negative)
        total = -total;
    do {
        *--p = char('0' + total % 10);
        total /= 10;
    } while (total);
    if (negative)
        *--p = '-';
    return {p, digits + sizeof(digits)};
}

struct Record {
    int index;
    const std::vector<std::int64_t>& orders;
    bool drawn = false, summed = false;
    std::optional<std::uint64_t> label;
    __int128 left = 0, right = 0;

    std::string line(const ising::Pair* pair) const {
        std::string s = "[" + std::to_string(index) + ",";
        s.reserve(128);
        if (drawn) {
            s += '[';
            for (std::size_t j = 0; j < orders.size(); ++j) {
                if (j)
                    s += ',';
                const auto x = orders[j];
                if (x >= 0 && x <= 9)
                    s += char('0' + x);
                else
                    s += std::to_string(x);
            }
            s += "],";
        } else {
            s += "null,";
        }
        s += summed ? half_text(left) + "," + half_text(right) : "null,null";
        s += ',';
        s += label ? std::to_string(*label) : "null";
        s += ',';
        s += pair ? number(pair->den) + "," + number(pair->num) : "null,null";
        s += "]\n";
        return s;
    }
};

template<std::size_t N, class Rng, class Sink>
Measurements sample(const ising::Kernel<N>& kernel, Rng& rng, double lam,
                    int layers, int discard, int keep, Sink&& write) {
    require(layers > 0 && layers % 2 == 0 && discard >= 0 && keep > 0);
    std::vector<std::int64_t> orders(layers);
    Measurements m;
    m.den.reserve(keep);
    m.num.reserve(keep);
    for (int index = -discard; index < keep; ++index) {
        Record row{index, orders, false, false, std::nullopt};
        ising::Pair pair;
        try {
            for (auto& x : orders)
                x = rng.poisson(lam);
            row.drawn = true;
            row.label = rng.label(kernel.groups);

            bool valid = true;
            for (int j = 0; j < layers; ++j) {
                valid = valid && orders[j] >= 0;
                (j < layers / 2 ? row.left : row.right) += orders[j];
            }
            row.summed = N == 4 || valid;
            const auto total = row.left + row.right;
            require(valid && total <= std::numeric_limits<std::uint64_t>::max());
            require(*row.label < kernel.groups);
            pair = kernel.moments(std::uint64_t(total), *row.label);
        } catch (...) {
            write(row.line(nullptr));
            throw;
        }
        write(row.line(&pair));
        if (index >= 0) {
            m.den.push_back(pair.den);
            m.num.push_back(pair.num);
        }
    }
    return m;
}

}  // namespace standalone

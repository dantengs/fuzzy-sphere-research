#pragma once

// Exact finite-binary64 first moments. Products are formed as integers, never
// as rounded/overflowing binary64 products. The only rounding is at finish().
// The compact accumulator is the normal path; the full exponent-range backing
// storage is allocated up front and is touched only when a column promotes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

namespace dq {
namespace xf {

struct Pair {
    double m;
    int64_t e;
};

inline double to_float(Pair a) {
    if (a.m == 0.0 || a.e < -1075)
        return 0.0;
    if (a.e > 1024)
        return std::copysign(std::numeric_limits<double>::infinity(), a.m);
    return std::ldexp(a.m, static_cast<int>(a.e));
}

inline double mean(Pair y, Pair w) {
    if (w.m == 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    if (y.m == 0.0)
        return 0.0;
    int adjustment;
    double m = std::frexp(y.m / w.m, &adjustment);
    return to_float({m, y.e - w.e + adjustment});
}

namespace detail {
using Word = uint64_t;
using Product = unsigned __int128;
constexpr int base_exp = -2148;  // smallest possible nonzero double product
constexpr size_t wide_words = 68;
constexpr size_t small_words = 5;

struct Parts {
    Word significand;
    int exponent;
    bool negative;
};

inline Parts parts(double x) {
    Word bits;
    std::memcpy(&bits, &x, sizeof(bits));
    const unsigned exponent = unsigned((bits >> 52) & 2047);
    if (exponent == 2047)
        throw std::domain_error("nonfinite value in exact first-moment reduction");
    const Word fraction = bits & ((Word(1) << 52) - 1);
    return {fraction | (exponent ? Word(1) << 52 : 0),
            exponent ? int(exponent) - 1075 : -1074, bool(bits >> 63)};
}

struct Wide {
    // promote() initializes both banks before their first use. Reserve the
    // full range at setup without faulting in pages for ordinary columns.
    Wide() noexcept {}
    std::array<Word, wide_words> positive;
    std::array<Word, wide_words> negative;
};

struct Small {
    std::array<Word, small_words> positive{};
    std::array<Word, small_words> negative{};
    int origin = -1;  // index of first compact limb on the global lattice
    bool promoted = false;
};

inline void add_word(Word *bank, size_t index, Word value) {
    // Carry cannot leave the allocated bank: the wide bank covers 64 bits of
    // count growth; compact terms occupy only its first four of five limbs.
    while (value) {
        Word before = bank[index];
        bank[index] = before + value;
        value = bank[index] < before;
        ++index;
    }
}

inline void promote(Small &s, Wide &w) {
    w.positive.fill(0);
    w.negative.fill(0);
    for (size_t k = 0; k < small_words; ++k) {
        w.positive[size_t(s.origin) + k] = s.positive[k];
        w.negative[size_t(s.origin) + k] = s.negative[k];
    }
    s.promoted = true;
}

inline void add(Small &s, Wide &w, Product product, int exponent, bool negative) {
    if (!product)
        return;
    const unsigned shift = unsigned(exponent - base_exp);
    const unsigned bit = shift & 63;
    const unsigned index = shift >> 6;
    const Word low = Word(product), high = Word(product >> 64);
    const Word a = low << bit;
    const Word b = bit ? (high << bit) | (low >> (64 - bit)) : high;
    const Word c = bit ? high >> (64 - bit) : 0;
    const unsigned last = index + (c ? 2 : b ? 1 : 0);
    if (s.origin < 0)
        s.origin = index ? int(index) - 1 : 0;
    if (!s.promoted && (int(index) < s.origin || last >= unsigned(s.origin) + 4))
        promote(s, w);
    Word *bank;
    unsigned local;
    if (s.promoted) {
        bank = negative ? w.negative.data() : w.positive.data();
        local = index;
    } else {
        bank = negative ? s.negative.data() : s.positive.data();
        local = index - unsigned(s.origin);
    }
    add_word(bank, local, a);
    add_word(bank, local + 1, b);
    add_word(bank, local + 2, c);
}

inline bool bit_at(const Word *a, unsigned bit) {
    return (a[bit >> 6] >> (bit & 63)) & 1;
}

inline bool bits_below(const Word *a, unsigned end) {
    const unsigned words = end >> 6, bits = end & 63;
    for (unsigned k = 0; k < words; ++k)
        if (a[k])
            return true;
    return bits && (a[words] & ((Word(1) << bits) - 1));
}

inline Pair rounded(const Small &s, const Wide &w) {
    if (s.origin < 0)
        return {0.0, 0};
    const Word *positive = s.promoted ? w.positive.data() : s.positive.data();
    const Word *negative = s.promoted ? w.negative.data() : s.negative.data();
    const size_t count = s.promoted ? wide_words : small_words;
    const int base = base_exp + (s.promoted ? 0 : 64 * s.origin);
    int top = int(count) - 1;
    while (top >= 0 && positive[top] == negative[top])
        --top;
    if (top < 0)
        return {0.0, 0};
    const bool sign = positive[top] < negative[top];
    const Word *larger = sign ? negative : positive;
    const Word *smaller = sign ? positive : negative;
    std::array<Word, wide_words> magnitude; // initialized only through top
    Word borrow = 0;
    for (int k = 0; k <= top; ++k) {
        Word difference = larger[k] - smaller[k];
        Word next_borrow = (larger[k] < smaller[k]) | (difference < borrow);
        magnitude[size_t(k)] = difference - borrow;
        borrow = next_borrow;
    }
    while (!magnitude[size_t(top)])
        --top;
    const unsigned bits = unsigned(top) * 64 + 64 - unsigned(__builtin_clzll(magnitude[size_t(top)]));
    Word significand;
    if (bits <= 53) {
        significand = magnitude[0] << (53 - bits);
    } else {
        const unsigned shift = bits - 53;
        const unsigned limb = shift >> 6, offset = shift & 63;
        significand = magnitude[limb] >> offset;
        if (offset && limb < unsigned(top))
            significand |= magnitude[limb + 1] << (64 - offset);
        const bool halfway = bit_at(magnitude.data(), shift - 1);
        if (halfway && ((significand & 1) || bits_below(magnitude.data(), shift - 1)))
            ++significand;
    }
    int64_t exponent = int64_t(base) + bits;
    if (significand == (Word(1) << 53)) {
        significand >>= 1;
        ++exponent;
    }
    double mantissa = std::ldexp(double(significand), -53);
    return {sign ? -mantissa : mantissa, exponent};
}
} // namespace detail

// One chain's scratch, independent of sample count. Call reset() when reusing
// it for the next chain. With width == 0 only the weight sum is accumulated.
// add(), reset(), and finish() perform no heap allocations on valid input.
// Backing capacity: 68 limbs per sign, sufficient for every finite binary64
// product and up to SIZE_MAX input records, even after complete cancellation.
class Reducer {
    detail::Small weight_;
    detail::Wide weight_wide_;
    std::vector<detail::Small> columns_;
    std::vector<detail::Wide> wide_;

public:
    explicit Reducer(size_t width) : columns_(width), wide_(width) {}

    size_t width() const noexcept { return columns_.size(); }

    void reset() noexcept {
        weight_ = detail::Small{};
        for (auto &column : columns_)
            column = detail::Small{};
        // Old backing data is inaccessible until promote(), which clears it.
    }

    void add(double weight, const double *values) {
        if (weight == 0.0)
            return; // zero-weight NaN/Inf observations are deliberately ignored
        const auto w = detail::parts(weight);
        if (w.negative)
            throw std::domain_error("negative weight in exact first-moment reduction");
        detail::add(weight_, weight_wide_, w.significand, w.exponent, false);
        for (size_t k = 0; k < columns_.size(); ++k) {
            const double value = values[k];
            if (value == 0.0)
                continue;
            const auto y = detail::parts(value);
            detail::add(columns_[k], wide_[k],
                        detail::Product(w.significand) * y.significand,
                        w.exponent + y.exponent, y.negative);
        }
    }

    void finish(double &wm, int64_t &we, double *ym, int64_t *ye, double *means) const {
        const Pair w = detail::rounded(weight_, weight_wide_);
        wm = w.m;
        we = w.e;
        for (size_t k = 0; k < columns_.size(); ++k) {
            const Pair y = detail::rounded(columns_[k], wide_[k]);
            if (ym) {
                ym[k] = y.m;
                ye[k] = y.e;
            }
            if (means)
                means[k] = mean(y, w);
        }
    }
};

// SIMD-friendly compensated dots, with an error certificate for EACH result.
// Failed certificates are recomputed by the exact integer accumulator above.
// Construct one workspace for a column tile and reuse it for all chains.
// weights[i * weight_step], values[i * row_step + k] describe a chain tile.
class CertifiedBatch {
    std::vector<double> sums_, residuals_, largest_;
    Reducer weight_sum_{0};
    detail::Small fallback_;
    detail::Wide fallback_wide_;

    Pair exact_column(size_t count, const double *weights, size_t weight_step,
                      const double *values, size_t row_step, size_t column) {
        fallback_ = detail::Small{};
        for (size_t i = 0; i < count; ++i) {
            const double weight = weights[i * weight_step];
            if (weight == 0.0)
                continue;
            const double value = values[i * row_step + column];
            if (value == 0.0)
                continue;
            const auto w = detail::parts(weight), y = detail::parts(value);
            detail::add(fallback_, fallback_wide_,
                        detail::Product(w.significand) * y.significand,
                        w.exponent + y.exponent, y.negative);
        }
        return detail::rounded(fallback_, fallback_wide_);
    }

public:
    explicit CertifiedBatch(size_t width)
        : sums_(width), residuals_(width), largest_(width) {}

    size_t width() const noexcept { return sums_.size(); }

    void reduce(size_t count, const double *weights, size_t weight_step,
                const double *values, size_t row_step,
                double &wm, int64_t &we, double *ym, int64_t *ye, double *means) {
        constexpr double lower = 0x1p-400, upper = 0x1p400;
        weight_sum_.reset();
        double largest_weight = 0.0;
        bool ordinary = count <= (uint64_t(1) << 32);
        for (size_t i = 0; i < count; ++i) {
            const double w = weights[i * weight_step];
            weight_sum_.add(w, nullptr); // validates finite nonnegative weights
            if (w != 0.0) {
                ordinary = ordinary && w >= lower && w <= upper;
                if (w > largest_weight)
                    largest_weight = w;
            }
        }
        weight_sum_.finish(wm, we, nullptr, nullptr, nullptr);
        const Pair weight{wm, we};
        const size_t columns = width();
        if (ordinary && largest_weight != 0.0) {
            double *__restrict sums = sums_.data();
            double *__restrict residuals = residuals_.data();
            double *__restrict largest = largest_.data();
            for (size_t k = 0; k < columns; ++k) {
                sums[k] = residuals[k] = largest[k] = 0.0;
            }
            for (size_t i = 0; i < count; ++i) {
                const double w = weights[i * weight_step];
                if (w == 0.0)
                    continue;
                const double *row = values + i * row_step;
                for (size_t k = 0; k < columns; ++k) {
                    const double magnitude = std::abs(row[k]);
                    const bool valid = magnitude == 0.0 || (magnitude >= lower && magnitude <= upper);
                    // Mark this column for exact replay before an exceptional
                    // operand could overflow, underflow or enter the FMA.
                    const double y = valid ? row[k] : 0.0;
                    const double bound = valid ? magnitude : std::numeric_limits<double>::infinity();
                    largest[k] = std::max(largest[k], bound);
                    const double p = w * y;
                    const double t = sums[k] + p;
                    const double z = t - sums[k];
                    const double sum_error = (sums[k] - (t - z)) + (p - z);
                    const double product_error = std::fma(w, y, -p);
                    residuals[k] += sum_error + product_error;
                    sums[k] = t;
                }
            }
        }

        unsigned count_bits = 0;
        for (size_t n = count ? count - 1 : 0; n; n >>= 1)
            ++count_bits; // ceil(log2(count))
        int weight_exponent = 0;
        std::frexp(largest_weight, &weight_exponent);
        for (size_t k = 0; k < columns; ++k) {
            Pair result{0.0, 0};
            bool certified = largest_weight == 0.0;
            if (ordinary && !certified) {
                const double s = sums_[k], r = residuals_[k];
                const double hi = s + r, z = hi - s;
                const double lo = (s - (hi - z)) + (r - z);
                if (largest_[k] <= upper) {
                    if (largest_[k] == 0.0) {
                        certified = true;
                    } else if (hi != 0.0) {
                        // u=2^-53, n<=2^32, P bounds each exact product.
                        // |running sum| < 2*n*P; TwoSum errors <=2*u*n*P,
                        // TwoProduct errors <=u*P. Residual accumulation has
                        // error <=gamma_(2n)*3*u*n^2*P <16*u^2*n^3*P.
                        // E bounds P by 2^E; n<=2^count_bits. All operands in
                        // [2^-400,2^400] lie on a product lattice >=2^-904;
                        // neither error-free transform can underflow/overflow.
                        int value_exponent;
                        std::frexp(largest_[k], &value_exponent);
                        const int bound_exponent = weight_exponent + value_exponent
                                                 + 3 * int(count_bits) - 102;
                        const double error = std::ldexp(1.0, bound_exponent);
                        int exponent;
                        const double mantissa = std::frexp(hi, &exponent);
                        const double half_ulp = std::ldexp(1.0, exponent - 54);
                        const double below = mantissa == .5 ? .5 * half_ulp : half_ulp;
                        const double above = mantissa == -.5 ? .5 * half_ulp : half_ulp;
                        // Strict comparisons are safe even if lo +/- error
                        // rounds: a rounded value inside an exactly represented
                        // boundary implies the exact value is inside it too.
                        certified = lo - error > -below && lo + error < above;
                        if (certified)
                            result = {mantissa, exponent};
                    }
                }
            }
            if (!certified)
                result = exact_column(count, weights, weight_step, values, row_step, k);
            if (ym) {
                ym[k] = result.m;
                ye[k] = result.e;
            }
            if (means)
                means[k] = mean(result, weight);
        }
    }
};

} // namespace xf
} // namespace dq

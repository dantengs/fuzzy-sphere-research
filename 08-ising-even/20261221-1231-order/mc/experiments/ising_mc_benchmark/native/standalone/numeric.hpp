#pragma once

#include <algorithm>
#include <charconv>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace standalone {

inline void require(bool ok) {
    if (!ok)
        throw std::invalid_argument("Invalid standalone input or arithmetic");
}

// Use shortest round-tripping scientific digits, then place the decimal point
// as Python repr would. C++17's default to_chars chooses a different cutoff.
inline std::string number(double value) {
    require(std::isfinite(value));
    if (value == 0)
        return std::signbit(value) ? "-0.0" : "0.0";

    char buffer[32];
    const auto end = std::to_chars(buffer, buffer + sizeof(buffer), value,
                                   std::chars_format::scientific);
    require(end.ec == std::errc{});
    const auto marker = std::find(buffer, end.ptr, 'e');
    require(end.ptr - marker >= 4);
    int exponent = 0;
    const auto parsed = std::from_chars(marker + 2, end.ptr, exponent);
    require(parsed.ec == std::errc{} && parsed.ptr == end.ptr);
    if (marker[1] == '-')
        exponent = -exponent;
    if (exponent < -4 || exponent >= 16)
        return {buffer, end.ptr};

    std::string out = value < 0 ? "-" : "";
    const int point = exponent + 1;
    if (point <= 0) {
        out += "0.";
        out.append(-point, '0');
    }
    int digits = 0;
    for (auto p = buffer + (value < 0); p != marker; ++p) {
        if (*p == '.')
            continue;
        if (digits && digits == point)
            out += '.';
        out += *p;
        ++digits;
    }
    if (digits <= point) {
        out.append(point - digits, '0');
        out += ".0";
    }
    return out;
}

// FastTwoSum gives the exact residual of a binary64 addition. Strict
// arithmetic and a magnitude-ordered pair are essential here.
struct Addition {
    double rounded;
    double residual;
};

inline Addition two_sum(double a, double b) {
    if (std::abs(b) > std::abs(a))
        std::swap(a, b);
    const double s = a + b;
    require(std::isfinite(s));
    return {s, b - (s - a)};
}

// Accumulate a non-overlapping expansion. Collapse from the most significant
// end, using the next residual's sign to break a remaining halfway case.
inline double fsum(const std::vector<double>& values) {
    std::vector<double> parts, updated;
    parts.reserve(32);
    updated.reserve(32);
    for (double term : values) {
        require(std::isfinite(term));
        updated.clear();
        for (double piece : parts) {
            const auto step = two_sum(term, piece);
            if (step.residual != 0)
                updated.push_back(step.residual);
            term = step.rounded;
        }
        if (term != 0)
            updated.push_back(term);
        parts.swap(updated);
    }
    double result = 0;
    while (!parts.empty()) {
        const auto step = two_sum(result, parts.back());
        parts.pop_back();
        result = step.rounded;
        if (step.residual == 0)
            continue;
        if (!parts.empty() && std::signbit(parts.back()) == std::signbit(step.residual)) {
            const auto neighbor = std::nextafter(result, std::copysign(INFINITY, step.residual));
            if (neighbor - result == 2 * step.residual)
                result = neighbor;
        }
        break;
    }
    return result;
}

}  // namespace standalone

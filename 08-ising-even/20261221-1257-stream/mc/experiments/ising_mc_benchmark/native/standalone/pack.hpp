#pragma once

#include "engine.hpp"

#include <openssl/sha.h>

#include <cstring>
#include <string_view>

namespace standalone {

using Text = std::string_view;

// The input checksum detects damage. Approval separately binds the digest
// of the *entire* file to the independently checked model and seed snapshot.
inline Text body(Text file) {
    constexpr std::size_t trailer = 7 + 2 * SHA256_DIGEST_LENGTH + 1;
    require(file.size() > trailer);
    const auto data = file.substr(0, file.size() - trailer);
    const auto tag = file.substr(data.size());
    require(data.back() == '\n' && tag.substr(0, 7) == "sha256 " && tag.back() == '\n');
    unsigned char digest[SHA256_DIGEST_LENGTH];
    require(SHA256(reinterpret_cast<const unsigned char*>(data.data()),
                   data.size(), digest) != nullptr);
    constexpr char hex[] = "0123456789abcdef";
    for (std::size_t j = 0; j < sizeof(digest); ++j) {
        require(tag[7 + 2 * j] == hex[digest[j] >> 4]);
        require(tag[8 + 2 * j] == hex[digest[j] & 15]);
    }
    return data;
}

inline std::uint64_t hex_word(Text token, std::size_t width = 16) {
    require(token.size() == width && std::all_of(token.begin(), token.end(), [](char c) {
        return ('0' <= c && c <= '9') || ('a' <= c && c <= 'f');
    }));
    std::uint64_t x;
    const auto r = std::from_chars(token.data(), token.data() + token.size(), x, 16);
    require(r.ec == std::errc{} && r.ptr == token.data() + token.size());
    return x;
}

inline int decimal(Text token) {
    require(!token.empty() && token.front() >= '0' && token.front() <= '9');
    require(token.size() == 1 || token.front() != '0');
    int x;
    const auto r = std::from_chars(token.data(), token.data() + token.size(), x);
    require(r.ec == std::errc{} && r.ptr == token.data() + token.size());
    return x;
}

struct Reader {
    Text rest;

    Text line() {
        const auto stop = rest.find('\n');
        require(stop != Text::npos && stop != 0);
        const auto value = rest.substr(0, stop);
        rest.remove_prefix(stop + 1);
        return value;
    }

    template<std::size_t Count>
    std::array<Text, Count> fields() {
        Text row = line();
        std::array<Text, Count> result;
        for (std::size_t i = 0; i < Count; ++i) {
            const auto end = row.find(' ');
            require(!row.empty() && end != 0 && (end == Text::npos) == (i + 1 == Count));
            result[i] = row.substr(0, end);
            if (end != Text::npos)
                row.remove_prefix(end + 1);
        }
        return result;
    }

    template<std::size_t Count>
    std::array<double, Count> floats() {
        const auto items = fields<Count>();
        std::array<double, Count> result;
        for (std::size_t i = 0; i < Count; ++i) {
            const auto bits = hex_word(items[i]);
            static_assert(sizeof(double) == sizeof(bits));
            std::memcpy(&result[i], &bits, sizeof(bits));
            require(std::isfinite(result[i]));
        }
        return result;
    }

    std::string python_version() {
        const auto token = line();
        require(token.size() % 2 == 0);
        std::string version;
        for (std::size_t i = 0; i < token.size(); i += 2) {
            const auto c = hex_word(token.substr(i, 2), 2);
            require((c >= 32 && c <= 126) || c == '\n' || c == '\r' || c == '\t');
            version += static_cast<char>(c);
        }
        require(version.rfind("3.9.25 ", 0) == 0);
        return version;
    }
};

template<std::size_t N>
struct Trial {
    int slot, power;
    State initial;
    double rate, shift, factor;
    std::array<double, N * N> H;
    ising::Kernel<N> kernel;
};

// This option admits only the two named pilot contracts. The independent
// pack validator also checks the physical contractions, exact dyadic power
// and rate, and all PCG state words against freshly constructed inputs.
template<std::size_t N>
struct Pilot {
    static_assert(N == 3 || N == 4);
    static constexpr int stream = N == 4 ? 301 : 401;
    static constexpr int layers = 20, discard = 64, keep = 512;
    static constexpr double beta = 0.5, dt = 0.025;
    static constexpr double h = 3.160, v0 = 9.5, v1 = 2.0;

    std::string python;
    std::array<Trial<N>, N == 4 ? 2 : 1> trials;

    static void verify(const Trial<N>& trial) {
        const auto& H = trial.H;
        const auto& k = trial.kernel;
        require(std::isnormal(trial.rate) && trial.rate > 0);
        require(std::isnormal(trial.rate * dt) && trial.initial.inc_lo % 2 == 1);
        require(trial.power > 0 && (trial.power & (trial.power - 1)) == 0);
        require(std::isnormal(trial.factor) && trial.factor > 0);
        require(trial.factor == std::exp(beta * (trial.rate - trial.shift)));
        double shift = H[0], norm = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            shift = std::max(shift, H[i * N + i]);
            require(i + 1 == N ? k.t[i] == 0 : k.t[i] > 0);
            norm += k.t[i] * k.t[i];
            double insertion = 0.0;
            bool connected = false;
            for (std::size_t j = 0; j < N; ++j) {
                const auto x = H[i * N + j];
                require(x == H[j * N + i]);
                if (i != j)
                    require((i + 1 == j || j + 1 == i) ? x < 0 : x == 0);
                const double g = (i == j ? trial.shift : 0.0) - x;
                const auto r = k.R[i * N + j];
                require(g >= 0 && r == g / trial.rate && (g > 0) == (r > 0));
                connected = connected || (r > 0 && j + 1 < N);
                insertion += x * k.t[j];
            }
            require(connected && k.c[i] == insertion);
        }
        require(shift == trial.shift && std::abs(norm - 1.0) <= 1e-14 && k.c.back() != 0);
    }

    explicit Pilot(Text file) {
        require(std::fegetround() == FE_TONEAREST);
        Reader input{body(file)};
        require(input.line() == "ISING-MC-STANDALONE-1");
        require(input.line() == (N == 4 ? "boundary pilot" : "vector pilot"));
        require(input.line() == "3.9.25 2.0.2");
        python = input.python_version();
        const auto config = input.fields<4>();
        require(decimal(config[0]) == stream && decimal(config[1]) == discard &&
                decimal(config[2]) == keep && decimal(config[3]) == layers);
        require(input.floats<5>() == std::array<double, 5>{beta, dt, h, v0, v1});

        int expected_slot = N == 4 ? 0 : 2;
        for (auto& trial : trials) {
            const auto seed = input.fields<4>();
            trial.slot = decimal(seed[2]);
            trial.power = decimal(seed[3]);
            require(seed[0] == "20261221" && decimal(seed[1]) == stream &&
                    trial.slot == expected_slot++);
            const auto rng = input.fields<6>();
            require(rng[4] == "0" && rng[5] == "0");
            trial.initial = {hex_word(rng[0]), hex_word(rng[1]),
                             hex_word(rng[2]), hex_word(rng[3]), false, 0};
            const auto scalars = input.floats<3>();
            trial.rate = scalars[0];
            trial.shift = scalars[1];
            trial.factor = scalars[2];
            trial.H = input.floats<N * N>();
            trial.kernel.t = input.floats<N>();
            trial.kernel.R = input.floats<N * N>();
            trial.kernel.c = input.floats<N>();
            verify(trial);
        }
        require(input.rest.empty());
    }
};

}  // namespace standalone

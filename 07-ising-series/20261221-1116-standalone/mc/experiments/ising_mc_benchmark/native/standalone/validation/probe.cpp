// Synthetic adapter for the exact same header and compiler flags as the CLI.
// All input and output stay in the private G1 directory.
#include "engine.hpp"

#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::uint64_t bits(double value) {
    std::uint64_t raw;
    std::memcpy(&raw, &value, sizeof raw);
    return raw;
}

double number_in() {
    std::uint64_t raw;
    std::cin >> raw;
    double value;
    std::memcpy(&value, &raw, sizeof value);
    return value;
}

void show(std::uint64_t value, const standalone::State& s) {
    std::cout << value << ' ' << s.state_hi << ' ' << s.state_lo << ' '
              << s.inc_hi << ' ' << s.inc_lo << ' ' << s.has_uint32
              << ' ' << s.uinteger << '\n';
}

// One valid grouped insertion, then a damaged order, an overflowing
// insertion or a failed write. Never allow an implicit third draw.
struct Script {
    int kind, orders = 0, labels = 0;
    std::int64_t poisson(double lam) {
        if (lam != 0.5 || orders >= 40 || labels != orders / 20)
            throw std::logic_error("unexpected draw");
        ++orders;
        if (kind == 0 && orders == 40) return -1;
        return orders == 1 ? 1 : 0;
    }
    std::uint64_t label(std::uint64_t groups) {
        ++labels;
        if (orders != 20 * labels) throw std::logic_error("unexpected label");
        return labels == 1 ? groups - 1 : 0;
    }
};

template<std::size_t N>
void faults(int kind) {
    ising::Kernel<N> kernel{};
    kernel.R.fill(0.25);
    kernel.t.fill(1.0);
    kernel.t[0] = 2.0;
    kernel.t[N - 1] = 0.0;
    kernel.c.fill(-1.0);
    kernel.c[N - 1] = 2.0;
    if (kind == 1) kernel.c[0] = std::numeric_limits<double>::max();
    Script rng{kind};
    std::vector<std::string> rows;
    auto sink = [&](const std::string& row) {
        rows.push_back(row);
        if (kind == 2 && rows.size() == 2) throw std::runtime_error("sink");
    };
    bool failed = false;
    try {
        (void)standalone::sample(kernel, rng, 0.5, 20, 64, 512, sink);
    } catch (const std::exception&) {
        failed = true;
    } catch (const ising::NumericalError&) {
        failed = true;
    }
    if (!failed || rng.orders != 40 || rng.labels != 2 || rows.size() != 2)
        throw std::logic_error("partial evidence");
    std::cout << rows[0] << rows[1];
}

void run() {
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    std::optional<standalone::Pcg64> rng;
    std::size_t count;
    std::cin >> count;
    for (std::size_t i = 0; i < count; ++i) {
        char op;
        std::cin >> op;
        if (op == 'I') {
            standalone::State s{};
            std::cin >> s.state_hi >> s.state_lo >> s.inc_hi >> s.inc_lo
                     >> s.has_uint32 >> s.uinteger;
            rng.emplace(s);
            show(0, rng->state());
        } else if (op == 'N' || op == 'S') {
            std::size_t n = 1;
            if (op == 'S') std::cin >> n;
            std::vector<double> values(n);
            for (double& x : values) x = number_in();
            try {
                if (op == 'N') std::cout << standalone::number(values[0]);
                else std::cout << bits(standalone::fsum(values));
            } catch (const std::exception&) {
                std::cout << "reject";
            } catch (const ising::NumericalError&) {
                std::cout << "reject";
            }
            std::cout << '\n';
        } else {
            std::uint64_t word;
            if (op == 'W') word = rng.value().u64();
            else if (op == 'V') word = rng.value().u32();
            else if (op == 'F') word = bits(rng.value().uniform());
            else if (op == 'P')
                word = static_cast<std::uint64_t>(rng.value().poisson(number_in()));
            else if (op == 'L') {
                std::uint64_t groups;
                std::cin >> groups;
                word = rng.value().label(groups);
            } else throw std::logic_error("invalid command");
            show(word, rng.value().state());
        }
    }
    for (int kind = 0; kind < 3; ++kind) {
        faults<3>(kind);
        faults<4>(kind);
    }
}
}  // namespace

int main() {
    try {
        run();
        return std::cout.good() ? 0 : 1;
    } catch (...) {
        return 2;
    }
}

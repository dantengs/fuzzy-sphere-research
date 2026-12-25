#include "pack.hpp"

#include <cerrno>
#include <filesystem>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace standalone {
namespace fs = std::filesystem;

// Keep every completed and partial output on failure. Never reopen a file
// for append or mix buffered text streams with descriptor writes.
class File {
    int fd;

public:
    File(const fs::path& path, int flags)
        : fd(::open(path.c_str(), flags | O_CLOEXEC | O_NOFOLLOW, 0600)) {
        require(fd >= 0);
    }
    File(const File&) = delete;
    ~File() {
        if (fd >= 0)
            ::close(fd);
    }

    void finish() {
        const auto open_fd = fd;
        fd = -1;
        require(::close(open_fd) == 0);
    }

    std::string read_pack() {
        struct stat st{};
        require(::fstat(fd, &st) == 0 && S_ISREG(st.st_mode));
        require(st.st_size > 0 && st.st_size <= 65536);
        std::string data(st.st_size + 1, '\0');
        std::size_t offset = 0;
        while (offset < data.size()) {
            const auto n = ::read(fd, data.data() + offset, data.size() - offset);
            if (n < 0 && errno == EINTR)
                continue;
            require(n >= 0);
            if (!n)
                break;
            offset += n;
        }
        require(offset + 1 == data.size());
        data.resize(offset);
        finish();
        return data;
    }

    void write(const std::string& line) const {
        ssize_t n;
        do {
            n = ::write(fd, line.data(), line.size());
        } while (n < 0 && errno == EINTR);
        require(n == static_cast<ssize_t>(line.size()));
    }
};

#ifndef ISING_PACK_CHECK_ONLY
constexpr int fresh = O_WRONLY | O_CREAT | O_EXCL;

// Values are either source-controlled literals or the validated ASCII
// preparation version. Preserve the exact insertion order of the v1 schema.
std::string json_string(Text text) {
    std::string s = "\"";
    for (char c : text) {
        switch (c) {
        case '"': s += "\\\""; break;
        case '\\': s += "\\\\"; break;
        case '\n': s += "\\n"; break;
        case '\r': s += "\\r"; break;
        case '\t': s += "\\t"; break;
        default: s += c;
        }
    }
    return s + '"';
}

struct Json {
    std::string content = "{";

    void add(const std::string& key, const std::string& encoded) {
        if (content.size() != 1)
            content += ',';
        content += '"' + key + "\":" + encoded;
    }

    std::string finish() const { return content + '}'; }
};

template<std::size_t Count>
std::string floats(const std::array<double, Count>& values, std::size_t columns = 0) {
    std::string text = "[";
    for (std::size_t i = 0; i < Count; ++i) {
        if (i)
            text += ',';
        if (columns && i % columns == 0)
            text += '[';
        text += number(values[i]);
        if (columns && (i + 1) % columns == 0)
            text += ']';
    }
    return text + ']';
}

template<std::size_t N>
double run_trial(const Trial<N>& t, const fs::path& root, Json& summary) {
    using P = Pilot<N>;
    const std::string name = N == 3 ? "vector" : (t.slot == 0 ? "even" : "odd");
    Pcg64 rng(t.initial);
    File out(root / (name + ".jsonl"), fresh);
    const auto m = sample(t.kernel, rng, t.rate * P::dt, P::layers, P::discard,
                          P::keep, [&](const std::string& line) { out.write(line); });
    out.finish();

    require(m.den.size() == P::keep && m.num.size() == P::keep);
    const double d = fsum(m.den) / P::keep;
    const double total = fsum(m.num);
    const double k = total / P::keep;
    const double z = t.factor * d;
    require(d > 0 && std::isnormal(d) && z > 0 && std::isnormal(z));
    const double absolute_k = t.factor * k;
    const double energy = k / d;
    for (const double x : {k, absolute_k, energy})
        require(x == 0 || std::isnormal(x));
    if (N == 3)
        require(total == 0 || (std::isnormal(total) && k != 0));
    require(k == 0 || (absolute_k != 0 && energy != 0));

    Json j;
    j.add("seed", "[20261221," + std::to_string(P::stream) + "," +
                  std::to_string(t.slot) + "]");
    j.add("parity", t.slot == 0 ? "1" : "-1");
    if (N == 3) {
        j.add("L", "1");
        j.add("M", "0");
    }
    j.add("layers", std::to_string(P::layers));
    j.add("H", floats(t.H, N));
    j.add("trial", floats(t.kernel.t));
    j.add("rate", number(t.rate));
    j.add("shift", number(t.shift));
    j.add("block_power", std::to_string(t.power));
    j.add("absolute_prefactor", number(t.factor));
    j.add("D_reduced", number(d));
    j.add("K_reduced", number(k));
    j.add("Z", number(z));
    j.add("K", number(absolute_k));
    j.add("E", number(energy));
    summary.add(name, j.finish());
    return energy;
}

template<std::size_t N>
void run(const Pilot<N>& pack, const fs::path& root) {
    using P = Pilot<N>;
    Json j;
    j.add("method", json_string(N == 4 ? "boundary-v1" : "vector-v1"));
    j.add("stage", json_string("pilot"));
    j.add("stream", std::to_string(P::stream));
    j.add("N", "5");
    j.add("Ne", "5");
    j.add("h", number(P::h));
    j.add("V0", number(P::v0));
    j.add("V1", number(P::v1));
    j.add("beta", number(P::beta));
    j.add("dt", number(P::dt));
    j.add("discard", std::to_string(P::discard));
    j.add("keep", std::to_string(P::keep));
    j.add("rng", json_string("PCG64"));
    // Compatibility fields describe the tools used to prepare this pack.
    j.add("python", json_string(pack.python));
    j.add("numpy", json_string("2.0.2"));
    j.add("raw_moments", json_string("reduced"));
    j.add("summary_Z_K", json_string("absolute"));
    j.add("columns", R"(["index","orders","left","right","label","D","K"])");

    const double first = run_trial(pack.trials[0], root, j);
    if constexpr (N == 4) {
        const double odd = run_trial(pack.trials[1], root, j);
        j.add("gap", number(odd - first));
    }
    File out(root / "summary.json", fresh);
    out.write(j.finish() + '\n');
    out.finish();
}
#endif

template<std::size_t N>
int launch(const char* source, const char* destination) {
    int status = 3;
    try {
        const fs::path path(source);
        require(path.is_absolute());
        File input(path, O_RDONLY | O_NONBLOCK);
        const Pilot<N> pack(input.read_pack());

        status = 4;
        const fs::path root(destination);
        require(root.is_absolute() && fs::is_directory(root.parent_path()));
        struct stat st{};
        require(::lstat(root.c_str(), &st) == -1 && errno == ENOENT);
#ifndef ISING_PACK_CHECK_ONLY
        require(::mkdir(root.c_str(), 0700) == 0);
        status = 5;
        run(pack, root);
#endif
        return 0;
    } catch (...) {
        return status;
    }
}

}  // namespace standalone

int main(int argc, char** argv) {
    using namespace standalone;
    if (argc != 5 || Text(argv[2]) != "pilot")
        return 2;
    if (Text(argv[1]) == "boundary")
        return launch<4>(argv[3], argv[4]);
    if (Text(argv[1]) == "vector")
        return launch<3>(argv[3], argv[4]);
    return 2;
}

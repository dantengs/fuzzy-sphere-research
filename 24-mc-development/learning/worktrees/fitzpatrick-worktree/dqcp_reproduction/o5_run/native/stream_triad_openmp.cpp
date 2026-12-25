#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <set>
#include <string>
#include <vector>

#include <omp.h>
#include <sched.h>

namespace {

long long parse_positive(const char* text, const char* name) {
    char* end = nullptr;
    errno = 0;
    const long long value = std::strtoll(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || value <= 0) {
        std::fprintf(stderr, "%s must be a positive integer\n", name);
        std::exit(2);
    }
    return value;
}

int socket_for_cpu(const int cpu) {
    std::ifstream input("/sys/devices/system/cpu/cpu" + std::to_string(cpu) +
                        "/topology/physical_package_id");
    int socket = -1;
    input >> socket;
    return socket;
}

double median(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 6) {
        std::fprintf(stderr,
                     "usage: stream_triad_openmp THREADS ELEMENTS WARMUP REPEATS EXPECTED_SOCKETS\n");
        return 2;
    }
    const long long threads_long = parse_positive(argv[1], "THREADS");
    const std::size_t elements =
        static_cast<std::size_t>(parse_positive(argv[2], "ELEMENTS"));
    const long long warmup_long = parse_positive(argv[3], "WARMUP");
    const long long repeats_long = parse_positive(argv[4], "REPEATS");
    const long long expected_sockets_long =
        parse_positive(argv[5], "EXPECTED_SOCKETS");
    if (threads_long > std::numeric_limits<int>::max() ||
        warmup_long > std::numeric_limits<int>::max() ||
        repeats_long > std::numeric_limits<int>::max() ||
        expected_sockets_long > std::numeric_limits<int>::max()) {
        std::fprintf(stderr, "integer argument exceeds INT_MAX\n");
        return 2;
    }
    const int threads = static_cast<int>(threads_long);
    const int warmup = static_cast<int>(warmup_long);
    const int repeats = static_cast<int>(repeats_long);
    const int expected_sockets = static_cast<int>(expected_sockets_long);
    if (elements > std::numeric_limits<std::size_t>::max() / sizeof(double)) {
        std::fprintf(stderr, "ELEMENTS overflows byte count\n");
        return 2;
    }

    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    const std::size_t bytes = elements * sizeof(double);
    double *a = nullptr, *b = nullptr, *c = nullptr;
    if (posix_memalign(reinterpret_cast<void**>(&a), 64, bytes) != 0 ||
        posix_memalign(reinterpret_cast<void**>(&b), 64, bytes) != 0 ||
        posix_memalign(reinterpret_cast<void**>(&c), 64, bytes) != 0) {
        std::fprintf(stderr, "STREAM allocation failed for %zu bytes per array\n", bytes);
        std::free(a);
        std::free(b);
        std::free(c);
        return 3;
    }

    std::vector<int> cpus(static_cast<std::size_t>(threads), -1);
    std::vector<int> sockets(static_cast<std::size_t>(threads), -1);
#pragma omp parallel
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        if (nth != threads) {
#pragma omp single
            std::fprintf(stderr, "OpenMP team mismatch: got %d expected %d\n", nth, threads);
        }
        const int cpu = sched_getcpu();
        cpus[static_cast<std::size_t>(tid)] = cpu;
        sockets[static_cast<std::size_t>(tid)] = socket_for_cpu(cpu);
#pragma omp for schedule(static)
        for (std::size_t i = 0; i < elements; ++i) {
            a[i] = 1.0;
            b[i] = 2.0;
            c[i] = 0.0;
        }
    }
    std::set<int> unique_cpus(cpus.begin(), cpus.end());
    std::set<int> unique_sockets(sockets.begin(), sockets.end());
    unique_cpus.erase(-1);
    unique_sockets.erase(-1);
    for (int tid = 0; tid < threads; ++tid) {
        std::printf("stream_affinity thread=%d cpu=%d socket=%d\n", tid,
                    cpus[static_cast<std::size_t>(tid)],
                    sockets[static_cast<std::size_t>(tid)]);
    }
    std::printf("stream_affinity_summary threads=%d unique_cpus=%zu unique_sockets=%zu expected_sockets=%d\n",
                threads, unique_cpus.size(), unique_sockets.size(), expected_sockets);
    if (unique_cpus.size() != static_cast<std::size_t>(threads) ||
        unique_sockets.size() != static_cast<std::size_t>(expected_sockets)) {
        std::fprintf(stderr, "affinity contract failed\n");
        std::free(a);
        std::free(b);
        std::free(c);
        return 4;
    }

    constexpr double scalar = 3.0;
    for (int iteration = 0; iteration < warmup; ++iteration) {
#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < elements; ++i) {
            c[i] = a[i] + scalar * b[i];
        }
    }
    std::vector<double> seconds;
    seconds.reserve(static_cast<std::size_t>(repeats));
    const double counted_bytes = 3.0 * static_cast<double>(bytes);
    for (int repeat = 1; repeat <= repeats; ++repeat) {
        const double started = omp_get_wtime();
#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < elements; ++i) {
            c[i] = a[i] + scalar * b[i];
        }
        const double elapsed = omp_get_wtime() - started;
        seconds.push_back(elapsed);
        std::printf("stream_repeat=%d seconds=%.9f standard_counted_gbytes_per_second=%.9f\n",
                    repeat, elapsed, counted_bytes / elapsed / 1.0e9);
    }
    double checksum = 0.0;
#pragma omp parallel for reduction(+ : checksum) schedule(static)
    for (std::size_t i = 0; i < elements; ++i) {
        checksum += c[i];
    }
    const double median_seconds = median(seconds);
    std::printf("stream_summary elements=%zu bytes_per_array=%zu warmup=%d repeats=%d median_seconds=%.9f standard_counted_gbytes_per_second=%.9f checksum=%.17g\n",
                elements, bytes, warmup, repeats, median_seconds,
                counted_bytes / median_seconds / 1.0e9, checksum);
    std::free(a);
    std::free(b);
    std::free(c);
    return std::isfinite(checksum) ? 0 : 5;
}

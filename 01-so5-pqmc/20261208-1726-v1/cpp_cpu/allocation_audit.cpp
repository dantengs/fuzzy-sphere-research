#include <cstddef>

namespace {
thread_local std::size_t allocations = 0;
}
extern "C" std::size_t dq_allocation_count() noexcept { return allocations; }
extern "C" void *__real__Znwm(std::size_t bytes);
extern "C" void *__real__Znam(std::size_t bytes);
extern "C" void *__wrap__Znwm(std::size_t bytes) {
    ++allocations;
    return __real__Znwm(bytes);
}
extern "C" void *__wrap__Znam(std::size_t bytes) {
    ++allocations;
    return __real__Znam(bytes);
}

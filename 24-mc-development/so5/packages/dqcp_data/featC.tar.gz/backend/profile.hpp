#pragma once
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <sstream>

#ifndef DQCP_R_LOGDET
#define DQCP_R_LOGDET 1
#endif
#ifndef DQCP_R_SCREEN
#define DQCP_R_SCREEN 0
#endif
static_assert(DQCP_R_LOGDET==0 || DQCP_R_LOGDET==1, "R logdet: 0 LU, 1 triangular");
static_assert(DQCP_R_SCREEN>=0 && DQCP_R_SCREEN<=2, "R screen: 0 SVD, 1 screen, 2 shadow");

namespace dqcp {
// Scoped to sweep() by the driver. Counters include discarded attempts.
// They are never part of a checkpoint or used to select a numerical path.
struct SamplingProfile {
    double propagation_s=0, layer_guard_s=0, local_s=0, history_s=0, collective_s=0, rng_s=0;
    std::uint64_t qr_calls=0, svd_calls=0, lu_calls=0, r_logdet_calls=0;
    std::uint64_t r_screen_pass=0, r_screen_fallback=0, r_shadow_checks=0, r_shadow_mismatches=0;

    std::string json() const {
        std::ostringstream out;
        out<<std::setprecision(17)<<"{\"r_logdet_mode\":"<<DQCP_R_LOGDET
           <<",\"r_screen_mode\":"<<DQCP_R_SCREEN
           <<",\"propagation_s\":"<<propagation_s<<",\"layer_guard_s\":"<<layer_guard_s
           <<",\"local_s\":"<<local_s<<",\"history_s\":"<<history_s
           <<",\"collective_s\":"<<collective_s<<",\"rng_s\":"<<rng_s
           <<",\"qr_calls\":"<<qr_calls<<",\"svd_calls\":"<<svd_calls
           <<",\"lu_calls\":"<<lu_calls<<",\"r_logdet_calls\":"<<r_logdet_calls
           <<",\"r_screen_pass\":"<<r_screen_pass<<",\"r_screen_fallback\":"<<r_screen_fallback
           <<",\"r_shadow_checks\":"<<r_shadow_checks
           <<",\"r_shadow_mismatches\":"<<r_shadow_mismatches<<'}';
        return out.str();
    }
};

inline thread_local SamplingProfile* active_profile=nullptr;
struct SamplingScope {
    SamplingProfile* previous=active_profile;
    explicit SamplingScope(SamplingProfile& p) { active_profile=&p; }
    ~SamplingScope() { active_profile=previous; }
};

// Coarse, exclusive phases: charge a nested history only to history_s.
class PhaseTimer {
    using Clock=std::chrono::steady_clock;
    inline static thread_local double* current=nullptr;
    double* parent=current;
    Clock::time_point start;
public:
    explicit PhaseTimer(double SamplingProfile::*field) {
        if (active_profile) {
            current=&(active_profile->*field);
            start=Clock::now();
        }
    }
    ~PhaseTimer() {
        if (active_profile) {
            double dt=std::chrono::duration<double>(Clock::now()-start).count();
            *current+=dt;
            if (parent) *parent-=dt;
            current=parent;
        }
    }
};
} // namespace dqcp

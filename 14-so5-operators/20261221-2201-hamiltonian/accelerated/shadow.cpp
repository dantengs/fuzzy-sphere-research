// Test-only full CLI. Expose even a mismatch caught by the sampler's replay path.
#define main original_cli
#include "main.cpp"
#undef main

static_assert(DQCP_OVERLAP_SCREEN==2 && DQCP_R_SCREEN==2);
int main(int argc, char** argv) {
    const int rc=original_cli(argc,argv);
    const auto& audit=transport::overlap_audit;
    std::cerr<<"OVERLAP_AUDIT {\"passed\":"<<audit.passed
             <<",\"fallback\":"<<audit.fallback<<",\"checked\":"<<audit.checked
             <<",\"mismatched\":"<<audit.mismatched<<"}\n";
    if (rc!=0) return rc;
    return audit.mismatched || audit.passed!=audit.checked ? 3 : 0;
}

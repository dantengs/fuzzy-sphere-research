CXX = g++
CXXFLAGS = -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -Wall -Wextra -Werror
PLUGINS := $(wildcard plugins/*.cpp)
HEADERS := engine.h $(wildcard *.hpp plugins/*.hpp)
libdqcp_cpu.so: engine.cpp $(PLUGINS) $(HEADERS)
	$(CXX) $(CXXFLAGS) -I. -shared engine.cpp $(PLUGINS) -o $@ -ldl -lquadmath

libdqcp_cpu_audit.so: engine.cpp allocation_audit.cpp tests/triple_plugin.cpp $(PLUGINS) $(HEADERS)
	$(CXX) $(CXXFLAGS) -I. -DDQCP_AUDIT_NEW -shared engine.cpp allocation_audit.cpp tests/triple_plugin.cpp $(PLUGINS) -o $@ -Wl,--wrap=_Znwm,--wrap=_Znam -ldl -lquadmath

PYTHON ?= python3
.PHONY: audit
audit: libdqcp_cpu_audit.so
	OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 $(PYTHON) -B -m unittest -v test_cpp_parity test_operator_dsl test_high_rank_framework test_high_rank_integration test_high_rank_runner test_ope_framework test_ope_specs test_ope_integration test_stress_wick test_stress_ed test_stress_integration test_g_cal_analysis test_g_cal_runner test_strang4_fss

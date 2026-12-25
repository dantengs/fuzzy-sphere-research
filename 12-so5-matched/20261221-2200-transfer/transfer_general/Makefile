CXX ?= g++
ARCH ?= -march=x86-64-v4 -mprefer-vector-width=512
CXXFLAGS ?= -O3 -Wall -Wextra
libtg.so: kernels.cpp basis.hpp transfer.hpp operators.hpp Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(ARCH) -fopenmp -fno-fast-math -ffp-contract=off -fPIC -shared -o $@ kernels.cpp

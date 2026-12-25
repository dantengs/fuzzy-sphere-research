CXX ?= g++
CXXFLAGS := -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off

even.so: even.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

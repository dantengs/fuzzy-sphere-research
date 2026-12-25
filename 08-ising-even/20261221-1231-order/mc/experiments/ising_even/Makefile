CXX ?= g++
CXXFLAGS := -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off

.PHONY: all
all: even.so libjack.so

even.so: even.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

libjack.so: jack.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

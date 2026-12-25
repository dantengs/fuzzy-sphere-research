CXX ?= g++
CXXFLAGS ?= -O3 -march=native

libdiscrete.so: discrete.cpp Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fno-fast-math -fPIC -shared $(LDFLAGS) -o $@ $<

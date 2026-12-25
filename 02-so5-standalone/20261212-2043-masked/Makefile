CXX ?= g++
ARCH_FLAGS ?=
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra -ffp-contract=off $(ARCH_FLAGS)
LDLIBS := -lcrypto -lquadmath -ldl
OUTPUT ?= ../dqcp_data/build/dqcp_cpu
SRC := $(sort $(wildcard backend/*.cpp))
HEADERS := $(wildcard backend/*.hpp)

.PHONY: all physics spot bridge boundary fields
all: $(OUTPUT)
$(OUTPUT): $(SRC) $(HEADERS) Makefile
	mkdir -p "$(@D)"
	$(CXX) $(CXXFLAGS) $(SRC) -o "$@.tmp" $(LDLIBS)
	mv "$@.tmp" "$@"

physics: $(OUTPUT)_physics
spot: $(OUTPUT)_spot
bridge: $(OUTPUT)_bridge
boundary: $(OUTPUT)_boundary
fields: $(OUTPUT)_fields
$(OUTPUT)_fields: tests/fields.cpp backend/io.cpp $(HEADERS) Makefile
	mkdir -p "$(@D)"
	$(CXX) $(CXXFLAGS) -Ibackend $(filter %.cpp,$^) -o "$@.tmp" -lcrypto
	mv "$@.tmp" "$@"
$(OUTPUT)_physics: EXTRA_FLAGS = -Wl,--wrap=dqcp_v2_layer
$(OUTPUT)_boundary: EXTRA_FLAGS = -DDQCP_TEST_BOUNDARY
$(OUTPUT)_%: tests/%.cpp $(filter-out backend/main.cpp,$(SRC)) $(HEADERS) Makefile
	mkdir -p "$(@D)"
	$(CXX) $(CXXFLAGS) $(EXTRA_FLAGS) -Ibackend $(filter %.cpp,$^) -o "$@.tmp" $(LDLIBS)
	mv "$@.tmp" "$@"

CXX ?= c++
OUTPUT ?= libdqcp_v2_layer.so
COMPUTE_OUTPUT ?= libdqcp_v2_compute.so
ARCH_FLAGS ?=

.PHONY: all layer compute
all: layer compute
layer: $(OUTPUT)
compute: $(COMPUTE_OUTPUT)

$(COMPUTE_OUTPUT): abi.cpp transport.cpp spin.cpp blas_lapack.hpp Makefile
	@mkdir -p "$(@D)"
	@set -eu; tmp=$$(mktemp "$@.XXXXXX"); trap 'rm -f "$$tmp"' EXIT; \
	  $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ARCH_FLAGS) -O3 -std=c++17 -ffp-contract=off \
	    -fPIC -shared -Wall -Wextra abi.cpp transport.cpp spin.cpp -ldl -o "$$tmp"; \
	  chmod 755 "$$tmp"; mv -f "$$tmp" "$@"

$(OUTPUT): quadrature.cpp Makefile
	@mkdir -p "$(@D)"
	@set -eu; tmp=$$(mktemp "$@.XXXXXX"); trap 'rm -f "$$tmp"' EXIT; \
	  $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ARCH_FLAGS) -O3 -std=c++17 -ffp-contract=off \
	    -fPIC -shared -Wall -Wextra "$<" -o "$$tmp"; \
	  chmod 755 "$$tmp"; mv -f "$$tmp" "$@"

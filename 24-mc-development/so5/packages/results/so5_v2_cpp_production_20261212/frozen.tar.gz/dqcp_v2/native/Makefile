CXX ?= c++
OUTPUT ?= libdqcp_v2_layer.so
ARCH_FLAGS ?=

.PHONY: all
all: $(OUTPUT)

$(OUTPUT): quadrature.cpp Makefile
	@mkdir -p "$(@D)"
	@set -eu; tmp=$$(mktemp "$@.XXXXXX"); trap 'rm -f "$$tmp"' EXIT; \
	  $(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ARCH_FLAGS) -O3 -std=c++17 -ffp-contract=off \
	    -fPIC -shared -Wall -Wextra "$<" -o "$$tmp"; \
	  chmod 755 "$$tmp"; mv -f "$$tmp" "$@"

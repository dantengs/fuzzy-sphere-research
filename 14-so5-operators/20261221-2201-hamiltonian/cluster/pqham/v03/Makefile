# Standalone optional binaries. The v4 CLI, frontend and checkpoints are unchanged.
# make -C accelerated fast original ARCH_FLAGS=-march=znver3
# make -C accelerated combined OVERLAY=/path/to/overlap/backend ARCH_FLAGS=-march=znver3
CORE ?= ..
BUILD ?= build
ARCH_FLAGS ?=
CXX ?= g++
BACK := $(abspath $(CORE)/backend)
OUT := $(abspath $(BUILD))
SRC := $(sort $(wildcard $(BACK)/*.cpp))
CFLAGS_CORE := -std=c++17 -O3 -Wall -Wextra -ffp-contract=off $(ARCH_FLAGS)
LIBS := -lcrypto -lquadmath -ldl
LAYER := $(abspath layer.cpp)

.PHONY: fast original portable combined shadow overlap
fast portable:
	mkdir -p "$(OUT)"
	$(CXX) $(CFLAGS_CORE) $(if $(filter portable,$@),-DPQHAM_NO_SIMD) -I"$(BACK)" \
	    $(subst $(BACK)/quadrature.cpp,$(LAYER),$(SRC)) $(LIBS) -o "$(OUT)/$@.tmp"
	mv "$(OUT)/$@.tmp" "$(OUT)/$@"

original:
	$(MAKE) -B -C "$(CORE)" CXX="$(CXX)" ARCH_FLAGS="$(ARCH_FLAGS)" OUTPUT="$(OUT)/original"

# Use a private tree of symlinks so every quoted include resolves the same
# blas_lapack.hpp. The overlay may replace only these two files.
combined shadow overlap:
	@test -n "$(OVERLAY)" && test -f "$(OVERLAY)/transport.cpp" && test -f "$(OVERLAY)/blas_lapack.hpp"
	mkdir -p "$(OUT)"
	set -e; stage=$$(mktemp -d "$(OUT)/$@-src.XXXXXX"); \
	for src in $(SRC) $(wildcard $(BACK)/*.hpp); do \
	    name=$$(basename "$$src"); \
	    case "$$name" in transport.cpp|blas_lapack.hpp) src="$(abspath $(OVERLAY))/$$name";; esac; \
	    ln -s "$$src" "$$stage/$$name"; \
	done; \
	$(CXX) $(CFLAGS_CORE) -DDQCP_OVERLAP_SCREEN=$(if $(filter shadow,$@),2,1) -I"$$stage" \
	    $(foreach f,$(notdir $(SRC)),$(if $(and $(filter quadrature.cpp,$f),$(filter-out overlap,$@)),$(LAYER),$$stage/$f)) \
	    $(LIBS) -o "$(OUT)/$@.tmp"
	mv "$(OUT)/$@.tmp" "$(OUT)/$@"

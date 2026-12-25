# make -C accelerated combined ARCH_FLAGS=-march=znver3
# The optional binaries use the original v4 CLI. Use a new BUILD for another build.
CORE ?= ..
BUILD ?= build
ARCH_FLAGS ?=
CXX ?= g++
BACK := $(abspath $(CORE)/backend)
OUT := $(abspath $(BUILD))
SRC := $(sort $(notdir $(wildcard $(BACK)/*.cpp)))
CFLAGS_CORE := -std=c++17 -O3 -Wall -Wextra -ffp-contract=off $(ARCH_FLAGS)
LIBS := -lcrypto -lquadmath -ldl
SHADOW := -DDQCP_OVERLAP_SCREEN=2 -DDQCP_R_SCREEN=2 -DDQCP_OVERLAP_AUDIT
PATCH_SHA := 2826e1e654d9752ec7a5276f5e3fb7f12752b4cf75c4827ca4a35a02f5f01ed0

.PHONY: fast original portable combined shadow check-patch
fast original portable combined shadow check-patch:
	@set -eu; umask 077; \
	test -f "$(BACK)/quadrature.cpp"; \
	mkdir -p "$(OUT)"; \
	if test -e "$(OUT)/$@" || test -L "$(OUT)/$@"; then \
	    echo "Existing $@. Set BUILD to a fresh directory." >&2; exit 2; \
	fi; \
	stage=$$(mktemp -d "$(OUT)/$@-src.XXXXXX"); \
	mkdir "$$stage/backend"; \
	cp -L "$(BACK)"/*.cpp "$(BACK)"/*.hpp "$$stage/backend/"; \
	case "$@" in combined|shadow|check-patch) \
	    echo "$(PATCH_SHA)  combined.patch" | sha256sum -c -; \
	    (cd "$$stage" && sha256sum -c "$(CURDIR)/before.sha256"); \
	    patch --batch --forward --fuzz=0 -p1 -d "$$stage" < combined.patch; \
	    (cd "$$stage" && sha256sum backend/* > source.sha256);; \
	esac; \
	if test "$@" = check-patch; then exit 0; fi; \
	set --; \
	for f in $(SRC); do \
	    src="$$stage/backend/$$f"; \
	    case "$@/$$f" in \
	        shadow/main.cpp) src="$(CURDIR)/shadow.cpp";; \
	        original/quadrature.cpp) ;; \
	        */quadrature.cpp) src="$(CURDIR)/layer.cpp";; \
	    esac; \
	    set -- "$$@" "$$src"; \
	done; \
	set -x; \
	$(CXX) $(CFLAGS_CORE) $(if $(filter portable,$@),-DPQHAM_NO_SIMD) \
	    $(if $(filter shadow,$@),$(SHADOW),$(if $(filter combined,$@),-DDQCP_OVERLAP_SCREEN=1)) \
	    -I"$$stage/backend" "$$@" $(LIBS) -o "$$stage/bin"; \
	ln -T "$$stage/bin" "$(OUT)/$@"

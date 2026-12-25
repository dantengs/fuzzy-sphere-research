# Build with the selected Linux CPython interpreter and its matching headers.
PYTHON ?= python3
CXX ?= g++
PYTHON_INCLUDE ?= $(shell "$(PYTHON)" -B -E -s -c 'import sysconfig; print(sysconfig.get_path("include"))')
PYTHON_PLATINCLUDE ?= $(shell "$(PYTHON)" -B -E -s -c 'import sysconfig; print(sysconfig.get_path("platinclude"))')
EXT_SUFFIX := $(shell "$(PYTHON)" -B -E -s -c 'import sysconfig; print(sysconfig.get_config_var("EXT_SUFFIX") or "")')
ifeq ($(strip $(EXT_SUFFIX)),)
$(error Unable to determine the selected CPython extension suffix)
endif

MODULE := _ising_mc$(EXT_SUFFIX)
FLAGS := -std=c++17 -O3 -Wall -Wextra -fPIC -fvisibility=hidden \
         -fno-fast-math -ffp-contract=off -frounding-math

.PHONY: all
all: $(MODULE)

$(MODULE): module.cpp kernel.hpp Makefile
	test -r "$(PYTHON_INCLUDE)/Python.h" || { echo "Set PYTHON_INCLUDE to the matching CPython header directory" >&2; exit 1; }
	$(CXX) $(FLAGS) -I"$(PYTHON_INCLUDE)" -I"$(PYTHON_PLATINCLUDE)" -shared module.cpp -o "$@.tmp"
	mv "$@.tmp" "$@"

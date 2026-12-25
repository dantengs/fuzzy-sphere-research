# Linux C++17. Python and NumPy are build tools only.
PYTHON ?= python3
CXX ?= g++
PYTHON_INCLUDE ?= $(shell "$(PYTHON)" -B -E -s -c 'import sysconfig; print(sysconfig.get_path("include"))')
PYTHON_PLATINCLUDE ?= $(shell "$(PYTHON)" -B -E -s -c 'import sysconfig; print(sysconfig.get_path("platinclude"))')
NUMPY_ROOT := $(shell "$(PYTHON)" -B -E -s -c 'import numpy, pathlib; print(pathlib.Path(numpy.__file__).parent)')
NUMPY_INCLUDE ?= $(NUMPY_ROOT)/_core/include
NPYRANDOM ?= $(NUMPY_ROOT)/random/lib/libnpyrandom.a
NPYMATH ?= $(NUMPY_ROOT)/_core/lib/libnpymath.a
OPENSSL_INCLUDE ?= /usr/include
OPENSSL_LIBDIR ?=
PROBE_SRC ?= validation/probe.cpp
PROBE_OUT ?= validation/probe

FLAGS := -std=c++17 -O3 -Wall -Wextra -fno-fast-math -ffp-contract=off \
         -frounding-math -I. -I"$(PYTHON_INCLUDE)" -I"$(PYTHON_PLATINCLUDE)" \
         -I"$(NUMPY_INCLUDE)" -I"$(OPENSSL_INCLUDE)"
LIBS := "$(NPYRANDOM)" "$(NPYMATH)" -lm \
        $(if $(strip $(OPENSSL_LIBDIR)),-L"$(OPENSSL_LIBDIR)") -lcrypto
HEADERS := ../kernel.hpp numeric.hpp engine.hpp
SOURCES := runner.cpp pack.hpp $(HEADERS)

.PHONY: all check-tools probe
all: ising-standalone

check-tools:
	"$(PYTHON)" -B -E -s -c 'import sys, numpy; sys.exit(int(sys.version_info[:3] != (3, 9, 25) or numpy.__version__ != "2.0.2"))'
	test -r "$(PYTHON_INCLUDE)/Python.h" && test -r "$(NUMPY_INCLUDE)/numpy/random/distributions.h"
	test -r "$(NPYRANDOM)" && test -r "$(NPYMATH)"

check-pack: MODE = -DISING_PACK_CHECK_ONLY
ising-standalone check-pack: $(SOURCES) Makefile | check-tools
	$(CXX) $(FLAGS) $(MODE) runner.cpp -o "$@.tmp" $(LIBS)
	mv "$@.tmp" "$@"

probe: $(PROBE_SRC) $(HEADERS) Makefile | check-tools
	$(CXX) $(FLAGS) "$(PROBE_SRC)" -o "$(PROBE_OUT).tmp" $(LIBS)
	mv "$(PROBE_OUT).tmp" "$(PROBE_OUT)"

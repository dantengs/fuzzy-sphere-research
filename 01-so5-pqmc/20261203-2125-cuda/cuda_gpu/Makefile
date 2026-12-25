ARCH ?= sm_80
ifdef CUDA_HOME
NVCC ?= $(CUDA_HOME)/bin/nvcc
else
NVCC ?= nvcc
endif
CXXHOST ?= g++
EXTRA_NVFLAGS ?=
# Dense arithmetic may contract. Certificate arithmetic specifies its rounding
# at each operation in the device code.
NVFLAGS = -std=c++17 -O3 -arch=$(ARCH) -ccbin $(CXXHOST) --prec-div=true --prec-sqrt=true \
          -Xcompiler '-fPIC -O3 -Wall -Wextra' --cudart=shared $(EXTRA_NVFLAGS)
.PHONY: all clean
all: libdqcp_cuda.so

libdqcp_cuda.so: engine.cu engine.h $(wildcard *.cuh) Makefile
	$(NVCC) $(NVFLAGS) -shared engine.cu -o $@ -lcublas -lcurand -lcudart

clean:
	$(RM) libdqcp_cuda.so

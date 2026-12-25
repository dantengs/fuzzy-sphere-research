BACKEND ?= ../backend
OUTPUT ?= build/scalar_pairs
ARCH_FLAGS ?=
SRC = main.cpp scalar_pairs.cpp $(addprefix $(BACKEND)/,io.cpp quadrature.cpp greens.cpp transport.cpp)

$(OUTPUT): $(SRC) scalar_pairs.hpp $(wildcard $(BACKEND)/*.hpp) Makefile
	mkdir -p "$(@D)"
	$(CXX) -std=c++17 -O3 -Wall -Wextra -ffp-contract=off $(ARCH_FLAGS) -I"$(BACKEND)" $(SRC) -o "$@" -lcrypto -lquadmath -ldl

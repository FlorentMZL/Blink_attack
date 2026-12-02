# blink_attack: one executable for Blink64a and Blink64b (--variant a|b).
# ss_blink:     Schroeppel-Shamir of Section 4 on the full lists (Appendix B), Blink64a.
# verify_converse: exhaustive check of the converse of Theorem 2 (Appendix A.2).
#   make        builds ./blink_attack, ./ss_blink and ./verify_converse (OpenMP)
#   make test   runs the self-tests of both variants
#   OpenMP is required by ss_blink and verify_converse; blink_attack also builds without it
#   (make blink_attack OMP=), single-threaded. See "Requirements" in README.md.
CXX      ?= g++
# -march=native only if the compiler accepts it (not all of them do, e.g. Apple clang on arm64)
NATIVE   := $(shell $(CXX) -march=native -x c++ -E /dev/null >/dev/null 2>&1 && echo -march=native)
CXXFLAGS ?= -O3 $(NATIVE) -std=c++17 -Wall -Wno-unused-function
OMP      ?= -fopenmp

SRC  = src/main.cpp src/64a/variant.cpp src/64b/variant.cpp
DEPS = $(wildcard src/*.hpp src/*.cpp src/*/*.hpp src/*/*.cpp src/*/*.inc)

all: blink_attack ss_blink verify_converse

blink_attack: $(DEPS)
	$(CXX) $(CXXFLAGS) $(OMP) -o $@ $(SRC)

ss_blink: src/ss/ss_blink.cpp src/64a/blink.hpp src/64a/blink.cpp
	$(CXX) $(CXXFLAGS) $(OMP) -o $@ src/ss/ss_blink.cpp src/64a/blink.cpp

verify_converse: src/eqkeys/verify_converse.cpp src/64a/blink.hpp src/64a/blink.cpp
	$(CXX) $(CXXFLAGS) $(OMP) -o $@ src/eqkeys/verify_converse.cpp src/64a/blink.cpp

test: blink_attack
	./blink_attack --variant a --step selftest
	./blink_attack --variant b --step selftest

clean:
	rm -f blink_attack ss_blink verify_converse

.PHONY: all test clean

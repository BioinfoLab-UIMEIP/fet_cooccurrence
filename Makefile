# fet_cooccurrence Makefile (macOS/Linux)
# Requires: C++ compiler with OpenMP, Boost.Math headers, OpenCL headers + runtime.
# On macOS the default Apple clang has no OpenMP; use e.g. `make CXX=g++-15`.

CXX ?= g++
TARGET := fet_cooccurrence
SRC := src/fet_cooccurrence.cpp

CXXFLAGS ?= -O3 -std=c++17
WARNFLAGS := -Wall -Wextra -Wno-deprecated-declarations
OMPFLAG := -fopenmp

# Optional include/library locations (e.g. Homebrew on Intel macOS: /usr/local)
PREFIX ?= /usr/local
INCFLAGS := -I$(PREFIX)/include

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  LDFLAGS := -framework OpenCL
else
  LDFLAGS := -lOpenCL
endif

.PHONY: all clean run help

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(WARNFLAGS) $(OMPFLAG) $(INCFLAGS) -o $@ $< $(LDFLAGS)

run: $(TARGET)
	./$(TARGET) examples/example.vcf examples/example_results.tsv --biallelic-only --samples
	@echo "Wrote: examples/example_results.tsv"

clean:
	rm -f $(TARGET)

help:
	@echo "make              Build ./fet_cooccurrence"
	@echo "make run          Run on examples/example.vcf"
	@echo "make CXX=g++-15   Choose another compiler (needed on macOS)"
	@echo "make clean        Remove binary"

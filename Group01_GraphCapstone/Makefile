# Group01 Graph Capstone - build, test, benchmark
CXX      := g++
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Iinclude
HEADERS  := $(wildcard include/*.hpp)

.PHONY: all test benchmark plots clean

all: main unit_tests

main: src/main.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@

unit_tests: src/unit_tests.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@

test: unit_tests
	./unit_tests

# Task 4: run all benchmarks (5 scales x sparse/dense) and export timings to CSV
benchmark: main
	./main --benchmark --out data/benchmark_results.csv --trials 5

# Task 4: plot measured runtimes against theoretical Big-O curves (needs matplotlib, pandas)
plots:
	python3 report/plot_benchmarks.py data/benchmark_results.csv report/plots

clean:
	rm -f main unit_tests

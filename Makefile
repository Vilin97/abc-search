CXX ?= g++
CXXFLAGS ?= -O3 -march=native -Wall -Wextra
GMP_INCLUDE ?= deps/usr/include/x86_64-linux-gnu
GMP_LIBS ?= -Wl,-l:libgmp.so.10

.PHONY: engine verify-control status

engine: search

search: search.cpp methods.inc cyclotomic.inc
	$(CXX) -std=c++20 $(CXXFLAGS) -I$(GMP_INCLUDE) search.cpp $(GMP_LIBS) -o search.new
	mv search.new search

verify-control:
	.venv/bin/python verify.py --self-test

status:
	.venv/bin/python runner.py status

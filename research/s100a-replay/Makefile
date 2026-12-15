CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++20
JOBS ?= 1

.PHONY: all test audit full finish verify local-proof
all: scan recount sqcert

scan: scan.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

recount: recount.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

sqcert: sqcert.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

test: scan
	python3 driver.py test

audit: scan recount
	python3 driver.py audit

full: all
	python3 driver.py full -j $(JOBS)

finish:
	python3 driver.py finish
	python3 obstructions.py < records/cores.txt

verify:
	sha256sum -c SHA256SUMS

local-proof:
	python3 -I four.py < records/cores.txt
	python3 compare.py < records/cores.txt

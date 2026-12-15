CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++20
JOBS ?= 1

.PHONY: all test audit full finish verify local-proof review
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
	mkdir -p output
	python3 -I forced.py < records/cores.txt > output/forced.txt
	cmp records/forced.txt output/forced.txt
	python3 -I check_pairs.py
	python3 compare.py < records/cores.txt

review: verify
	mkdir -p output
	python3 -S check_records.py $(RECORD_FLAGS)
	python3 -IS connected.py > output/connected.txt
	cmp records/connected.txt output/connected.txt
	python3 -S driver.py finish
	python3 -IS forced.py < records/cores.txt > output/forced.txt
	cmp records/forced.txt output/forced.txt
	python3 -S compare.py < records/cores.txt > output/compare.txt
	cmp records/compare.txt output/compare.txt
	cat output/compare.txt
	@echo "Reviewed the witness, disconnection, records and final layouts. Full coverage requires the native searches."

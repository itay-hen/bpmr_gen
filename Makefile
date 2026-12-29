CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17
HEADERS = src/edd.h src/fermion_bits.hpp src/molecular_moves.hpp src/insertion_v20.hpp src/closed_observable.hpp

all: src/bpmr_gen

src/bpmr_gen: src/bpmr_gen.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $<

inputs:
	gunzip -k -f inputs/molecules/*.spec.gz

# comparison with exact diagonalization (needs NumPy)
test: src/bpmr_gen
	python3 tests/test_exact.py
	python3 tests/test_sectors.py

# unit tests of the divided differences and of the molecular updates (kernel_test.py needs mpmath)
test-units:
	$(CXX) $(CXXFLAGS) -UNDEBUG -Isrc -o tests/molecular_test tests/molecular_test.cpp
	$(CXX) $(CXXFLAGS) -Isrc -o tests/omega_test tests/omega_test.cpp
	$(CXX) $(CXXFLAGS) -Isrc -o tests/ddstate_test tests/ddstate_test.cpp
	$(CXX) $(CXXFLAGS) -Isrc -o tests/kernel_driver tests/kernel_driver.cpp
	./tests/molecular_test
	./tests/omega_test
	./tests/ddstate_test
	python3 tests/kernel_test.py tests/kernel_driver

clean:
	rm -f src/bpmr_gen tests/molecular_test tests/omega_test tests/ddstate_test tests/kernel_driver inputs/molecules/*.spec

.PHONY: all inputs test test-units clean

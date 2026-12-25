CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp

.PHONY: all clean

all: rbc_sim_eAD0 rbc_sim_eAD3

rbc_sim_eAD0: blood_cells_simulation_51_eAD0.0.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

rbc_sim_eAD3: blood_cells_simulation_51_eAD3.0.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f rbc_sim_eAD0 rbc_sim_eAD3

CXX      ?= g++
CXXFLAGS  = -std=c++17 -O3 -Wall -I../..

all: 1_first_steps 2_cartpole

%: %.cpp ../../DeepNeuralNetwork.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

2_cartpole: CartPole.hpp

run1: 1_first_steps
	./1_first_steps

run2: 2_cartpole
	./2_cartpole

clean:
	rm -f 1_first_steps 2_cartpole

.PHONY: all run1 run2 clean

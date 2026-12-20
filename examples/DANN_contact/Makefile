CXX      ?= g++
CXXFLAGS  = -std=c++17 -O3 -Wall -I../..

contact: contact.cpp Drum.hpp Pebble.hpp ../../DeepNeuralNetwork.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

run: contact
	./contact

clean:
	rm -f contact

.PHONY: run clean

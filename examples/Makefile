# Compile all the examples (they are not run):  make -k -j4
# Only the files known by git are compiled. The programs are in build/

CXX      ?= g++
CXXFLAGS  = -std=c++17 -O1 -I..
SOURCES   = $(shell git ls-files '*.cpp')
PROGRAMS  = $(SOURCES:%.cpp=build/%)

all: $(PROGRAMS)

build/%: %.cpp $(wildcard ../*.hpp)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf build

.PHONY: all clean

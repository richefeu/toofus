# Every example of the documentation is a file of this folder. It is compiled, run,
# and what it prints is saved in output/ in order to be shown in the document.
#
#   make -j4        compile and run what has changed
#   make figures    rebuild ../figures from the files written by the examples
#                   (needs inkscape and imagemagick)
#   make clean      remove the executables (the outputs are kept)

CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O1 -Wall
ROOT     := ../..

# These ones are compiled, but not run (they need a terminal or a window)
NOT_RUN  := term_menu gl_scene
# This one needs GLUT. Use "make GL=no" if it is not available
GL       := $(shell pkg-config --exists glut 2>/dev/null && echo yes || echo no)

ALL      := $(basename $(wildcard *.cpp))
ifneq ($(GL),yes)
ALL      := $(filter-out gl_%,$(ALL))
endif
RUN      := $(filter-out $(NOT_RUN),$(ALL))
ARGS_tclap := --name toofus -i 1 -i 2 --verbose

SVGFIGS  := laguerre geopack3d linkcells2d svgplot svgfile polarplot
PPMFIGS  := perlin gradient

.PHONY: all figures clean
all: $(RUN:%=output/%.txt) $(ALL:%=build/%)

build/gl_%: gl_%.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -I$(ROOT) $$(pkg-config --cflags glut) -fsyntax-only $< && touch $@

build/%: %.cpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -I$(ROOT) -MMD -MP -MF $@.d -o $@ $<

# The examples are run in build/run because some of them write files.
# Messages sent to std::cerr are not part of the output. The codes of the colors are removed.
output/%.txt: build/%
	@mkdir -p output build/run
	@echo "run $*"
	@(cd build/run && ../$* $(ARGS_$*) 2> $*.err) > build/$*.tmp || (cat build/run/$*.err; exit 1)
	@perl -pe 's/\e\[[0-9;?]*[A-Za-z]//g; s/.*\r(?=.)//; s/\r$$//' build/$*.tmp > $@

figures: all
	@mkdir -p ../figures
	for f in $(SVGFIGS); do inkscape --export-type=pdf --export-filename=../figures/$$f.pdf build/run/$$f.svg || exit 1; done
	for f in $(PPMFIGS); do magick build/run/$$f.ppm ../figures/$$f.png || exit 1; done

clean:
	rm -rf build

# An example is compiled again when one of the headers it uses has changed
-include $(wildcard build/*.d)

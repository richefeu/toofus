MAIN = toofus_doc
LATEX = pdflatex
LATEXFLAGS = -interaction=nonstopmode -halt-on-error

# all       the document (the outputs of the examples are already in snippets/output)
# examples  compile and run the examples again
# figures   rebuild the figures made by the examples
.PHONY: all examples figures clean distclean

all: $(MAIN).pdf

SECTIONS = $(filter-out sections/status.tex sections/header_index.tex,$(wildcard sections/*.tex))

sections/status.tex: make_index.py $(SECTIONS) $(wildcard ../*.hpp ../proximitySearch/*.hpp)
	python3 make_index.py

$(MAIN).pdf: $(MAIN).tex doofus.cls sections/status.tex $(SECTIONS) $(wildcard snippets/*.cpp snippets/output/*.txt figures/*)
	$(LATEX) $(LATEXFLAGS) $(MAIN).tex
	$(LATEX) $(LATEXFLAGS) $(MAIN).tex
	$(LATEX) $(LATEXFLAGS) $(MAIN).tex

examples:
	$(MAKE) -C snippets

figures:
	$(MAKE) -C snippets figures

clean:
	rm -f $(MAIN).aux $(MAIN).log $(MAIN).toc $(MAIN).out \
	      $(MAIN).synctex.gz $(MAIN).synctex.gz\(busy\)

distclean: clean
	rm -f $(MAIN).pdf

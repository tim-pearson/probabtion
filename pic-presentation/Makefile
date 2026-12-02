# Build the Beamer deck.   make        -> main.pdf
#                          make watch  -> rebuild on every save
#                          make clean  -> remove build files
#                          make distclean -> also remove main.pdf

MAIN   := main
SLIDES := $(wildcard slides/*.tex)
DEPS   := $(MAIN).tex preamble.tex theme.tex macros.tex $(SLIDES)

.PHONY: all watch clean distclean

all: $(MAIN).pdf

$(MAIN).pdf: $(DEPS)
	latexmk -pdf -interaction=nonstopmode -halt-on-error $(MAIN).tex

watch:
	latexmk -pdf -pvc -interaction=nonstopmode $(MAIN).tex

clean:
	latexmk -c $(MAIN).tex
	rm -f $(MAIN).nav $(MAIN).snm $(MAIN).vrb

distclean: clean
	rm -f $(MAIN).pdf

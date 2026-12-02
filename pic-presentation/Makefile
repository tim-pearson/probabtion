# Build the Beamer deck.   make           -> build/pic-method.pdf
#                          make watch     -> rebuild on every save
#                          make clean     -> remove build files, keep the pdf
#                          make distclean -> remove the whole build directory

MAIN   := main
NAME   := pic-method
OUT    := build
SLIDES := $(wildcard slides/*.tex)
DEPS   := $(MAIN).tex preamble.tex theme.tex macros.tex $(SLIDES)
LATEX  := latexmk -pdf -outdir=$(OUT) -jobname=$(NAME) -interaction=nonstopmode

.PHONY: all watch clean distclean

all: $(OUT)/$(NAME).pdf

$(OUT)/$(NAME).pdf: $(DEPS)
	$(LATEX) -halt-on-error $(MAIN).tex

watch:
	$(LATEX) -pvc $(MAIN).tex

clean:
	latexmk -c -outdir=$(OUT) -jobname=$(NAME) $(MAIN).tex
	rm -f $(OUT)/$(NAME).nav $(OUT)/$(NAME).snm $(OUT)/$(NAME).vrb

distclean:
	rm -rf $(OUT)

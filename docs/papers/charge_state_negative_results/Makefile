# Claude Generated (Dec 10, 2026): builds the figures (pgfplots, standalone) and the paper. Intermediate files go to build/.
# make        -> figure data, figures/*.pdf, main.pdf
# make clean  -> removes build/ and main.pdf
REPO ?= ../../..
FIGS := fig1_errors fig2_series fig3_terms fig4_loo fig5_charges fig6_sqe_eeq
FIGPDF := $(addprefix figures/,$(addsuffix .pdf,$(FIGS)))

all: main.pdf

figures/data/check_values.txt figures/data/constants.tex: scripts/make_figdata.py
	python3 scripts/make_figdata.py $(REPO)

figures/%.pdf: figures/%.tex figures/common.tex figures/data/check_values.txt
	mkdir -p build
	cd figures && pdflatex -interaction=nonstopmode -halt-on-error -output-directory=../build $*.tex > ../build/$*.stdout
	/bin/cp -f build/$*.pdf $@

main.pdf: main.tex refs.bib $(FIGPDF)
	mkdir -p build
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex > build/main.stdout
	cd build && BIBINPUTS=..: bibtex main > main.bibtex.stdout
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex > build/main.stdout
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex > build/main.stdout
	/bin/cp -f build/main.pdf main.pdf
	@pdfinfo main.pdf | grep Pages

clean:
	rm -rf build main.pdf

.PHONY: all clean

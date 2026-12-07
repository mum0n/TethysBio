# =============================================================================
# TethysBio manuscript build
#
#   make            build every PDF
#   make figures    regenerate all demonstration figures
#   make pdf        build TethysBio.pdf and snowcrab_ibm_research_paper.pdf
#   make html       build standalone HTML versions
#   make docx       build Word versions
#   make epub       build EPUB versions
#   make view       open TethysBio.pdf
#   make clean      remove LaTeX and pandoc intermediates
#
# Requirements: pandoc, and a LaTeX installation providing pdflatex (for the
# PDF target). Figure generation additionally needs Julia with the plotting
# dependencies (CairoMakie, JSON, NCDatasets) and writes into media/.
# =============================================================================

PAPERS      = TethysBio snowcrab_ibm_research_paper
MAIN        = TethysBio
MDS         = $(addsuffix .md,$(PAPERS))
PDFS        = $(addsuffix .pdf,$(PAPERS))
HTMLS       = $(addsuffix .html,$(PAPERS))
DOCXS       = $(addsuffix .docx,$(PAPERS))
EPUBS       = $(addsuffix .epub,$(PAPERS))
BIB         = references.bib
FIGDIR      = media
FIG_SCRIPTS = scripts/plot_seasonal_cycles.jl \
              scripts/plot_maritimes_maps.jl \
              scripts/plot_nw_atlantic_currents.jl
FIG_PROJECT ?= .

PANDOC      ?= pandoc
PDFENGINE   ?= pdflatex
JULIA       ?= julia

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE)
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

.PHONY: all figures pdf html docx epub view clean

all: pdf

# Figures are regenerated on demand so that the manuscripts never embed
# stale images. Each plotting script is idempotent and writes into media/.
figures:
	@for script in $(FIG_SCRIPTS); do \
		echo "==> $$script"; \
		$(JULIA) --project=$(FIG_PROJECT) $$script || exit $$?; \
	done

pdf: $(PDFS)
html: $(HTMLS)
docx: $(DOCXS)
epub: $(EPUBS)

$(PDFS): %.pdf: %.md $(BIB)
	$(PANDOC) $< $(PANDOC_PDF) --output=$@

$(HTMLS): %.html: %.md $(BIB)
	$(PANDOC) $< $(PANDOC_HTML) --output=$@

$(DOCXS): %.docx: %.md $(BIB)
	$(PANDOC) $< $(PANDOC_COMMON) --to=docx --output=$@

$(EPUBS): %.epub: %.md $(BIB)
	$(PANDOC) $< $(PANDOC_COMMON) --to=epub --toc --output=$@

ifeq ($(OS),Windows_NT)
view: $(MAIN).pdf
	powershell -NoProfile -Command "Start-Process '$(MAIN).pdf'"

clean:
	powershell -NoProfile -Command "Remove-Item -Force -ErrorAction SilentlyContinue *.aux, *.bbl, *.bcf, *.blg, *.log, *.run.xml, *.spl, *.toc, *.lof, *.lot, *.fls, *.fdb_latexmk"
else
view: $(MAIN).pdf
	xdg-open $(MAIN).pdf

clean:
	rm -f *.aux *.bbl *.bcf *.blg *.log *.run.xml *.spl *.toc *.lof *.lot *.fls *.fdb_latexmk
endif

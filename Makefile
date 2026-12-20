# =============================================================================
# TethysBio manuscript build
#
#   make            build every PDF
#   make figures    regenerate all demonstration figures
#   make pdf        build TethysBio.pdf and snowcrab_ibm_research_paper.pdf
#   make html       build standalone HTML versions
#   make docx       build Word versions
#   make epub       build EPUB versions
#   make agentsnowcrab          build the standalone browser dashboard
#   make agentsnowcrab-publish  publish it under agentsnowcrab/ on gh-pages
#   make r-dashboard            launch the R Shiny dashboard
#   make julia-dashboard        launch the Julia/Bonito web dashboard
#   make view       open TethysBio.pdf
#   make clean      remove LaTeX and pandoc intermediates
#
# Requirements: pandoc, and a LaTeX installation providing pdflatex (for the
# PDF target). Figure generation additionally needs Julia with the plotting
# dependencies (CairoMakie, JSON, NCDatasets) and writes into media/. The
# agentsnowcrab dashboard needs Node.js/npm, and publishing needs git access to
# the gh-pages branch of the origin remote. The R dashboard needs R with shiny;
# the Julia dashboard needs the project environment.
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

.PHONY: all figures pdf html docx epub agentsnowcrab agentsnowcrab-publish r-dashboard julia-dashboard view clean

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

# =============================================================================
# agentsnowcrab browser dashboard
# =============================================================================

AGENTSNOWCRAB_DIR  = agentsnowcrab
AGENTSNOWCRAB_HTML = $(AGENTSNOWCRAB_DIR)/index.html
GH_PAGES_BRANCH   ?= gh-pages
GH_PAGES_REMOTE   ?= origin
GH_PAGES_DIR      ?= .gh-pages

# Build the standalone HTML bundle. `npm install` runs only when the dependency
# directory is absent; `npm run build` regenerates dist/ and the root index.html.
agentsnowcrab:
	cd $(AGENTSNOWCRAB_DIR) && { test -d node_modules || npm install; } && npm run build

# Publish the standalone bundle to `gh-pages` under `agentsnowcrab/`, through a
# scratch worktree so the main working tree never leaves its current branch. The
# branch is created as an orphan on first use and then updated in place.
agentsnowcrab-publish: agentsnowcrab
	@if git ls-remote --exit-code --heads $(GH_PAGES_REMOTE) $(GH_PAGES_BRANCH) >/dev/null 2>&1; then \
	  git fetch $(GH_PAGES_REMOTE) $(GH_PAGES_BRANCH); \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  git worktree add --force --detach $(GH_PAGES_DIR) $(GH_PAGES_REMOTE)/$(GH_PAGES_BRANCH); \
	else \
	  echo "Creating orphan $(GH_PAGES_BRANCH) branch"; \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  git worktree add --force --orphan -b $(GH_PAGES_BRANCH) $(GH_PAGES_DIR); \
	fi
	@mkdir -p $(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)
	@cp $(AGENTSNOWCRAB_HTML) $(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)/index.html
	@cd $(GH_PAGES_DIR) && git add $(AGENTSNOWCRAB_DIR)/index.html && \
	  (git diff --cached --quiet || git commit -m "Publish agentsnowcrab dashboard") && \
	  git push $(GH_PAGES_REMOTE) HEAD:$(GH_PAGES_BRANCH)
	@git worktree remove --force $(GH_PAGES_DIR)

# =============================================================================
# Interactive dashboards
# =============================================================================

# R is not always on PATH; override when needed, e.g.
#   make r-dashboard RSCRIPT="C:/Program Files/R/R-4.6.2/bin/x64/Rscript.exe"
RSCRIPT          ?= Rscript
DASHBOARD_CONFIG ?= configs/snowcrab.toml

# R Shiny dashboard (agentcrabr), served on port 3840 by R/run.R.
r-dashboard:
	cd R && $(RSCRIPT) run.R

# Julia/Bonito web dashboard for the configured run.
julia-dashboard:
	$(JULIA) --project=. scripts/organism_ibm.jl --config=$(DASHBOARD_CONFIG) --html=true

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

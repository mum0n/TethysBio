# =============================================================================
# TethysBio manuscript and dashboard build
#
#   make                        build every PDF
#   make figures                regenerate all demonstration figures in media/
#   make pdf                    build TethysBio.pdf and snowcrab_ibm_research_paper.pdf
#   make html                   build standalone HTML versions
#   make docx                   build Word versions
#   make epub                   build EPUB versions
#   make test                   run the Julia test suite
#   make instantiate            instantiate the Julia project environment
#   make agentsnowcrab          build the standalone browser dashboard
#   make agentsnowcrab-publish  publish it under agentsnowcrab/ on gh-pages
#   make r-dashboard            launch the R Shiny dashboard
#   make julia-dashboard        launch the Julia/Bonito web dashboard
#   make view                   open TethysBio.pdf
#   make clean                  remove LaTeX and pandoc intermediates
#
# Requirements: pandoc, and a LaTeX installation providing lualatex (for the
# PDF target). Figure generation needs Julia with the plotting dependencies
# (CairoMakie, JSON, NCDatasets) and writes into media/ (run
# `julia --project=. scripts/run_stressor_experiment.jl` to regenerate the
# 36-year multi-stressor experiment CSVs and Figures 1-2). The agentsnowcrab
# dashboard needs Node.js/npm, and publishing needs git access to the gh-pages
# branch of the origin remote. The R dashboard needs R with shiny.
# =============================================================================

PAPER       = TethysBio
PAPERS      = TethysBio snowcrab_ibm_research_paper
MDS         = $(addsuffix .md,$(PAPERS))
PDFS        = $(addsuffix .pdf,$(PAPERS))
HTMLS       = $(addsuffix .html,$(PAPERS))
DOCXS       = $(addsuffix .docx,$(PAPERS))
EPUBS       = $(addsuffix .epub,$(PAPERS))
BIB         = references.bib
FIGDIR      = media
PROJECT    ?= .
FIG_PROJECT ?= $(PROJECT)

PANDOC     ?= pandoc
PDFENGINE  ?= lualatex
JULIA      ?= julia
RSCRIPT    ?= Rscript

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE) --listings
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

AGENTSNOWCRAB_DIR  = agentsnowcrab
AGENTSNOWCRAB_HTML = $(AGENTSNOWCRAB_DIR)/index.html
GH_PAGES_BRANCH   ?= gh-pages
GH_PAGES_REMOTE   ?= origin
GH_PAGES_DIR      ?= .gh-pages
DASHBOARD_CONFIG  ?= configs/snowcrab.toml

.PHONY: all figures pdf html docx epub test instantiate \
        agentsnowcrab agentsnowcrab-publish r-dashboard julia-dashboard view clean

all: pdf

# ---- Figures and documents --------------------------------------------------

# Figures are regenerated on demand so that the manuscripts never embed
# stale images. Each plotting script is idempotent and writes into media/.
figures:
	$(JULIA) --project=$(FIG_PROJECT) scripts/plot_seasonal_cycles.jl
	$(JULIA) --project=$(FIG_PROJECT) scripts/plot_maritimes_maps.jl
	$(JULIA) --project=$(FIG_PROJECT) scripts/plot_nw_atlantic_currents.jl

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

# ---- Environment and tests --------------------------------------------------

instantiate:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.instantiate()"

test:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.test()"

# ---- Dashboards -------------------------------------------------------------

# Build the standalone HTML bundle. `npm install` runs only when the dependency
# directory is absent; `npm run build` regenerates dist/ and the root index.html.
ifeq ($(OS),Windows_NT)
agentsnowcrab:
	powershell -NoProfile -Command "Set-Location '$(AGENTSNOWCRAB_DIR)'; if (-not (Test-Path 'node_modules')) { npm install; if ($$LASTEXITCODE -ne 0) { exit $$LASTEXITCODE } }; npm run build; exit $$LASTEXITCODE"

# Publish the standalone `agentsnowcrab/index.html` bundle under `agentsnowcrab/` on `gh-pages`.
# Does not invoke npm; run `make agentsnowcrab` first if `src/` changed.
agentsnowcrab-publish:
	powershell -NoProfile -Command "$$ErrorActionPreference = 'Stop'; if (-not (Test-Path '$(AGENTSNOWCRAB_HTML)')) { throw 'Missing $(AGENTSNOWCRAB_HTML); run make agentsnowcrab first.' }; git ls-remote --exit-code --heads '$(GH_PAGES_REMOTE)' '$(GH_PAGES_BRANCH)' *> $$null; $$rc = $$LASTEXITCODE; if ($$rc -ne 0 -and $$rc -ne 2) { throw ('git ls-remote failed with exit code ' + $$rc) }; if (Test-Path '$(GH_PAGES_DIR)') { Remove-Item -Recurse -Force '$(GH_PAGES_DIR)' }; git worktree prune; if ($$rc -eq 0) { git fetch '$(GH_PAGES_REMOTE)' '$(GH_PAGES_BRANCH)'; if ($$LASTEXITCODE -ne 0) { exit $$LASTEXITCODE }; git worktree add --force --detach '$(GH_PAGES_DIR)' '$(GH_PAGES_REMOTE)/$(GH_PAGES_BRANCH)' } else { git show-ref --verify --quiet 'refs/heads/$(GH_PAGES_BRANCH)'; if ($$LASTEXITCODE -eq 0) { git worktree add --force '$(GH_PAGES_DIR)' '$(GH_PAGES_BRANCH)' } else { Write-Host 'Creating orphan $(GH_PAGES_BRANCH) branch'; git worktree add --force --orphan -b '$(GH_PAGES_BRANCH)' '$(GH_PAGES_DIR)' } }; if ($$LASTEXITCODE -ne 0) { exit $$LASTEXITCODE }; New-Item -ItemType Directory -Force -Path '$(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)' | Out-Null; Copy-Item -Force '$(AGENTSNOWCRAB_HTML)' '$(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)/index.html'; Push-Location '$(GH_PAGES_DIR)'; git add '$(AGENTSNOWCRAB_DIR)/index.html'; git diff --cached --quiet; if ($$LASTEXITCODE -ne 0) { git commit -m 'Publish agentsnowcrab dashboard'; if ($$LASTEXITCODE -ne 0) { Pop-Location; exit $$LASTEXITCODE } }; git push '$(GH_PAGES_REMOTE)' 'HEAD:$(GH_PAGES_BRANCH)'; $$pushRc = $$LASTEXITCODE; Pop-Location; git worktree remove --force '$(GH_PAGES_DIR)'; exit $$pushRc"
else
agentsnowcrab:
	cd $(AGENTSNOWCRAB_DIR) && { test -d node_modules || npm install; } && npm run build

# Publish the standalone `agentsnowcrab/index.html` bundle to `gh-pages`.
# Does not invoke npm; run `make agentsnowcrab` first if `src/` changed.
agentsnowcrab-publish:
	@test -f $(AGENTSNOWCRAB_HTML) || { echo "Missing $(AGENTSNOWCRAB_HTML); run make agentsnowcrab first." >&2; exit 1; }
	@git ls-remote --exit-code --heads $(GH_PAGES_REMOTE) $(GH_PAGES_BRANCH) >/dev/null 2>&1; rc=$$?; \
	if [ $$rc -eq 0 ]; then \
	  git fetch $(GH_PAGES_REMOTE) $(GH_PAGES_BRANCH) || exit $$?; \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  git worktree add --force --detach $(GH_PAGES_DIR) $(GH_PAGES_REMOTE)/$(GH_PAGES_BRANCH) || exit $$?; \
	elif [ $$rc -eq 2 ]; then \
	  rm -rf $(GH_PAGES_DIR); git worktree prune; \
	  if git show-ref --verify --quiet refs/heads/$(GH_PAGES_BRANCH); then \
	    git worktree add --force $(GH_PAGES_DIR) $(GH_PAGES_BRANCH) || exit $$?; \
	  else \
	    echo "Creating orphan $(GH_PAGES_BRANCH) branch"; \
	    git worktree add --force --orphan -b $(GH_PAGES_BRANCH) $(GH_PAGES_DIR) || exit $$?; \
	  fi; \
	else \
	  echo "git ls-remote failed with exit code $$rc" >&2; exit $$rc; \
	fi
	@mkdir -p $(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)
	@cp $(AGENTSNOWCRAB_HTML) $(GH_PAGES_DIR)/$(AGENTSNOWCRAB_DIR)/index.html
	@cd $(GH_PAGES_DIR) && git add $(AGENTSNOWCRAB_DIR)/index.html && \
	  (git diff --cached --quiet || git commit -m "Publish agentsnowcrab dashboard") && \
	  git push $(GH_PAGES_REMOTE) HEAD:$(GH_PAGES_BRANCH)
	@git worktree remove --force $(GH_PAGES_DIR)
endif

# R Shiny dashboard (agentcrabr), served on port 3840 by R/run.R.
r-dashboard:
	cd R && $(RSCRIPT) run.R

# Julia/Bonito web dashboard for the configured run.
julia-dashboard:
	$(JULIA) --project=$(PROJECT) scripts/organism_ibm.jl --config=$(DASHBOARD_CONFIG) --html=true

# ---- Utilities --------------------------------------------------------------

ifeq ($(OS),Windows_NT)
view: $(PAPER).pdf
	powershell -NoProfile -Command "Start-Process '$(PAPER).pdf'"

clean:
	powershell -NoProfile -Command "Remove-Item -Force -ErrorAction SilentlyContinue *.aux, *.bbl, *.bcf, *.blg, *.log, *.out, *.run.xml, *.spl, *.toc, *.lof, *.lot, *.fls, *.fdb_latexmk"
else
view: $(PAPER).pdf
	xdg-open $(PAPER).pdf

clean:
	rm -f *.aux *.bbl *.bcf *.blg *.log *.out *.run.xml *.spl *.toc *.lof *.lot *.fls *.fdb_latexmk
endif

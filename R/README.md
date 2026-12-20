# agentcrabr

R and Shiny implementation of the snow crab (*Chionoecetes opilio*)
Individual-Based Model, aligned with `TethysBio` and `agentsnowcrab`. This is
the R port maintained alongside the Julia package under `TethysBio/R/`.

## Layout

- `R/model.R` — biological rules, allometry, phenology, and analysis helpers.
- `R/run_app.R` — launcher for the Shiny dashboard.
- `inst/app/app.R` — 4-tab Shiny application.
- `tests/test_model.R` — unit tests for the core model functions.
- `scotian_shelf_etopo1.rds` — Scotian Shelf bathymetry used by the dashboard.
- `docs/abm_methods.txt` — reference notes for the `ABM` package API.

## Features

- **4-Tab Interactive Shiny Dashboard (`inst/app/app.R`)**:
  - **Tab 1: Controls & AOI Setup** — Scotian Shelf bathymetry selector (`lon ∈ [-66.5, -56.5]`, `lat ∈ [42.0, 48.5]`), process toggles, and seasonal bottom temperature climatology.
  - **Tab 2: Simulation & Habitat** — Spatial habitat & organism overlay (`depth`, `temperature`, `hsi` using the 5-color `#15385E`–`#FE7958` palette), 24-bin environmental histograms, interactive MPA exclusion zones, and 4-column parameter controls (`Carrying Capacity (Total No./km²)`, `Crowding Box B`, `Annual Harvest Rate`, environmental offsets/multipliers).
  - **Tab 3: Demographics & Growth** — stage abundance distribution, sex-specific empirical and model maturity ogives, and population-weighted size-frequency KDEs.
  - **Tab 4: Assessment & Calibration** — Annual production table, Beverton-Holt & Ricker stock-recruitment fits, and Schaefer / Deriso-Schnute macro-model diagnostics.
- **`TethysBio`-Aligned Biological Mechanics (`R/model.R`)**:
  - Sex- and maturity-specific allometric wet mass (`calculate_crab_mass_kg`) and base-10 Moncton fecundity with shell-age senescence (`calculate_fecundity_moncton`).
  - Boltzmann-Arrhenius physiological rate scaling (`arrhenius_rate_r`, `arrhenius_degree_day_increment_r`) for basal metabolic maintenance (`calculate_energy_change_r`) and stage degree-day progression (`step_aggregate_groups_r`).
  - Hiatt growth increment with terminal-molt penalty (`hiatt_post_growth_cw`) and mass-conserving ecdysis coupling.
  - Global and C^0-bilinear B x B localized crowding feedback on empirically measured crabs (stage >= 11 or mature).
  - Finite annual harvest rate conversion (`F_daily = -ln(1 - H_annual) / D_season`) gated by logistic gear selectivity at the configured legal size.

## Relationship to TethysBio

The R port restates the Julia constants (wet-mass allometry, Hiatt coefficients,
maturation penalties, maximum sizes, maturity ogives, Moncton fecundity,
Arrhenius scaling, habitat suitability) and several analysis helpers follow the
Julia implementations.

It is not a verified parity implementation. `tests/test_model.R` exercises the R
functions against their own formulas and does not compare R output with Julia.
The ABM also differs structurally from `TethysBio`: mortality is composed from the
shared hazard components but rolled once per feeding cycle, and offspring created
at hatching settle through a placeholder clutch scaling
(`larval_settlement_fraction`) rather than larval cohort development. Treat the
port as an illustrative implementation of the biology, not as an equivalent
simulator.

## Usage

From `TethysBio/R/`:

```r
shiny::runApp("inst/app")
```

or launch through the package helper:

```r
source("run.R")
```

## Testing

From `TethysBio/R/tests/`:

```powershell
Rscript test_model.R
```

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
  - **Tab 1: Controls & AOI Setup** — Scotian Shelf bathymetry selector (`lon ∈ [-66.5, -56.5]`, `lat ∈ [42.2, 47.2]`), process toggles, and seasonal bottom temperature climatology.
  - **Tab 2: Simulation & Habitat** — Spatial habitat & organism overlay (`depth`, `temperature`, `hsi` using the 5-color `#15385E`–`#FE7958` palette), 24-bin environmental histograms, interactive MPA exclusion zones, and 4-column parameter controls (`Carrying Capacity (Total No./km²)`, `Crowding Box B`, `Annual Harvest Rate`, environmental offsets/multipliers).
  - **Tab 3: Demographics & Growth** — 20-stage abundance distribution, sex-specific empirical and model maturity ogives, and population-weighted size-frequency KDEs.
  - **Tab 4: Assessment & Calibration** — Annual production table, Beverton-Holt & Ricker stock-recruitment fits, Schaefer / Deriso-Schnute / Generalized Leslie macro-model diagnostics, and Mohn's rho retrospective peeling.
- **`TethysBio`-Aligned Biological Mechanics (`R/model.R`)**:
  - Sex- and maturity-specific allometric wet mass (`calculate_crab_mass_kg`) and base-10 Moncton fecundity with shell-age senescence (`calculate_fecundity_moncton`).
  - Boltzmann-Arrhenius physiological rate scaling (`arrhenius_rate_r`, `arrhenius_degree_day_increment_r`) for basal metabolic maintenance (`calculate_energy_change_r`) and stage degree-day progression (`step_aggregate_groups_r`).
  - Hiatt growth increment with terminal-molt penalty (`hiatt_post_growth_cw`) and mass-conserving ecdysis coupling.
  - Global and C^0-bilinear B x B localized crowding feedback on empirically measured crabs (CW >= 35 mm, stage >= 11, or mature).
  - Finite annual harvest rate conversion (`F_daily = -ln(1 - H_annual) / D_season`) gated by logistic gear selectivity (CW >= 95 mm).

## Parity with TethysBio

The R constants are checked against `configs/default.toml` and the corresponding
Julia functions:

- Wet-mass allometry, Hiatt growth coefficients, maturation penalties, minimum
  expansions, maximum sizes, and the growth condition/temperature terms.
- Maturity ogive: `L50` (91.8 mm male, 51.6 mm female), logistic slopes,
  35 mm size gate, and the -2.0 deg C L50 shift at a 4.0 deg C reference.
- Fecundity: Moncton primiparous/multiparous coefficients and senescence
  threshold, floor, and rate.
- Energetics: Kleiber exponent 0.75, basal metabolic and intake coefficients,
  optimal temperature 3.0 deg C, sigma 2.5, specific dynamic action 0.15,
  assimilation efficiency 0.75, and half-saturation 2.0.
- Mortality: baseline, predation, soft-shell, starvation, thermal, senescence,
  and cannibalism rates with their size, temperature, and shell-age modifiers.
- Habitat suitability (`aoi_habitat_suitability`) now mirrors
  `TethysBio.calculate_habitat_suitability`, including the deep Gaussian tail
  and the 20 m shallow cutoff.
- Bottom temperature and Arrhenius degree-day increments match
  `TethysBio.aoi_bottom_temperature` and `TethysBio.arrhenius_degree_day_increment`.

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

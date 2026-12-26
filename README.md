# Individual and Agent Based Models (TethysBio)

A browser build of the related snow crab model is available at
<https://mum0n.github.io/TethysBio/agentsnowcrab/>; it is not identical to TethysBio, as
some features were simplified to run in the browser.

The `TethysBio` framework implements a species-parameterized individual- and cohort-based simulation engine in Julia utilizing [`Agents.jl`](https://juliadynamics.github.io/Agents.jl/stable/). Biological processes, including growth allometry, maturation schedules, ecdysial phenology, and reproductive cycles, are decoupled from the generic simulation engine through the `SpeciesBehavior` dynamic dispatch interface. The reference implementation is calibrated for snow crab (*Chionoecetes opilio*) via `configs/snowcrab.toml`.

Complete mathematical formulations, ODD model specification, parameter inventory, verification audit, replicated 36-year multi-stressor contrast experiment, and literature citations are consolidated in [`snowcrab_ibm_research_paper.md`](snowcrab_ibm_research_paper.md) (compiled to [`snowcrab_ibm_research_paper.pdf`](snowcrab_ibm_research_paper.pdf) and [`snowcrab_ibm_research_paper.html`](snowcrab_ibm_research_paper.html), with bibliography in [`references.bib`](references.bib)).

## Quick Start

The simulation engine and test suite can be initialized and executed from the command line:

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. test/runtests.jl
julia --project=. scripts/organism_ibm.jl --config=configs/default.toml --days=365
julia --project=. scripts/organism_ibm.jl --config=configs/snowcrab.toml --save
```

## Behavioral Dispatch and Reporting Invariants

The `SpeciesBehavior` abstract type establishes the primary extension interface for biological implementations. Generic simulation routines query species-specific rates, allometric coefficients, and developmental stage limits strictly through dynamic dispatch on this type. Methods such as `stage_size_lower_bound`, `growth_increment`, and `build_stages` require an explicit behavioral instance, raising a runtime error for unconfigured types so that new species are evaluated against their own parameterizations rather than inheriting reference coefficients.

Two reporting invariants characterize demographic accounting. In accordance with stock assessment conventions, total catch (`catch_total`) and legal catch (`catch_legal`) are recorded as distinct telemetry columns. Under the baseline commercial configuration, legal eligibility (`is_legal_male`) is size-based ($CW \ge 95$ mm, matching trap regulations), while optional harvest gates in `[fishery]` (`require_mature_harvest`, `min_harvest_shell_condition`) allow modeling fisher high-grading for morphometrically mature males and soft-shell protection. Commercial fishery activation is controlled solely by `fishery.fishing_probability_daily` and `fishery.fishing_harvest_rate_annual`; setting both to zero disables harvest removals without secondary configuration switches.

## Architecture

The framework consists of two complementary tiers:

- **Generic simulation core**: Manages a closed, non-periodic two-dimensional spatial lattice (`GridSpace(grid; periodic = false)`), schedules agent execution via `Agents.Schedulers.Randomly()`, advances pre-individuation pelagic and early benthic instars (stages 1 to 11) within `AggregateGroup` cohort containers, individuates cohorts into spatial `Organism` agents at stage 12, and maintains demographic caches for state reporting.
- **Biological parameterization layer**: Encapsulates developmental thresholds, allometric scaling constants, metabolic coefficients, and phenological schedules within eleven typed parameter sections in `IBMParameters`. Simulation code contains no hardcoded species constants. Baseline defaults are declared in `configs/default.toml`, while the complete snow crab calibration and operating scale are declared in `configs/snowcrab.toml`.

```text
TethysBio/
├── Project.toml
├── TethysBio.md                        # architecture and API reference
├── snowcrab_ibm_research_paper.md       # consolidated mathematical specification and research paper
├── references.bib                      # BibTeX bibliography
├── Makefile                            # pandoc build targets for PDF, HTML, DOCX and EPUB
├── media/                              # hand-drawn and generated figures (PNG)
├── data/                               # environmental stores and companion datasets
├── R/                                  # R port of the model and Shiny dashboard (agentcrabr)
├── agentsnowcrab/                      # React/Electron browser port of the IBM
├── configs/
│   ├── default.toml                    # baseline parameter struct defaults
│   └── snowcrab.toml                   # snow crab empirical calibration and operating scale
├── src/
│   ├── TethysBio.jl                    # module definition and public API exports
│   ├── types.jl                        # Organism, AggregateGroup, IBMParameters, StageDefinition
│   ├── species.jl                      # SpeciesBehaviorImpl, allometry, Arrhenius phenology, reproduction
│   ├── organism_dynamics.jl            # bioenergetics, mass-conserving ecdysis, mortality, cohorts
│   ├── simulation.jl                   # ModelProperties, grid/cohort initialization, run_simulation
│   ├── simulation_step.jl              # C^0 bilinear B×B crowding, habitat taxis, agent_step!, model_step!
│   ├── cli.jl                          # CLI argument parsing, configuration layers, reporting
│   ├── project_paths.jl                # project-root and data-directory resolution
│   ├── environmental_io.jl             # local bathymetry, hydrography, and coastline loaders
│   ├── assimilation.jl                 # project-local environmental store ingestion and read-back
│   ├── hsi.jl                          # habitat suitability index cubes and bioenergetic scope
│   ├── analysis.jl & analysis_*.jl     # empirical covariance, Parquet I/O, surplus, Leslie, criteria
│   ├── visualization.jl & *_panels.jl  # CairoMakie diagnostic figures and mp4 animations
│   ├── web_dashboard.jl                # browser-based 4-tab interactive dashboard (Bonito)
│   └── dashboard_*.jl                  # shared AOI/cohort/TOML helpers, widgets, and plot renderers
├── scripts/
│   ├── organism_ibm.jl                 # simulation execution CLI
│   ├── organism_orchestrator.jl        # parameter variation and calibration orchestrator
│   ├── run_stressor_experiment.jl      # 36-year 8-scenario replicated multi-stressor contrast
│   ├── research_workflow.jl           # non-interactive workflow: run, plot, fit, evaluate
│   ├── fetch_environmental.jl          # ETOPO/WOA23 and coastline ingestion CLI
│   ├── fit_macro_models.jl             # post-hoc macro-ecological model fitting and retrospective CLI
│   └── check_js_parity.jl              # automated parameter parity check against agentsnowcrab
└── test/
    ├── runtests.jl                     # test suite dispatcher across modular segments
    ├── test_allometry_biology.jl       # growth, maturity, fecundity, and mortality validation
    ├── test_config_parameters.jl       # configuration parsing, serialization, and TOML parity checks
    ├── test_exclusion.jl               # spatial exclusion-zone geometry (not included by runtests)
    ├── test_fixtures.jl                # shared synthetic test fixtures
    ├── test_habitat_environment.jl     # spatial grids and environmental store integration
    ├── test_html_dashboard.jl          # web dashboard configuration, widgets, and MPA state tests
    ├── test_macro_dynamics.jl          # macro surplus production, Leslie matrices, and Mohn's rho
    ├── test_simulation_agents.jl       # agent lifecycle, bioenergetics, and stepping invariants
    └── test_visualization_gui.jl       # figure generation and GUI state tests
```

## Environmental Data Assimilation

`TethysBio` is independent of external database or lakehouse stores. Environmental inputs, downloaded caches, simulation results, plots, and scratch caches are stored locally under `data/`, `outputs/`, and `scratch/`; paths escaping the project directory are rejected.

Bathymetry and hydrography are read from `data/environmental/` and `data/inputs/`. Missing bathymetry is resolved through the companion `Tethys` bathymetry module (`fetch_local_bathymetry!`) and cached locally; WOA23 climatology can be downloaded directly into the local store. `environmental_input_status` reports local availability, `assimilate_environmental_inputs` fetches missing datasets, and `read_assimilated_environment` returns the fields used by the simulation. The default configuration (`configs/default.toml`) uses synthetic environmental fields without downloading data, whereas `configs/snowcrab.toml` enables local assimilated fields (`use_geodata = true`).

## Performance, Scaling, and Stability Invariants

`configs/snowcrab.toml` configures a $1000 \times 1000$ grid at $1\text{ m}$ cell resolution ($1\text{ km} \times 1\text{ km}$, the footprint of a single snow crab survey stratum) with carrying capacity density `benthic_carrying_capacity_density = 6000.0` individuals km$^{-2}$ for empirically measured instars ($\text{stage} \ge 11$ or mature).

### Measured Run Cost

Median milliseconds per simulated day from a three-replicate benchmark of 1,500 organisms at the seeded distribution, warm-up excluded (benchmarked 2026-10-23; replicate spread approximately $\pm 25\%$):

| Grid Resolution (cells) | Bare Dynamics (ms/day) | With Default CLI Observations (ms/day) |
| :--- | :---: | :---: |
| $30 \times 30$ | 22.6 | 20.9 |
| $100 \times 100$ | 36.5 | 28.5 |
| $200 \times 200$ | 30.7 | 29.3 |
| $1000 \times 1000$ | 40.3 | 49.9 |

End-to-end timing of the shipped snow crab configuration on the $1000 \times 1000$ grid measured $40.3\text{ ms/day}$ for bare dynamics (~29 s for a 730-day two-year run, or ~36 s with default per-step observation columns). Two cost drivers operate concurrently: environmental field updates scale with total cell count ($N_x N_y$), whereas individual neighborhood queries scale with local cell occupancy, which is highest on compact grids. Passing a sampling interval `when` to `run_simulation` reduces observation overhead on multi-decadal runs.

### Key Optimizations

- **Developmental-quantum cohort merging**: `AggregateGroup` cohorts sharing `(stage, cell_x, cell_y, dd_bin)` in $25^\circ\text{C}\cdot\text{d}$ bins are merged with abundance-weighted state variables, eliminating geometric group fragmentation (reducing a 500-day run from 1,135 groups to 12 groups and cohort stepping from $143\text{ ms/day}$ to $0.3\text{ ms/day}$).
- **Allocation-free environmental updates**: The temperature field is now a deterministic seasonal fill, so it allocates nothing; an earlier in-place `randn!` draw was removed together with the stochastic noise. Food renewal uses exact exponential relaxation $F \leftarrow \max(0, F_{\max} + (F - F_{\max})e^{-r\Delta t})$.
- **Per-step hoisting and caching**: Global density multipliers, `model.params` lookups, cell temperatures, calendar day of year, fishery season flags, and legal-size thresholds are computed once per step; `IBMParameters` property lookup uses a single dictionary dispatch; cannibalism density queries are gated on `use_cannibalism`.
- **Reproducible scheduling**: `initialize_model` defaults to `Agents.Schedulers.Randomly()`, deriving agent activation order from the model RNG so identical seeds produce identical demographic trajectories.

### Stability Invariants

- **Carrying capacity and crowding continuity**: Benthic carrying capacity $K$ must strictly exceed initial seeded abundance $N_0$; otherwise the global crowding multiplier $1 + (N / K)^\gamma$ inflates mortality hazards on day one and causes artificial extinction (the constructor warns if $N_0 > K$). Local $B \times B$ tile crowding uses the $C^0$-continuous form $1 + (D_{\text{local}} / K_{\text{den}} - 1)^\gamma$ for $D_{\text{local}} > K_{\text{den}}$ ($1.0$ below $K_{\text{den}}$) over empirically measured instars ($\text{stage} \ge 11$ or mature), with tile counts decremented immediately on fishery harvest.
- **Asymptotic size ceilings and reproductive senescence**: Empirical Hiatt log-scale slopes slightly exceed unity; sex-specific ceilings (`max_size_male = 160.0` mm, `max_size_female = 95.0` mm) and saturating exponential stage lower-bound curves prevent unbounded size growth across high instars. Multiparous fecundity senescence (`shell_age > 3.0` yr) is applied directly in `perform_reproduction!`.

## Configuration and Command-Line Interface

Parameter configurations are resolved hierarchically across three tiers: struct defaults in `src/types.jl`, baseline `configs/default.toml`, and species overlay `configs/snowcrab.toml`, with CLI flags providing final runtime overrides. Flag names match TOML parameter names verbatim; unrecognized flags trigger a warning and are ignored.

```powershell
julia --project=. scripts/organism_ibm.jl [OPTIONS]
```

| Option | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--config=<path>` | String | none | Overlay TOML layered on top of `default.toml`. |
| `--days=<int>` | Integer | `730` | Simulation duration in days. |
| `--n_agents=<int>` | Integer | cohort sum | Overrides initial individuated population, rescaling sex-cohort vectors. |
| `--grid=<nx,ny>` | Int,Int | `100,100` | 2D spatial grid dimensions (`--grid_nx`, `--grid_ny` also accepted). |
| `--seed=<int>` | Integer | `1234` | Master RNG seed. |
| `--temp_offset=<float>` | Float | `0.0` | Bottom-temperature offset (°C; legacy alias `--temp_base`). |
| `--temp_multiplier=<float>` | Float | `1.0` | Seasonal temperature amplitude multiplier (legacy alias `--temp_amplitude`). |
| `--benthic_carrying_capacity=<float>` | Float | `6000.0` | Total benthic carrying capacity for empirically measured instars. |
| `--fishing_probability_daily=<float>` | Float | `0.0` | Daily capture probability per legal male (master fishery switch). |
| `--fishing_harvest_rate_annual=<float>` | Float | `0.0` | Finite annual harvest rate (`0` to `0.99`, fully selected $S_{\text{trap}} \to 1$); overrides daily probability when `> 0`. |
| `--frequency_days=<float>` | Float | `365.0` | Output sampling interval (days). |
| `--snapshot_day=<float>` | Float | `274.0` | Annual survey snapshot day of year (~1 September). |
| `--save=<bool>` | Bool | `true` | Write annual Zstd-compressed Parquet indicators under `data/results/`. |
| `--save_path=<path>` | String | `simulation_results` | Project-local results collection path under `data/results/`. |
| `--output_dir=<path>` | String | `outputs` | Project-local destination for figures and animations. |
| `--plot=<bool>`, `--animate=<bool>`, `--html=<bool>` | Bool | `false` | Export diagnostic figures, record `.mp4` animation, or launch the web dashboard. `--gui` is a deprecated alias for `--html` (the GLMakie desktop GUI was removed). |

Any declared TOML key is settable directly (for example, `--maturity_l50_male=88.0`, `--use_energetics=false`, or `--intermolt_days_schedule=60,75,90`).

### Result Persistence, Macro Fitting, and Parameter Sweeps

When `output.save = true`, annual indicators are written to `data/results/<save_path>/annual_production.parquet` and `run_metadata.parquet` with Zstd compression. Post-hoc macro-ecological model fitting (Schaefer surplus production, Deriso-Schnute delay-difference, and retrospective peeling with Mohn's $\rho$) and multi-parameter sweeps run via dedicated CLIs:

```powershell
julia --project=. scripts/fit_macro_models.jl --file=simulation_results --retro
julia --project=. scripts/organism_orchestrator.jl --vary="temp_offset=2.0:1.0:5.0;fishing_probability_daily=0.0,0.02,0.05" --days=1095 --runs=3
julia --project=. scripts/run_stressor_experiment.jl
```

`scripts/run_stressor_experiment.jl` executes the 40-run (8 scenarios x 5 seeds) 36-year multi-stressor contrast experiment, saving outputs to `../lakehouse/TethysBio/experiments/stressor_contrast_36yr/` and generating the manuscript figures in `media/`.

## Programmatic API and Interactive Dashboards

`TethysBio` exports canonical API names only (older `crab_*`, `weight_if_*`, `plot_instar_*`, `stage_size`, `is_legal`, `animate_snowcrab_simulation!`, and `sample_crab_traits` aliases are not part of the API).

```julia
using TethysBio

params = IBMParameters(
    fishery = FisheryParams(fishing_probability_daily = 0.005),
    environment = EnvironmentParams(temp_offset = 1.0)
)

model = initialize_model(
    n_agents = 2000,
    grid = (1000, 1000),
    seed = 1234,
    params = params
)

agent_df, model_df = run_simulation(model, 730; when = 7)
collection = save_simulation_results("simulation_results", agent_df, model_df)
annual = load_simulation_results(collection)
summary = summarize_population(model)
```

Core exported groups:

- **Simulation**: `default_ibm_configuration`, `load_ibm_configuration`, `save_ibm_configuration`, `initialize_model`, `agent_step!`, `model_step!`, `run_simulation`, `default_agent_observations`, `summarize_population`.
- **Species and physiology**: `SpeciesBehavior`, `SpeciesBehaviorImpl`, `default_species_behavior`, `stage_size_lower_bound`, `get_stage_size`, `growth_increment`, `predict_postgrowth_size`, `maturity`, `fecundity`, `selectivity`, `calculate_mass`, `build_stages`, `arrhenius_rate`, `arrhenius_degree_day_increment`, `calculate_energy_change`, `molt_probability`, `perform_molt!`, `calculate_mortality_probability`, `shell_condition`, `step_aggregate_groups!`, `organism_disperse!`.
- **Analysis and persistence**: `fit_empirical_biology_model`, `sample_organism_traits`, `extract_stock_recruitment`, `fit_stock_recruitment`, `extract_annual_production`, `save_simulation_results`, `load_simulation_results`, `fit_schaefer`, `fit_delay_difference`, `fit_population_dynamics`, `mohn_rho`, `retrospective_analysis`, `extract_annual_stage_matrix`, `fit_generalized_leslie_model`, `compare_macro_models`, `evaluate_population_criteria`.
- **Visualization and dashboards**: `plot_simulation_dashboard`, `plot_population_timeseries`, `plot_maturity_ogives`, `plot_stock_recruitment`, `plot_population_dynamics_fits`, `plot_macro_model_comparison`, `plot_retrospective_analysis`, `plot_stage_specific_dynamics`, `export_all_plots`, `animate_organism_simulation`, and `WebDashboard.launch_web_dashboard` (Bonito 4-tab browser dashboard synchronized via `DashboardShared`).

## Test Suite

The verification suite in `test/runtests.jl` partitions tests across modular segments:

```powershell
julia --project=. test/runtests.jl biology      # allometric growth, maturity, fecundity
julia --project=. test/runtests.jl habitat      # habitat suitability, environmental store
julia --project=. test/runtests.jl macro        # macro-ecological models and Leslie matrices
julia --project=. test/runtests.jl config       # TOML configuration and parameter parity
julia --project=. test/runtests.jl simulation   # agent stepping, bioenergetics, dispersal
julia --project=. test/runtests.jl html         # web dashboard configuration, widgets, MPA state
julia --project=. test/runtests.jl vis          # diagnostic plots and visual interfaces
```

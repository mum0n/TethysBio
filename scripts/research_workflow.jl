# =============================================================================
# Research workflow for TethysBio
#
# Non-interactive counterpart of the former Pluto research notebook. It loads
# the snow crab configuration, applies fixed steering overrides, runs the IBM,
# exports the dashboard figure set, fits the macro-ecological models and
# evaluates the calibration criteria.
#
# Run from the project root:
#
#   julia --project=. scripts/research_workflow.jl
# =============================================================================

using TethysBio
using CairoMakie
using DataFrames
using JLD2
using LinearAlgebra
using Printf
using Random
using Statistics
using TOML

# ---- steering defaults (formerly the notebook widgets) ----------------------
const AOI_LON            = -63.5
const AOI_LAT            = 44.5
const GRID_RES           = 50
const SIM_YEARS          = 5
const NO_TAKE_PROPORTION  = 0.0
const TEMP_OFFSET        = 0.0
const TEMP_MULTIPLIER    = 1.0
const HABITAT_OFFSET     = 0.0
const HABITAT_MULTIPLIER = 1.0
const SEED               = 1234

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))
const CONFIG_PATH  = joinpath(PROJECT_ROOT, "configs", "snowcrab.toml")
const MEDIA_DIR    = joinpath(PROJECT_ROOT, "media")

"""
    build_parameters() -> (Dict, IBMParameters)

Load `configs/snowcrab.toml`, apply the fixed steering overrides declared at
the top of this file, and synchronize the grid-dependent entries.
"""
function build_parameters()
    cfg = load_ibm_configuration(CONFIG_PATH)
    cfg[:days] = SIM_YEARS * 365
    cfg[:grid] = (GRID_RES, GRID_RES)
    cfg[:temp_offset] = TEMP_OFFSET
    cfg[:temp_multiplier] = TEMP_MULTIPLIER
    cfg[:habitat_offset] = HABITAT_OFFSET
    cfg[:habitat_multiplier] = HABITAT_MULTIPLIER
    cfg[:no_take_proportion] = NO_TAKE_PROPORTION
    sync_grid_dimensions!(cfg; explicit = Set([:days, :grid]))
    return cfg, IBMParameters(cfg)
end

"""
    save_figure(filename, fig)

Write a CairoMakie `Figure` to `media/filename`, skipping non-`Figure` results.
"""
function save_figure(filename::AbstractString, fig)
    if !(fig isa Figure)
        @warn "Skipping $(filename): the plotting call did not return a Figure"
        return nothing
    end
    mkpath(MEDIA_DIR)
    out = joinpath(MEDIA_DIR, filename)
    save(out, fig)
    println("wrote ", relpath(out, PROJECT_ROOT))
    return out
end

"""
    main()

Execute the simulation, figure export, macro-model fitting and criteria
evaluation described by the configuration constants above.
"""
function main()
    cfg, params = build_parameters()
    days = cfg[:days]

    aoi = estimate_aoi_bathymetry(AOI_LON, AOI_LAT; span_meters = 1000.0, n_points = GRID_RES)
    t_bottom = TethysBio.DashboardShared.aoi_bottom_temperature(aoi.mean_depth, AOI_LAT)
    hsi_grid = TethysBio.DashboardShared.aoi_habitat_suitability.(
        t_bottom, aoi.depths; mult = HABITAT_MULTIPLIER, offset = HABITAT_OFFSET
    )
    @printf(
        "AOI (%.2f, %.2f): mean depth %.1f m, bottom temperature %.2f C, HSI %.4f\n",
        AOI_LON, AOI_LAT, aoi.mean_depth, t_bottom, mean(hsi_grid)
    )

    save_figure(
        "research_bottom_temperature_cycle.png",
        plot_bottom_temperature_cycle(
            AOI_LON, AOI_LAT;
            temp_offset = TEMP_OFFSET,
            temp_multiplier = TEMP_MULTIPLIER,
            depth = aoi.mean_depth
        )
    )

    n_agents = max(60, round(Int, 600 * sqrt((GRID_RES^2) / (1000.0^2))))
    model = initialize_model(
        n_agents = n_agents,
        grid = (GRID_RES, GRID_RES),
        dt = 1.0,
        params = params,
        depth_map = aoi.depths,
        seed = SEED
    )
    adata = default_agent_observations(params)
    mdata = [
        :total_eggs_spawned,
        :total_recruits_settled,
        :total_catch_numbers,
        :total_catch_biomass_kg
    ]
    agent_df, model_df = run_simulation(model, days; adata = adata, mdata = mdata)

    annual_df = extract_annual_production(
        agent_df, model_df; recruitment_stage = params.species.recruitment_stage
    )
    if nrow(annual_df) > 0
        save_simulation_results(
            "simulation_results", agent_df, model_df;
            recruitment_stage = params.species.recruitment_stage
        )
    end

    sim_days = float(days)
    save_figure(
        "research_dashboard_spatial.png",
        plot_dashboard_spatial(
            model, params;
            sim_days = sim_days,
            horizon_days = sim_days,
            sim_status = "stopped",
            background_layer = :habitat_quality
        )
    )
    save_figure(
        "research_dashboard_environmental.png",
        plot_dashboard_environmental_distributions(model; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_stages.png",
        plot_dashboard_stages(model, params; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_size_density.png",
        plot_dashboard_size_density(model, params; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_ogive.png",
        plot_dashboard_ogive(model, params; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_abundance.png",
        plot_dashboard_abundance(agent_df; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_macro.png",
        plot_dashboard_macro(agent_df, model_df, annual_df; sim_days = sim_days)
    )
    save_figure(
        "research_dashboard_stock_recruitment.png",
        plot_dashboard_stock_recruitment(annual_df; sim_days = sim_days)
    )

    if nrow(annual_df) >= 3
        macro_fits = fit_population_dynamics(annual_df; lag = 1)
        stage_mat, catch_mat, yrs = extract_annual_stage_matrix(annual_df)
        leslie_fit = fit_generalized_leslie_model(stage_mat, catch_mat; years = yrs,
                                                  leslie_params = params.leslie)
        comparison = compare_macro_models(annual_df, leslie_fit; lag = 1)
        save_figure(
            "research_macro_model_comparison.png",
            plot_macro_model_comparison(comparison)
        )
        save_figure(
            "research_macro_population_dynamics.png",
            plot_population_dynamics_fits(macro_fits)
        )
    else
        @info "Fewer than three annual periods: skipping macro-model fitting"
    end

    crit = evaluate_population_criteria(model, agent_df)
    crit_table = DataFrame(
        Criterion = [
            "1. Population Persistence",
            "2. Population Bounds",
            "3. Steady Size Structure",
            "4. Maturity Ogive Fidelity",
            "5. Growth Schedule Fidelity",
            "Overall Composite Status"
        ],
        Metric = [
            "$(crit.n_living) organisms (floor: $(crit.n_min))",
            "$(crit.n_living) organisms (ceiling: $(crit.n_max))",
            "$(round(crit.size_drift * 100.0, digits = 1))% drift",
            "RMSE = $(round(crit.maturity_rmse, digits = 3))",
            "RMSE = $(round(crit.growth_rmse, digits = 1)) mm",
            "Loss Score = $(round(crit.composite_score, digits = 2))"
        ],
        Status = [
            crit.is_persistent ? "PASS" : "FAIL",
            crit.is_bounded ? "PASS" : "FAIL",
            crit.is_size_steady ? "PASS" : "FAIL",
            crit.is_maturity_realistic ? "PASS" : "FAIL",
            crit.is_growth_realistic ? "PASS" : "FAIL",
            crit.passed_all ? "ALL CRITERIA PASSED" : "CALIBRATION INCOMPLETE"
        ]
    )
    show(stdout, MIME("text/plain"), crit_table)
    println()
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

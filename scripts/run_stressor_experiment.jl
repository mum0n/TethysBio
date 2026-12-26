# =============================================================================
# run_stressor_experiment.jl
#
# Replicated 36-year multi-stressor contrast experiment for TethysBio (snow crab IBM):
#   1. base        : 36 yr, no fishing, no MPA (4.5 +/- 1.5 C seasonal cycle)
#   2. thermal_var : 3x seasonal thermal amplitude (4.5 +/- 4.5 C), baseline habitat
#   3. habitat_var : baseline temp (4.5 +/- 1.5 C), elevated HSI SD (0.25) & mult (2.0)
#   4. warming     : +2.5 C sustained bottom-temperature warming (7.0 +/- 1.5 C)
#   5. predation   : 5x baseline predation mortality (rate_predation = 0.25 yr^-1)
#   6. fishing_20  : 20% finite annual harvest rate on legal males (CW >= 95 mm)
#   7. fishing_40  : 40% finite annual harvest rate on legal males (CW >= 95 mm)
#   8. fishing_60  : 60% finite annual harvest rate on legal males (CW >= 95 mm)
#
# Runs n = 5 independent RNG seeds per scenario with a balanced multi-instar
# pre-individuation cohort pipeline (stages 1-11) to avoid single-cohort startup
# crashes. Saves full replicate time series, aggregated summary CSV, and manifest
# TOML to:
#   ../lakehouse/TethysBio/experiments/stressor_contrast_36yr/
# and renders comparison figures to:
#   media/fig_stressor_trajectories.png
#   media/fig_stressor_summary.png
#
# Usage (from the TethysBio project root):
#   julia -t 4 --project=. scripts/run_stressor_experiment.jl
# =============================================================================

using CairoMakie
using DataFrames
using Printf
using Statistics
using TOML
using TethysBio

const ROOT = dirname(@__DIR__)
const PROJECTS = dirname(ROOT)
const CONFIG_PATH = joinpath(ROOT, "configs", "snowcrab.toml")
const OUT_DIR = joinpath(
    PROJECTS, "lakehouse", "TethysBio", "experiments", "stressor_contrast_36yr"
)
const MEDIA_DIR = joinpath(ROOT, "media")

const N_YEARS = 36
const DAYS_PER_YEAR = 365
const TOTAL_DAYS = N_YEARS * DAYS_PER_YEAR
const GRID_RES = 80
const INIT_AGENTS = 250
const CARRYING_CAP = 600.0
const SEEDS = [1234, 2345, 3456, 4567, 5678]

# Balanced multi-stage pre-individuation pipeline (index i = stage i - 1)
const INIT_AGG_COHORT = [
    0.0, 2000.0, 1200.0, 800.0, 600.0, 450.0,
    350.0, 280.0, 220.0, 180.0, 150.0, 120.0,
]

const SCENARIOS = [
    (
        id = "base",
        label = "Base (no fishing; no MPA)",
        short = "Base",
        color = :black,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.0,
    ),
    (
        id = "thermal_var",
        label = "Thermal variability (3x amp)",
        short = "Therm.\nVar.",
        color = :purple4,
        temp_offset = 4.5,
        temp_multiplier = 4.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.0,
    ),
    (
        id = "habitat_var",
        label = "Habitat variability (SD 0.25; 2x mult)",
        short = "Hab.\nVar.",
        color = :mediumorchid3,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.25,
        habitat_multiplier = 2.0,
        rate_predation = 0.05,
        harvest_rate = 0.0,
    ),
    (
        id = "warming",
        label = "Bottom warming (+2.5 C)",
        short = "Warming\n+2.5 C",
        color = :firebrick3,
        temp_offset = 7.0,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.0,
    ),
    (
        id = "predation",
        label = "High predation (5x rate_predation)",
        short = "Predation\n5x",
        color = :darkorange3,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.25,
        harvest_rate = 0.0,
    ),
    (
        id = "fishing_20",
        label = "Fishing 20% yr^-1",
        short = "Fish\n20%",
        color = :deepskyblue3,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.20,
    ),
    (
        id = "fishing_40",
        label = "Fishing 40% yr^-1",
        short = "Fish\n40%",
        color = :steelblue4,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.40,
    ),
    (
        id = "fishing_60",
        label = "Fishing 60% yr^-1",
        short = "Fish\n60%",
        color = :navy,
        temp_offset = 4.5,
        temp_multiplier = 1.5,
        habitat_quality_sd = 0.10,
        habitat_multiplier = 1.0,
        rate_predation = 0.05,
        harvest_rate = 0.60,
    ),
]

function csv_escape(val)
    s = string(val)
    if occursin(',', s) || occursin('"', s) || occursin('\n', s)
        return "\"" * replace(s, "\"" => "\"\"") * "\""
    end
    return s
end

function write_df_csv(path::AbstractString, df::DataFrame)
    cols = names(df)
    open(path, "w") do io
        println(io, join(csv_escape.(cols), ","))
        for r in eachrow(df)
            println(io, join([csv_escape(r[c]) for c in cols], ","))
        end
    end
end

function run_one(sc, seed::Int, base_cfg::Dict)
    cfg = deepcopy(base_cfg)
    cfg[:days] = TOTAL_DAYS
    cfg[:grid] = (GRID_RES, GRID_RES)
    cfg[:unit_meters] = 1000.0 / GRID_RES # Preserve exact 1 km x 1 km physical domain
    cfg[:use_geodata] = false
    cfg[:no_take_proportion] = 0.0
    cfg[:temp_offset] = sc.temp_offset
    cfg[:temp_multiplier] = sc.temp_multiplier
    cfg[:habitat_quality_sd] = sc.habitat_quality_sd
    cfg[:habitat_multiplier] = sc.habitat_multiplier
    cfg[:rate_predation] = sc.rate_predation
    cfg[:fishing_harvest_rate_annual] = sc.harvest_rate
    cfg[:fishing_probability_daily] = 0.0
    cfg[:save] = false
    sync_grid_dimensions!(cfg; explicit = Set([:days, :grid]))
    cfg[:benthic_carrying_capacity_density] = CARRYING_CAP
    cfg[:benthic_carrying_capacity] = CARRYING_CAP
    cfg[:initial_aggregate_cohort] = copy(INIT_AGG_COHORT)

    params = IBMParameters(cfg)
    model = initialize_model(
        n_agents = INIT_AGENTS,
        grid = (GRID_RES, GRID_RES),
        dt = 1.0,
        params = params,
        seed = seed,
    )

    rows = NamedTuple[]
    record_row = (day_idx) -> push!(rows, (
        time = day_idx,
        year = div(day_idx, DAYS_PER_YEAR),
        scenario = sc.id,
        seed = seed,
        n_benthic_organisms = Int(getproperty(model, :n_benthic_organisms)),
        n_mature_males = Int(getproperty(model, :n_mature_males)),
        n_mature_females = Int(getproperty(model, :n_mature_females)),
        n_legal_males = Int(getproperty(model, :n_legal_males)),
        total_eggs_spawned = Float64(getproperty(model, :total_eggs_spawned)),
        total_recruits_settled = Float64(getproperty(model, :total_recruits_settled)),
        total_catch_numbers = Float64(getproperty(model, :total_catch_numbers)),
        total_catch_biomass_kg = Float64(getproperty(model, :total_catch_biomass_kg)),
        total_molts = Float64(getproperty(model, :total_molts)),
        deaths_baseline = Float64(getproperty(model, :deaths_baseline)),
        deaths_predation = Float64(getproperty(model, :deaths_predation)),
        deaths_soft_shell = Float64(getproperty(model, :deaths_soft_shell)),
        deaths_starvation = Float64(getproperty(model, :deaths_starvation)),
        deaths_thermal = Float64(getproperty(model, :deaths_thermal)),
        deaths_senescence = Float64(getproperty(model, :deaths_senescence)),
        deaths_cannibalism = Float64(getproperty(model, :deaths_cannibalism)),
        deaths_fishery = Float64(getproperty(model, :deaths_fishery)),
    ))

    record_row(0)
    for day in 1:TOTAL_DAYS
        TethysBio.Agents.step!(model, 1)
        if day % DAYS_PER_YEAR == 0
            record_row(day)
        end
    end
    return DataFrame(rows)
end

function main()
    mkpath(OUT_DIR)
    mkpath(MEDIA_DIR)
    base_cfg = load_ibm_configuration(CONFIG_PATH)
    jobs = [(sc, sd) for sc in SCENARIOS for sd in SEEDS]
    println("Running $(length(SCENARIOS)) scenarios x $(length(SEEDS)) seeds = " *
            "$(length(jobs)) runs x $(N_YEARS) yr on $(Threads.nthreads()) thread(s)...")
    flush(stdout)

    t_start = time()
    results = Vector{DataFrame}(undef, length(jobs))
    lk = ReentrantLock()
    done_cnt = Ref(0)
    Threads.@threads for idx in eachindex(jobs)
        sc, sd = jobs[idx]
        results[idx] = run_one(sc, sd, base_cfg)
        lock(lk) do
            done_cnt[] += 1
            df = results[idx]
            @printf(
                "  [%2d/%2d] %-12s seed=%d | yr36 benth=%4d matM=%3d matF=%3d legalM=%3d catch=%.1f kg\n",
                done_cnt[], length(jobs), sc.id, sd,
                df.n_benthic_organisms[end], df.n_mature_males[end],
                df.n_mature_females[end], df.n_legal_males[end],
                df.total_catch_biomass_kg[end],
            )
            flush(stdout)
        end
    end
    @printf("Completed all %d runs in %.1f s.\n", length(jobs), time() - t_start)

    ts_df = vcat(results...)
    write_df_csv(joinpath(OUT_DIR, "experiment_timeseries.csv"), ts_df)

    # Save experiment manifest TOML
    manifest = Dict(
        "experiment" => "stressor_contrast_36yr",
        "n_years" => N_YEARS,
        "days_per_year" => DAYS_PER_YEAR,
        "grid_res" => GRID_RES,
        "unit_meters" => 1000.0 / GRID_RES,
        "init_agents" => INIT_AGENTS,
        "init_aggregate_cohort" => INIT_AGG_COHORT,
        "carrying_capacity_K" => CARRYING_CAP,
        "seeds" => SEEDS,
        "use_geodata" => false,
        "no_take_proportion" => 0.0,
        "scenarios" => [
            Dict(
                "id" => sc.id,
                "label" => sc.label,
                "temp_offset" => sc.temp_offset,
                "temp_multiplier" => sc.temp_multiplier,
                "habitat_quality_sd" => sc.habitat_quality_sd,
                "habitat_multiplier" => sc.habitat_multiplier,
                "rate_predation" => sc.rate_predation,
                "fishing_harvest_rate_annual" => sc.harvest_rate,
            ) for sc in SCENARIOS
        ],
    )
    open(joinpath(OUT_DIR, "experiment_manifest.toml"), "w") do io
        TOML.print(io, manifest)
    end

    # Compute per-replicate years 27-36 means, then mean/SD across seeds
    rep_benth = Dict{String, Vector{Float64}}()
    rep_matf  = Dict{String, Vector{Float64}}()
    rep_matm  = Dict{String, Vector{Float64}}()
    rep_legm  = Dict{String, Vector{Float64}}()
    rep_rec   = Dict{String, Vector{Float64}}()
    rep_eggs  = Dict{String, Vector{Float64}}()
    rep_catn  = Dict{String, Vector{Float64}}()
    rep_catkg = Dict{String, Vector{Float64}}()
    rep_d = Dict{Tuple{String, Symbol}, Vector{Float64}}()
    death_cols = [
        :deaths_baseline, :deaths_predation, :deaths_soft_shell,
        :deaths_starvation, :deaths_thermal, :deaths_senescence,
        :deaths_cannibalism, :deaths_fishery,
    ]
    for sc in SCENARIOS
        sub = filter(r -> r.scenario == sc.id, ts_df)
        rb, rmf, rmm, rlm = Float64[], Float64[], Float64[], Float64[]
        rr, re, rcn, rck = Float64[], Float64[], Float64[], Float64[]
        for c in death_cols
            rep_d[(sc.id, c)] = Float64[]
        end
        for sd in SEEDS
            srep = filter(r -> r.seed == sd, sub)
            send = filter(r -> r.year >= 27, srep)
            last = srep[end, :]
            push!(rb, mean(send.n_benthic_organisms))
            push!(rmf, mean(send.n_mature_females))
            push!(rmm, mean(send.n_mature_males))
            push!(rlm, mean(send.n_legal_males))
            push!(rr, last.total_recruits_settled)
            push!(re, last.total_eggs_spawned)
            push!(rcn, last.total_catch_numbers)
            push!(rck, last.total_catch_biomass_kg)
            for c in death_cols
                push!(rep_d[(sc.id, c)], last[c])
            end
        end
        rep_benth[sc.id] = rb
        rep_matf[sc.id] = rmf
        rep_matm[sc.id] = rmm
        rep_legm[sc.id] = rlm
        rep_rec[sc.id] = rr
        rep_eggs[sc.id] = re
        rep_catn[sc.id] = rcn
        rep_catkg[sc.id] = rck
    end

    base_b = mean(rep_benth["base"])
    base_lm = mean(rep_legm["base"])
    summary_rows = NamedTuple[]
    for sc in SCENARIOS
        b_m, b_s = mean(rep_benth[sc.id]), std(rep_benth[sc.id])
        mf_m, mf_s = mean(rep_matf[sc.id]), std(rep_matf[sc.id])
        mm_m, mm_s = mean(rep_matm[sc.id]), std(rep_matm[sc.id])
        lm_m, lm_s = mean(rep_legm[sc.id]), std(rep_legm[sc.id])
        b_pct = 100.0 * (b_m - base_b) / max(1.0, base_b)
        b_pct_sd = 100.0 * b_s / max(1.0, base_b)
        lm_pct = 100.0 * (lm_m - base_lm) / max(1.0, base_lm)
        lm_pct_sd = 100.0 * lm_s / max(1.0, base_lm)
        dm = Dict(c => mean(rep_d[(sc.id, c)]) for c in death_cols)
        d_tot = sum(values(dm))
        push!(summary_rows, (
            scenario = sc.id,
            label = sc.label,
            n_seeds = length(SEEDS),
            benthic_last10_mean = round(b_m, digits = 1),
            benthic_last10_sd = round(b_s, digits = 1),
            benthic_pct_vs_base = round(b_pct, digits = 1),
            benthic_pct_sd = round(b_pct_sd, digits = 1),
            mature_females_last10_mean = round(mf_m, digits = 1),
            mature_females_last10_sd = round(mf_s, digits = 1),
            mature_males_last10_mean = round(mm_m, digits = 1),
            mature_males_last10_sd = round(mm_s, digits = 1),
            legal_males_last10_mean = round(lm_m, digits = 1),
            legal_males_last10_sd = round(lm_s, digits = 1),
            legal_males_pct_vs_base = round(lm_pct, digits = 1),
            legal_males_pct_sd = round(lm_pct_sd, digits = 1),
            cum_eggs_yr36 = round(mean(rep_eggs[sc.id]), digits = 0),
            cum_recruits_yr36 = round(mean(rep_rec[sc.id]), digits = 0),
            cum_catch_num_yr36 = round(mean(rep_catn[sc.id]), digits = 1),
            cum_catch_kg_yr36 = round(mean(rep_catkg[sc.id]), digits = 2),
            deaths_total_mean = round(d_tot, digits = 1),
            deaths_baseline = round(dm[:deaths_baseline], digits = 1),
            deaths_predation = round(dm[:deaths_predation], digits = 1),
            deaths_soft_shell = round(dm[:deaths_soft_shell], digits = 1),
            deaths_starvation = round(dm[:deaths_starvation], digits = 1),
            deaths_thermal = round(dm[:deaths_thermal], digits = 1),
            deaths_senescence = round(dm[:deaths_senescence], digits = 1),
            deaths_fishery = round(dm[:deaths_fishery], digits = 1),
            share_starvation_pct = round(100.0 * dm[:deaths_starvation] / max(1.0, d_tot), digits = 1),
            share_thermal_pct = round(100.0 * dm[:deaths_thermal] / max(1.0, d_tot), digits = 1),
            share_predation_pct = round(100.0 * dm[:deaths_predation] / max(1.0, d_tot), digits = 1),
            share_fishery_pct = round(100.0 * dm[:deaths_fishery] / max(1.0, d_tot), digits = 1),
        ))
    end
    sum_df = DataFrame(summary_rows)
    write_df_csv(joinpath(OUT_DIR, "experiment_summary.csv"), sum_df)
    println("Wrote CSVs and manifest to: $OUT_DIR")

    # -------------------------------------------------------------------------
    # Figure 1: 36-year trajectories (mean +/- 1 SD envelope across n = 5 seeds)
    # -------------------------------------------------------------------------
    years = 0:N_YEARS
    function agg_band(sc_id::String, col::Symbol)
        ms = Float64[]
        ss = Float64[]
        for y in years
            vals = Float64.(filter(r -> r.scenario == sc_id && r.year == y, ts_df)[!, col])
            push!(ms, mean(vals))
            push!(ss, std(vals))
        end
        return ms, ss
    end

    fig1 = Figure(size = (1340, 840), fontsize = 12)
    Label(
        fig1[0, 1:2],
        "TethysBio 36-Year Multi-Stressor Contrast (n = $(length(SEEDS)) seeds, mean ± 1 SD, no MPA, soft K = $(Int(CARRYING_CAP)))",
        fontsize = 14, font = :bold
    )
    ax1 = Axis(fig1[1, 1], title = "A. Total benthic organisms", xlabel = "Year", ylabel = "Individuals")
    ax2 = Axis(fig1[1, 2], title = "B. Legal males (CW ≥ 95 mm)", xlabel = "Year", ylabel = "Individuals")
    ax3 = Axis(fig1[2, 1], title = "C. Mature females", xlabel = "Year", ylabel = "Individuals")
    ax4 = Axis(fig1[2, 2], title = "D. Cumulative catch biomass (kg)", xlabel = "Year", ylabel = "Catch biomass (kg)")

    for sc in SCENARIOS
        lw = sc.id == "base" ? 2.6 : 1.8
        ls = startswith(sc.id, "fishing") ? :dash : :solid
        for (ax, col, add_lbl) in (
            (ax1, :n_benthic_organisms, true),
            (ax2, :n_legal_males, false),
            (ax3, :n_mature_females, false),
            (ax4, :total_catch_biomass_kg, false),
        )
            m, s = agg_band(sc.id, col)
            band!(ax, years, max.(0.0, m .- s), m .+ s; color = (sc.color, 0.14))
            if add_lbl
                lines!(ax, years, m; color = sc.color, linewidth = lw, linestyle = ls, label = sc.label)
            else
                lines!(ax, years, m; color = sc.color, linewidth = lw, linestyle = ls)
            end
        end
    end
    Legend(fig1[3, 1:2], ax1; orientation = :horizontal, nbanks = 2, labelsize = 10, framevisible = false)
    rowgap!(fig1.layout, 10)
    colgap!(fig1.layout, 16)
    save(joinpath(MEDIA_DIR, "fig_stressor_trajectories.png"), fig1; px_per_unit = 2)

    # -------------------------------------------------------------------------
    # Figure 2: End-state contrast (% vs base, +/- SD) & mortality attribution
    # -------------------------------------------------------------------------
    fig2 = Figure(size = (1380, 560), fontsize = 12)
    Label(
        fig2[0, 1:2],
        "End-State Abundance Contrast (Years 27-36 Mean ± 1 SD, n = $(length(SEEDS))) and Mortality Attribution",
        fontsize = 14, font = :bold
    )
    short_labels = [sc.short for sc in SCENARIOS]
    xs = 1:length(SCENARIOS)

    ax_a = Axis(
        fig2[1, 1],
        title = "A. Mean abundance vs. Base (years 27-36)",
        xticks = (xs, short_labels),
        ylabel = "% change relative to Base"
    )
    hlines!(ax_a, [0.0]; color = :black, linewidth = 1.0, linestyle = :dash)
    barplot!(ax_a, xs .- 0.18, sum_df.benthic_pct_vs_base; width = 0.34, color = :steelblue4, label = "Total benthic")
    errorbars!(ax_a, xs .- 0.18, sum_df.benthic_pct_vs_base, sum_df.benthic_pct_sd; color = :grey20, whiskerwidth = 6)
    barplot!(ax_a, xs .+ 0.18, sum_df.legal_males_pct_vs_base; width = 0.34, color = :darkorange3, label = "Legal males")
    errorbars!(ax_a, xs .+ 0.18, sum_df.legal_males_pct_vs_base, sum_df.legal_males_pct_sd; color = :grey20, whiskerwidth = 6)
    Legend(fig2[2, 1], ax_a; orientation = :horizontal, labelsize = 10, framevisible = false)

    ax_b = Axis(
        fig2[1, 2],
        title = "B. Cumulative mortality attribution (years 1-36 mean)",
        xticks = (xs, short_labels),
        ylabel = "Share of total deaths (%)"
    )
    causes = [
        (:deaths_baseline, "Baseline", :grey65),
        (:deaths_predation, "Predation", :darkorange3),
        (:deaths_soft_shell, "Soft-shell", :goldenrod3),
        (:deaths_starvation, "Starvation", :purple4),
        (:deaths_thermal, "Thermal", :firebrick3),
        (:deaths_senescence, "Senescence", :seagreen4),
        (:deaths_fishery, "Fishery", :navy),
    ]
    n_sc = length(SCENARIOS)
    totals = [sum(sum_df[i, c[1]] for c in causes) for i in 1:n_sc]
    bottom = zeros(Float64, n_sc)
    for (col_sym, lbl, clr) in causes
        pct = [100.0 * sum_df[i, col_sym] / max(1.0, totals[i]) for i in 1:n_sc]
        b0 = copy(bottom)
        b1 = b0 .+ pct
        barplot!(ax_b, xs, b1; fillto = b0, color = clr, width = 0.65, label = lbl)
        bottom .= b1
    end
    ylims!(ax_b, 0.0, 100.0)
    Legend(fig2[2, 2], ax_b; orientation = :horizontal, nbanks = 2, labelsize = 9, framevisible = false)

    colgap!(fig2.layout, 18)
    rowgap!(fig2.layout, 8)
    save(joinpath(MEDIA_DIR, "fig_stressor_summary.png"), fig2; px_per_unit = 2)
    println("Wrote figures to: $MEDIA_DIR")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

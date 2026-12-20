# ------------------------------------------------------------------------------
# 2. Makie Dashboard Plotting Functions (Shared Visual Style)
# ------------------------------------------------------------------------------

"""
    plot_bottom_temperature_cycle(lon::Real, lat::Real;
                                  temp_offset::Real = 0.0,
                                  temp_multiplier::Real = 1.0,
                                  phase_day::Real = 80.0) -> Figure

Render the annual bottom temperature cycle (°C) for a chosen geographic location
(longitude, latitude), accounting for depth-attenuated seasonal amplitude,
optional climatological offset, and seasonal amplitude multiplier.
"""
function plot_bottom_temperature_cycle(
    lon::Real,
    lat::Real;
    temp_offset::Real = 0.0,
    temp_multiplier::Real = 1.0,
    phase_day::Real = 80.0,
    days_per_year::Int = 365,
    depth::Union{Nothing, Real} = nothing
)
    # Regional shelf bathymetric and thermal climatology formulation
    d_val = if depth !== nothing
        max(10.0, Float64(depth))
    else
        max(10.0, abs(scotian_shelf_regional_elevation(lon, lat)))
    end
    mean_t = 2.0 + 2.5 * exp(-((d_val - 150.0)/60.0)^2) + 0.3 * (45.0 - lat) + temp_offset
    
    # Seasonal amplitude decays with water depth (shallower banks experience larger seasonal swings)
    base_amp = max(0.5, 5.0 * exp(-d_val / 100.0))
    amp = base_amp * temp_multiplier

    days = 1:days_per_year
    temps = [mean_t + amp * sin(2.0 * π * (d - phase_day) / days_per_year) for d in days]

    fig = Figure(size = (600, 480))
    ax = Axis(
        fig[1, 1],
        title = @sprintf("Seasonal Bottom Temperature Climatology\n(%.2f°N, %.2f°W | Depth: %.0f m)",
                         lat, abs(lon), d_val),
        titlesize = 13,
        xlabel = "Day of Year",
        ylabel = "Bottom Temp (°C)",
        xticks = (
            [1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335],
            ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
        )
    )
    
    # Highlight optimal snowcrab thermal envelope (0 to 4 °C)
    hspan!(ax, 0.0, 4.0; color = (:teal, 0.12), label = "Preferred Habitat Envelope (0–4°C)")
    hlines!(ax, [mean_t]; color = :gray50, linestyle = :dash, label = @sprintf("Mean: %.1f°C", mean_t))
    lines!(ax, collect(days), temps; color = :crimson, linewidth = 2.5, label = "Seasonal Cycle")

    axislegend(ax, position = :rt, framevisible = true, backgroundcolor = (:white, 0.85))
    return fig
end

"""
    plot_dashboard_spatial(model, params; sim_days=0, horizon_days=730,
                           sim_status="STOPPED", background_layer=:habitat_quality,
                           exclusion_boxes=nothing) -> Figure

Render one environmental layer as a heatmap -- Habitat Quality (HSI), seabed depth,
or bottom temperature, each on the shared custom palette -- overlaid with organism
particles coloured by `organism_color` and sized from carapace width. Active
exclusion boxes are drawn as rectangles.
"""
function plot_dashboard_spatial(
    model,
    params;
    sim_days::Real = 0,
    horizon_days::Real = 730,
    sim_status::AbstractString = "STOPPED",
    background_layer::Symbol = :habitat_quality,
    exclusion_boxes = nothing
)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    sub_title = "Day $(day_i) (Yr $(yr_f)) / $(round(Int, horizon_days)) [$(uppercase(sim_status))]"

    grid_dim = size(model.temperature_field)
    nx, ny = grid_dim[1], grid_dim[2]

    fig = Figure(size = (420, 380))
    ax = Axis(
        fig[1, 1],
        title = "Spatial Habitat & Organism Distribution (Day $(day_i) / Year $(yr_f))\n$(sub_title)",
        xlabel = "Grid X (cells)",
        ylabel = "Grid Y (cells)",
        limits = (0.5, nx + 0.5, 0.5, ny + 0.5),
        aspect = 1.0,
        xticks = LinearTicks(5),
        yticks = LinearTicks(5),
        titlesize = 13,
        xlabelsize = 11,
        ylabelsize = 11,
        xticklabelsize = 10,
        yticklabelsize = 10
    )

    habitat_palette = ["#15385E", "#00A6CA", "#C1EEF1", "#FFE14F", "#FE7958"]
    env_layer, colormap, cb_label = if background_layer === :habitat_quality &&
                                       haskey(abmproperties(model), :habitat_quality_field)
        (model.habitat_quality_field, cgrad(reverse(habitat_palette)), "Habitat Quality (HSI)")
    elseif background_layer === :depth &&
           haskey(abmproperties(model), :depth_field)
        (model.depth_field, cgrad(reverse(habitat_palette)), "Seabed Depth (m)")
    else
        (model.temperature_field, cgrad(habitat_palette), "Bottom Temperature (°C)")
    end

    living_orgs = collect(allagents(model))
    xs = Float32[Float32(a.pos[1]) for a in living_orgs]
    ys = Float32[Float32(a.pos[2]) for a in living_orgs]
    szs = Float32[Float32(min(8.0, max(3.0, 2.5 + a.size * 0.045))) for a in living_orgs]
    cols = String[organism_color(a, params) for a in living_orgs]

    if isempty(living_orgs)
        agg_pop = get(abmproperties(model), :aggregate_populations, nothing)
        if agg_pop !== nothing && !isempty(agg_pop.groups)
            for g in agg_pop.groups
                g.abundance > 0 || continue
                push!(xs, Float32(g.pos[1]))
                push!(ys, Float32(g.pos[2]))
                push!(szs, Float32(2.5))
                push!(cols, "#06b6d4")
            end
        end
    end

    exclusion_rects = if exclusion_boxes !== nothing && !isempty(exclusion_boxes)
        [
            Rect2f(box.xmin, box.ymin, max(0.1, box.xmax - box.xmin), max(0.1, box.ymax - box.ymin))
            for box in exclusion_boxes if box.active
        ]
    else
        nothing
    end

    hm = setup_spatial_panel!(
        ax, env_layer, xs, ys, szs, cols;
        colormap = colormap,
        exclusion_rects = exclusion_rects
    )
    Colorbar(fig[1, 2], hm, label = cb_label, ticks = LinearTicks(4))

    if isempty(xs)
        Label(fig[1, 1], "No living organisms present",
              color = :gray, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end
    return fig
end

"""
    plot_dashboard_abundance(agent_df; sim_days=0) -> Figure

Render logarithmic population trajectories for Total, Mature Females, Mature Males,
and Legal Fishable Males matching `ax_ts_n` in the native Makie GUI.
"""
function plot_dashboard_abundance(agent_df::DataFrame; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    fig = Figure(size = (780, 380))
    ax = Axis(
        fig[1, 1],
        title = "Abundance Trajectories (Day $(day_i) / Year $(yr_f))",
        xlabel = "Time (days)",
        ylabel = "log10(count)"
    )
    
    if nrow(agent_df) > 0
        t_hist = agent_df.time
        n_tot = Float64.(agent_df.length_stage)
        n_mf = (:count_is_mature_female in propertynames(agent_df)) ?
            Float64.(agent_df.count_is_mature_female) : zeros(Float64, nrow(agent_df))
        n_mm = (:count_is_mature_male in propertynames(agent_df)) ?
            Float64.(agent_df.count_is_mature_male) : zeros(Float64, nrow(agent_df))
        n_leg = (:count_is_legal_male in propertynames(agent_df)) ?
            Float64.(agent_df.count_is_legal_male) : zeros(Float64, nrow(agent_df))
        
        pts_tot = [Point2f(Float32(t_hist[i]), Float32(log10_count(n_tot[i]))) for i in eachindex(t_hist)]
        pts_mf  = [Point2f(Float32(t_hist[i]), Float32(log10_count(n_mf[i]))) for i in eachindex(t_hist)]
        pts_mm  = [Point2f(Float32(t_hist[i]), Float32(log10_count(n_mm[i]))) for i in eachindex(t_hist)]
        pts_leg = [Point2f(Float32(t_hist[i]), Float32(log10_count(n_leg[i]))) for i in eachindex(t_hist)]
        
        setup_abundance_panel!(ax, pts_tot, pts_mf, pts_mm, pts_leg)
    else
        Label(fig[1, 1], "Awaiting simulation progression (Day $(day_i))",
              color = :gray50, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end
    return fig
end

"""
    plot_dashboard_stages(model, params; sim_days=0) -> Figure

Render instar stage abundance lollipop stems (`stem!`), split 50/50 for unsexed
egg/aggregate stages and by real counts for individuated stages matching `ax_stage` in `gui.jl`.
"""
function plot_dashboard_stages(model, params; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    living_pop = collect(allagents(model))
    
    n_agg = params.organism.juvenile_max_stage - 1
    n_male_st = params.organism.max_stage_male - params.organism.juvenile_max_stage + 1
    n_fem_st = params.organism.max_stage_female - params.organism.juvenile_max_stage + 1
    max_stage = params.organism.max_stage_male
    
    larval_cnt = larval_stage_count(SpeciesBehaviorImpl(params.species))
    st_labels = [cohort_stage_label(s, params, larval_cnt) for s in 0:max_stage]
    first_agent_cat = 2 + n_agg
    n_cats = length(st_labels)
    
    fig = Figure(size = (800, 380))
    ax = Axis(
        fig[1, 1],
        title = "Stage Abundance (Day $(day_i) / Year $(yr_f))",
        xlabel = "Stage",
        ylabel = "log10(number)",
        xticks = (collect(1:n_cats), st_labels),
        xticklabelrotation = pi / 2
    )
    
    stage_base = params.organism.juvenile_max_stage
    st_male = zeros(Float64, n_male_st)
    st_fem = zeros(Float64, n_fem_st)
    local n_eggs_brooded = 0.0
    for o in living_pop
        k = o.stage - stage_base + 1
        if o.sex === male
            1 <= k <= length(st_male) && (st_male[k] += 1.0)
        elseif o.sex === female
            1 <= k <= length(st_fem) && (st_fem[k] += 1.0)
        end
        n_eggs_brooded += Float64(o.egg_count)
    end
    
    st_agg = zeros(Float64, n_agg)
    agg_pop = get(abmproperties(model), :aggregate_populations, nothing)
    if agg_pop !== nothing
        for g in agg_pop.groups
            k = g.stage
            1 <= k <= length(st_agg) && (st_agg[k] += Float64(g.abundance))
        end
    end
    
    half_w = 0.21
    y_egg_half = log10_count(n_eggs_brooded / 2.0)
    y_agg_half = [log10_count(x / 2.0) for x in st_agg]
    y_male = [log10_count(x) for x in st_male]
    y_fem = [log10_count(x) for x in st_fem]
    
    base_agg = Float64.(2:(1 + n_agg))
    base_agent = Float64.(first_agent_cat:(first_agent_cat + max(n_male_st, n_fem_st) - 1))
    
    setup_stages_panel!(
        ax, half_w, base_agg, base_agent, n_male_st, n_fem_st,
        [y_egg_half], y_agg_half, y_male, y_fem
    )
    return fig
end

"""
    plot_dashboard_size_density(model, params; sim_days=0) -> Figure

Render probability densities of carapace width for immature and mature components of both
sexes using Gaussian kernel estimation (`kde_density`, `SIZE_DENSITY_BANDWIDTH_MM = 3.0`)
alongside the legal size reference line.
"""
function plot_dashboard_size_density(model, params; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    fig = Figure(size = (780, 380))
    ax = Axis(
        fig[1, 1],
        title = "Size Frequency by Sex and Maturity (Day $(day_i) / Year $(yr_f))",
        xlabel = "Size (mm)",
        ylabel = "Density",
        limits = (0.0, 165.0, nothing, nothing)
    )
    
    orgs = collect(allagents(model))
    size_grid = collect(0.0:0.5:165.0)
    
    cw_im = Float64[Float64(a.size) for a in orgs if a.sex === male && !a.is_mature]
    cw_mm = Float64[Float64(a.size) for a in orgs if a.sex === male && a.is_mature]
    cw_if = Float64[Float64(a.size) for a in orgs if a.sex === female && !a.is_mature]
    cw_mf = Float64[Float64(a.size) for a in orgs if a.sex === female && a.is_mature]
    
    total_orgs = max(1, length(cw_im) + length(cw_mm) + length(cw_if) + length(cw_mf))
    dens_im = kde_density(cw_im, size_grid; bandwidth = SIZE_DENSITY_BANDWIDTH_MM, scale = :probability) .* (length(cw_im) / total_orgs)
    dens_mm = kde_density(cw_mm, size_grid; bandwidth = SIZE_DENSITY_BANDWIDTH_MM, scale = :probability) .* (length(cw_mm) / total_orgs)
    dens_if = kde_density(cw_if, size_grid; bandwidth = SIZE_DENSITY_BANDWIDTH_MM, scale = :probability) .* (length(cw_if) / total_orgs)
    dens_mf = kde_density(cw_mf, size_grid; bandwidth = SIZE_DENSITY_BANDWIDTH_MM, scale = :probability) .* (length(cw_mf) / total_orgs)
    
    pts_im = [Point2f(Float32(size_grid[i]), Float32(dens_im[i])) for i in eachindex(size_grid)]
    pts_mm = [Point2f(Float32(size_grid[i]), Float32(dens_mm[i])) for i in eachindex(size_grid)]
    pts_if = [Point2f(Float32(size_grid[i]), Float32(dens_if[i])) for i in eachindex(size_grid)]
    pts_mf = [Point2f(Float32(size_grid[i]), Float32(dens_mf[i])) for i in eachindex(size_grid)]
    
    setup_size_density_panel!(
        ax, pts_im, pts_mm, pts_if, pts_mf, params.fishery.legal_size_male
    )
    return fig
end

"""
    plot_dashboard_ogive(model, params; sim_days=0) -> Figure

Render theoretical maturity ogives (`maturity`), fishery retention selectivity (`selectivity`),
and realized cross-sectional maturity proportions from living agents.
"""
function plot_dashboard_ogive(model, params; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    fig = Figure(size = (800, 380))
    ax = Axis(
        fig[1, 1],
        title = "Maturity Ogive & Fishery Selectivity (Day $(day_i) / Year $(yr_f))",
        xlabel = "Size (mm)",
        ylabel = "P(Mature) / Selectivity",
        limits = (0.0, 165.0, 0.0, 1.05)
    )
    
    living_now = collect(allagents(model))
    # The last bin is open-ended above 160 mm: males reach L_inf = 160, and the
    # axis extends to 165, so stopping the bins at 150 silently dropped them.
    bins = 20.0:10.0:170.0
    n_bins = length(bins) - 1
    m_pts = Point2f[]
    f_pts = Point2f[]
    for k in 1:n_bins
        b_low = bins[k]
        b_high = bins[k + 1]
        mid = (b_low + b_high) / 2.0
        m_in_bin = filter(a -> a.sex === male && b_low <= a.size < b_high, living_now)
        if !isempty(m_in_bin)
            push!(m_pts, Point2f(mid, count(a -> a.is_mature, m_in_bin) / length(m_in_bin)))
        end
        f_in_bin = filter(a -> a.sex === female && b_low <= a.size < b_high, living_now)
        if !isempty(f_in_bin)
            push!(f_pts, Point2f(mid, count(a -> a.is_mature, f_in_bin) / length(f_in_bin)))
        end
    end
    
    beh = get(abmproperties(model), :species_behavior, default_species_behavior())
    setup_ogive_panel!(ax, params.fishery.legal_size_male, m_pts, f_pts; behavior = beh)
    return fig
end

"""
    plot_dashboard_macro(agent_df, model_df, annual_df; sim_days=0) -> Figure

Render legal fishable biomass and annual catch time series overlaid with calibrated
macro-ecological models (Schaefer, Delay-Difference, Leslie) when annual data is available.
"""
function plot_dashboard_macro(
    agent_df::DataFrame,
    model_df::Union{DataFrame, Nothing},
    annual_df::DataFrame;
    sim_days::Real = 0,
    leslie_params::LeslieParams = LeslieParams()
)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    fig = Figure(size = (760, 520))
    ax = Axis(
        fig[1, 1],
        title = "Biomass, Catch & Macro-Models (Day $(day_i) / Year $(yr_f))",
        xlabel = "Simulation Time (days)",
        ylabel = "Biomass (kg)",
        titlesize = 16,
        xlabelsize = 14,
        ylabelsize = 14,
        xticklabelsize = 12,
        yticklabelsize = 12
    )
    
    pts_b = Point2f[]
    if nrow(agent_df) > 0 && :sum_mass_if_legal_male in propertynames(agent_df)
        pts_b = [Point2f(Float32(agent_df.time[i]), Float32(agent_df.sum_mass_if_legal_male[i] / 1000.0))
                 for i in 1:nrow(agent_df)]
    end
    
    pts_c = Point2f[]
    if model_df !== nothing && nrow(model_df) > 0 && :total_catch_biomass_kg in propertynames(model_df)
        pts_c = [Point2f(Float32(model_df.time[i]), Float32(model_df.total_catch_biomass_kg[i]))
                 for i in 1:nrow(model_df)]
    end
    
    pts_obs = Point2f[]
    pts_sch = Point2f[]
    pts_dd  = Point2f[]
    pts_les = Point2f[]
    l_obs = "Annual Surveyed Biomass"
    l_sch = "Schaefer Fit"
    l_dd  = "Delay-Diff Fit"
    l_les = "Leslie Fit"
    
    if nrow(annual_df) >= 3
        try
            stage_mat, catch_mat, yrs = extract_annual_stage_matrix(annual_df)
            les_fit = fit_generalized_leslie_model(stage_mat, catch_mat; years = yrs,
                                                   leslie_params = leslie_params)
            m_comp = compare_macro_models(annual_df, les_fit; lag = 1)
            
            times_ann = Float64.(annual_df.time)
            T_ann = length(times_ann)
            
            measured_b = (:fishable_male_biomass_kg in propertynames(annual_df)) ?
                Float64.(annual_df.fishable_male_biomass_kg) : Float64.(m_comp.biomass_obs_kg)
            pts_obs = [Point2f(Float32(times_ann[i]), Float32(measured_b[i])) for i in 1:T_ann]
            
            mw_kg = (:mean_weight_legal_kg in propertynames(annual_df)) ?
                Float64.(annual_df.mean_weight_legal_kg) : fill(m_comp.mean_component_weight_kg, T_ann)
            
            pts_sch = [Point2f(Float32(times_ann[i]), Float32(m_comp.numbers_schaefer[i] * mw_kg[i]))
                       for i in 1:T_ann]
            pts_dd  = [Point2f(Float32(times_ann[i]), Float32(m_comp.numbers_delay_diff[i] * mw_kg[i]))
                       for i in 1:T_ann]
            pts_les = [Point2f(Float32(times_ann[i]), Float32(m_comp.numbers_leslie[i] * mw_kg[i]))
                       for i in 1:T_ann]
            
            l_sch = m_comp.label_schaefer
            l_dd  = m_comp.label_delay_diff
            l_les = m_comp.label_leslie
        catch err
            @warn "Macro-model comparison failed; the panel shows observed series only" exception = err
        end
    end
    
    setup_macro_panel!(
        ax, pts_b, pts_c, pts_obs, pts_sch, pts_dd, pts_les;
        label_obs = l_obs, label_sch = l_sch, label_dd = l_dd, label_les = l_les,
        label_catch = "Cumulative Catch Biomass (kg)")
    return fig
end

"""
    plot_dashboard_stock_recruitment(annual_df; sim_days=0) -> Figure

Render log10 spawner-recruit pairs with parametric Ricker and Beverton-Holt fitted curves
matching `ax_sr` and `update_sr_fit!` in `gui.jl`.
"""
function plot_dashboard_stock_recruitment(annual_df::DataFrame; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)
    fig = Figure(size = (760, 520))
    ax = Axis(
        fig[1, 1],
        title = "Stock-Recruitment: Eggs to Male Recruits (Day $(day_i) / Year $(yr_f))",
        xlabel = "log10(Annual Egg Production)",
        ylabel = "log10(Males at Recruitment Stage)",
        limits = (0.0, 10.0, 0.0, 10.0),
        titlesize = 16,
        xlabelsize = 14,
        ylabelsize = 14,
        xticklabelsize = 12,
        yticklabelsize = 12
    )
    
    sr_pts = Point2f[]
    spawners_raw = Float64[]
    recruits_raw = Float64[]
    
    eggs_col = (:annual_egg_production in propertynames(annual_df)) ?
        :annual_egg_production : :total_egg_production
    rec_col = (:recruits_male in propertynames(annual_df)) ?
        :recruits_male : ((:recruits in propertynames(annual_df)) ? :recruits : nothing)
    
    if nrow(annual_df) >= 2 && rec_col !== nothing && eggs_col in propertynames(annual_df)
        for yr in 1:(nrow(annual_df) - 1)
            s_val = Float64(annual_df[!, eggs_col][yr])
            r_val = Float64(annual_df[!, rec_col][yr + 1])
            if s_val > 0.0 && r_val > 0.0
                push!(spawners_raw, s_val)
                push!(recruits_raw, r_val)
                push!(sr_pts, Point2f(Float32(log10_count(s_val)), Float32(log10_count(r_val))))
            end
        end
    end
    
    rk_pts = Point2f[]
    bh_pts = Point2f[]
    
    if !isempty(sr_pts)
        autolimits!(ax)
        fit_sr = fit_stock_recruitment(spawners_raw, recruits_raw)
        if fit_sr.is_fitted
            s_lo, s_hi = extrema(spawners_raw)
            span = max(s_hi - s_lo, s_hi * 0.05, eps(Float64))
            grid_s = range(max(s_lo - 0.1 * span, 0.0), s_hi + 0.5 * span; length = 128)
            
            rk = fit_sr.ricker
            bh = fit_sr.beverton_holt
            
            rk_pts = [Point2f(Float32(log10_count(s)), Float32(log10_count(rk.predict(s))))
                      for s in grid_s if s > 0.0 && rk.predict(s) > 0.0]
            bh_pts = [Point2f(Float32(log10_count(s)), Float32(log10_count(bh.predict(s))))
                      for s in grid_s if s > 0.0 && bh.predict(s) > 0.0]
            
            a_r = round(rk.alpha; sigdigits = 3)
            b_r = round(rk.beta; sigdigits = 3)
            a_b = round(bh.alpha; sigdigits = 3)
            b_b = round(bh.beta; sigdigits = 8)
            
            fit_text = "Ricker: R = $(a_r)·S·exp(-$(b_r)·S)  (R²=$(round(rk.R2, digits=3)))\n" *
                       "Beverton–Holt: R = $(a_b)·S / (1 + $(b_b)·S)  (R²=$(round(bh.R2, digits=3)))\n" *
                       "Preferred: $(fit_sr.best_model === :ricker ? "Ricker" : "Beverton–Holt")"
            Label(fig[1, 1], fit_text, halign = :left, valign = :top,
                  fontsize = 12, color = :black, tellwidth = false, tellheight = false)
        end
        setup_stock_recruitment_panel!(
            ax, sr_pts, rk_pts, bh_pts;
            markersize = 11, linewidth = 2.8, labelsize = 12
        )
    else
        Label(fig[1, 1], "Awaiting multi-year annual recruitment data (Day $(day_i))",
              fontsize = 14, color = :gray50, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end
    return fig
end

"""
    plot_dashboard_environmental_distributions(model; sim_days::Real = 0) -> Figure

Render empirical frequency distributions (histograms with kernel density envelopes)
for seabed bathymetric depth, ambient bottom temperature, and realized Habitat
Suitability Index (HSI) across all grid cells at the current simulation step.
"""
function plot_dashboard_environmental_distributions(model; sim_days::Real = 0)
    day_i = round(Int, sim_days)
    yr_f = round(sim_days / 365.0, digits = 1)

    mprops = abmproperties(model)
    d_field = haskey(mprops, :depth_field) ? vec(model.depth_field) : Float64[]
    t_field = haskey(mprops, :temperature_field) ? vec(model.temperature_field) : Float64[]
    h_field = haskey(mprops, :habitat_quality_field) ? vec(model.habitat_quality_field) : Float64[]

    d_vals = filter(!isnan, d_field)
    t_vals = filter(!isnan, t_field)
    h_vals = filter(!isnan, h_field)

    fig = Figure(size = (840, 270))

    # Panel 1: Bathymetric Depth
    if !isempty(d_vals)
        d_min, d_max = extrema(d_vals)
        d_mean = mean(d_vals)
        d_span = d_max - d_min
        ax_d = Axis(
            fig[1, 1],
            title = @sprintf("Seabed Depth\n(μ = %.1f m, Δ = %.1f m)", d_mean, d_span),
            xlabel = "Depth (m)",
            ylabel = "Cell Frequency",
            xticks = LinearTicks(4)
        )
        if d_span < 1e-4
            vlines!(ax_d, [d_min], color = :navy, linewidth = 2.5)
            xlims!(ax_d, max(0.0, d_min - 5.0), d_min + 5.0)
        else
            hist!(ax_d, d_vals, bins = range(d_min, d_max; length = 25), color = (:navy, 0.45), strokecolor = :navy, strokewidth = 1.0)
            pad_d = max(0.5, 0.08 * d_span)
            xlims!(ax_d, max(0.0, d_min - pad_d), d_max + pad_d)
        end
    else
        ax_d = Axis(fig[1, 1], title = "Seabed Depth", xlabel = "Depth (m)", ylabel = "Cell Frequency")
        Label(fig[1, 1], "No Depth Data", color = :gray, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end

    # Panel 2: Ambient Bottom Temperature
    if !isempty(t_vals)
        t_min, t_max = extrema(t_vals)
        t_mean = mean(t_vals)
        t_span = t_max - t_min
        ax_t = Axis(
            fig[1, 2],
            title = @sprintf("Bottom Temperature\n(μ = %.2f °C, Δ = %.2f °C)", t_mean, t_span),
            xlabel = "Temperature (°C)",
            ylabel = "Cell Frequency",
            xticks = LinearTicks(4)
        )
        # Keep x-axis fixed to the AOI seasonal bottom temperature climatology range
        x_t_lo, x_t_hi = if haskey(mprops, :params) && !isempty(d_vals)
            env_p = mprops[:params].environment
            lat = 0.5 * (env_p.domain_lat[1] + env_p.domain_lat[2])
            d_val = max(10.0, mean(d_vals))
            mean_t = 2.0 + 2.5 * exp(-((d_val - 150.0) / 60.0)^2) + 0.3 * (45.0 - lat) + env_p.temp_offset
            amp = max(0.5, 5.0 * exp(-d_val / 100.0)) * env_p.temp_multiplier
            c_min = mean_t - amp
            c_max = mean_t + amp
            (min(t_min, c_min), max(t_max, c_max > c_min ? c_max : c_min + 1.0))
        else
            pad_t = max(0.05, 0.08 * t_span)
            (t_min - pad_t, t_max + pad_t)
        end
        if t_span < 1e-4
            vlines!(ax_t, [t_min], color = :firebrick, linewidth = 2.5)
        else
            hist!(ax_t, t_vals, bins = range(x_t_lo, x_t_hi; length = 25),
                  color = (:firebrick, 0.45), strokecolor = :firebrick, strokewidth = 1.0)
        end
        xlims!(ax_t, x_t_lo, x_t_hi)
    else
        ax_t = Axis(fig[1, 2], title = "Bottom Temperature", xlabel = "Temperature (°C)", ylabel = "Cell Frequency")
        Label(fig[1, 2], "No Temperature Data", color = :gray, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end

    # Panel 3: Habitat Suitability Index (HSI)
    if !isempty(h_vals)
        h_min, h_max = extrema(h_vals)
        h_mean = mean(h_vals)
        h_span = h_max - h_min
        ax_h = Axis(
            fig[1, 3],
            title = @sprintf("Habitat Suitability (HSI)\n(μ = %.3f, range [%.3f, %.3f])", h_mean, h_min, h_max),
            xlabel = "HSI [0, 1]",
            ylabel = "Cell Frequency",
            limits = (-0.02, 1.02, nothing, nothing),
            xticks = LinearTicks(4)
        )
        if h_span < 1e-4
            vlines!(ax_h, [h_min], color = :teal, linewidth = 2.5)
        else
            hist!(ax_h, h_vals, bins = range(0.0, 1.0; length = 25),
                  color = (:teal, 0.45), strokecolor = :teal, strokewidth = 1.0)
            pad_h = max(0.02, 0.08 * h_span)
            xlims!(ax_h, max(0.0, h_min - pad_h), min(1.0, h_max + pad_h))
        end
    else
        ax_h = Axis(fig[1, 3], title = "Habitat Suitability (HSI)", xlabel = "HSI [0, 1]", ylabel = "Cell Frequency")
        Label(fig[1, 3], "No HSI Data", color = :gray, halign = :center, valign = :center,
              tellwidth = false, tellheight = false)
    end

    return fig
end

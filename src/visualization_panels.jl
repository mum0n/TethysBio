# ==============================================================================
# Agents.jl Native Visualizations and Animation Tools
# ==============================================================================

"""
    organism_color(org::Organism, params::IBMParameters)

Determine the discrete visualization color for an individual organism based
on its life history stage, sex, maturity, and reproductive status:
- Larval stages (`zoea`, `megalopa`): Amber (`#E69F00`)
- Benthic immature females: Pink (`#CC79A7`)
- Benthic immature males: Sky blue (`#56B4E9`)
- Adult ovigerous females carrying egg clutches: Crimson (`#D55E00`)
- Adult non-ovigerous females: Purple (`#785EF0`)
- Legal-sized adult males: Dark blue (`#003B73`)
- Sublegal adult males: Royal blue (`#0072B2`)

The legal/sublegal split uses `params.fishery.legal_size_male`, so a reconfigured
fishery recolors the map instead of silently disagreeing with the demographic
counts.

# Arguments
- `org::Organism`: Individual organism agent.
- `params::IBMParameters`: Active parameters supplying the adult size threshold
  and the legal male size.

# Returns
`String`: Hex color code for graphical representation.
"""
function organism_color(org::Organism, params::IBMParameters)
    if org.stage in (0, 1, 2, 3) || org.sex === undifferentiated
        return "#E69F00"
    elseif !is_adult(org)
        return (org.sex === female) ? "#CC79A7" : "#56B4E9"
    else
        if is_ovigerous(org)
            return "#D55E00"
        elseif org.sex === female
            return "#785EF0"
        else
            return is_legal_male(org, params.fishery.legal_size_male,
                                 params.organism.adult_size_threshold) ?
                    "#003B73" : "#0072B2"
        end
    end
end

"""
    organism_size(org::Organism; min_size=4.0, max_size=24.0)

Compute marker display size in points scaled from individual carapace width
(Size in mm):
``\\text{size} = \\min(\\max(Size / 4.0, min\\_size), max\\_size)``

# Arguments
- `org::Organism`: Individual organism agent.
- `min_size::Float64`: Minimum marker size in points (default: 4.0).
- `max_size::Float64`: Maximum marker size in points (default: 24.0).

# Returns
`Float64`: Display marker diameter in points.
"""
function organism_size(
    org::Organism;
    min_size::Float64 = 4.0,
    max_size::Float64 = 24.0
)
    s = org.size / 4.0
    return min(max(s, min_size), max_size)
end

"""
    organism_marker(org::Organism)

Select scatter marker shape based on sex classification:
- Female (`female`): Circle (`:circle`)
- Male (`male`): Square (`:rect`)
- Undifferentiated larvae (`undifferentiated`): Diamond (`:diamond`)

# Arguments
- `org::Organism`: Individual organism agent.

# Returns
`Symbol`: Marker shape symbol for Makie plotting.
"""
function organism_marker(org::Organism)
    if org.sex === female
        return :circle
    elseif org.sex === male
        return :rect
    else
        return :diamond
    end
end

"""
    organism_heatarray(model, field::Symbol=:temperature_field)

Extract a 2D matrix from the ABM spatial environment to serve as a background
heatarray for `Agents.abmplot` or `Agents.abmvideo`.

# Arguments
- `model`: Organism simulation model.
- `field::Symbol`: Environmental field name (`:temperature_field` or
  `:food_availability_field`, default: `:temperature_field`).

# Returns
`Matrix{Float64}`: 2D spatial property array.
"""
function organism_heatarray(model, field::Symbol = :temperature_field)
    if field in (:temperature, :temp, :temperature_field)
        return model.temperature_field
    elseif field in (:food, :food_availability, :food_availability_field)
        return model.food_availability_field
    else
        error("Unknown heatarray field: $(field). Supported: :temperature, :food")
    end
end

"""
    plot_abm_summary(model; heat_field=:temperature, output_path=nothing,
                     figure_size=(800, 800), title="Organism Spatial Ecosystem")

Render a publication-ready spatial ABM summary snapshot of the organism population
using `Agents.abmplot` over the specified environmental landscape (temperature or food).

# Arguments
- `model`: Configured organism simulation model.
- `heat_field::Union{Symbol, String}`: Environmental field (`:temperature` or `:food`).
- `output_path::Union{String, Nothing}`: Optional destination file path to save figure.
- `figure_size::Tuple{Int, Int}`: Figure dimensions in pixels (default: (800, 800)).
- `title::String`: Plot title.

# Returns
`CairoMakie.Figure`: The generated Makie figure object.
"""
function plot_abm_summary(
    model;
    heat_field::Union{Symbol, String} = :temperature,
    output_path::Union{String, Nothing} = nothing,
    figure_size::Tuple{Int, Int} = (800, 800),
    title::String = "Organism Spatial Ecosystem"
)
    field_sym = Symbol(heat_field)
    cbar_label = if field_sym in (:food, :food_availability, :food_availability_field)
        "Benthic Food Density"
    else
        "Bottom Temperature (°C)"
    end

    heat_fn = m -> organism_heatarray(m, field_sym)
    n_organisms = nagents(model)
    sim_time = hasproperty(model, :current_time) ? model.current_time : 0.0

    full_title = "$(title) (Day $(round(sim_time, digits=1)), Living Organisms: $(n_organisms))"

    fig, ax, abmobs = Agents.abmplot(
        model;
        agent_color = org -> organism_color(org, model.params),
        agent_size = organism_size,
        agent_marker = organism_marker,
        heatarray = heat_fn,
        add_colorbar = true,
        colorbar_label = cbar_label,
        figure = (size = figure_size,),
        axis = (title = full_title, titlealign = :left)
    )

    if output_path !== nothing
        mkpath(dirname(abspath(output_path)))
        save(output_path, fig)
    end

    return fig
end

"""
    animate_organism_simulation(model; filepath="organism_animation.mp4",
                                frames=120, dt=2, framerate=15,
                                heat_field=:temperature, figure_size=(700, 700),
                                title="Organism Ecosystem Dynamics")

Record an animated video or GIF of the spatial simulation evolution using
`Agents.abmvideo`, rendering organism movement, growth, development, and reproduction
over the dynamic environmental field.

# Arguments
- `model`: Configured organism model to simulate and record.
- `filepath::String`: Destination path for video file (`.mp4`, `.gif`, or `.webm`).
- `frames::Int`: Number of animation frames to record (default: 120).
- `dt::Int`: Simulation days advanced per animation frame (default: 2).
- `framerate::Int`: Playback framerate in frames per second (default: 15).
- `heat_field::Union{Symbol, String}`: Environmental background field (`:temperature` or `:food`).
- `figure_size::Tuple{Int, Int}`: Resolution of animation frames (default: (700, 700)).
- `title::String`: Base title prefix.

# Returns
`String`: Absolute path to the recorded animation file.
"""
function animate_organism_simulation(
    model;
    filepath = "organism_animation.mp4",
    frames = 120,
    dt = 2,
    framerate = 15,
    heat_field = :temperature,
    figure_size = (700, 700),
    title = "Organism Ecosystem Dynamics"
)
    heat_fn = m -> organism_heatarray(m, Symbol(heat_field))
    mkpath(dirname(abspath(filepath)))
    Agents.abmvideo(
        filepath,
        model;
        frames = frames,
        dt = dt,
        framerate = framerate,
        heatarray = heat_fn,
        figure = (size = figure_size,),
        title = title,
        agent_color = org -> organism_color(org, model.params),
        agent_size = organism_size,
        agent_marker = organism_marker
    )
    return filepath
end

"""
    plot_functional_relationships(params_list::Vector{IBMParameters};
                                  type=:maturity, label_prefix="Set", ...)

Render parameterized process curves across different parameter sets, for comparing
configurations side by side.

# Arguments
- `params_list::Vector{IBMParameters}`: List of parameter profiles.
- `type::Symbol`: `:maturity`, `:fecundity`, `:selectivity`, or `:growth`.
- `label_prefix::String`: Legend prefix for each parameter set.

# Notes
The species-level functions take a `SpeciesParams`, not a whole `IBMParameters`;
this extracts the species section so a caller can pass the parameter object the
model actually holds. It previously passed the whole `IBMParameters`, so every
branch raised a `TypeError`.

# Returns
`CairoMakie.Figure`: Visualized functional relationship curves.
"""
function plot_functional_relationships(
    params_list::Vector{IBMParameters};
    type::Symbol = :maturity,
    label_prefix::String = "Set",
    title::Union{String, Nothing} = nothing,
    xlabel::Union{String, Nothing} = nothing,
    ylabel::Union{String, Nothing} = nothing
)
    fig = Figure(size = (800, 600))

    if type === :maturity
        title_str = title !== nothing ? title : "Maturity Ogives (Functional Space)"
        xlabel_str = xlabel !== nothing ? xlabel : "Size (mm)"
        ylabel_str = ylabel !== nothing ? ylabel : "P(Mature)"
        ax = Axis(fig[1, 1], title = title_str, xlabel = xlabel_str, ylabel = ylabel_str)

        size_vals = exp.(range(log(10.0), log(250.0), length = 100))
        for (i, params) in enumerate(params_list)
            probs = [
                maturity(sz; params = params.species, deterministic = true)
                for sz in size_vals
            ]
            lines!(ax, size_vals, probs, label = "$(label_prefix)$i", linewidth = 2.5)
        end
        axislegend(ax, position = :rb)

    elseif type === :fecundity
        title_str = title !== nothing ? title : "Fecundity Curves (Functional Space)"
        xlabel_str = xlabel !== nothing ? xlabel : "Size (mm)"
        ylabel_str = ylabel !== nothing ? ylabel : "Total Eggs"
        ax = Axis(fig[1, 1], title = title_str, xlabel = xlabel_str, ylabel = ylabel_str)

        size_vals = collect(10.0:5.0:250.0)
        for (i, params) in enumerate(params_list)
            eggs = [fecundity(sz; fecundity_parameterization = "moncton",
                              is_primiparous = true, params = params.species,
                              deterministic = true) for sz in size_vals]
            lines!(ax, size_vals, eggs, label = "$(label_prefix)$i", linewidth = 2.5)
        end
        axislegend(ax, position = :lt)

    elseif type === :selectivity
        title_str = title !== nothing ? title : "Fishery Selectivity (Functional Space)"
        xlabel_str = xlabel !== nothing ? xlabel : "Size (mm)"
        ylabel_str = ylabel !== nothing ? ylabel : "Retention Probability"
        ax = Axis(fig[1, 1], title = title_str, xlabel = xlabel_str, ylabel = ylabel_str)

        size_vals = collect(20.0:2.0:180.0)
        for (i, params) in enumerate(params_list)
            probs = selectivity.(size_vals; params = params.species)
            lines!(ax, size_vals, probs, label = "$(label_prefix)$i", linewidth = 2.5)
        end
        axislegend(ax, position = :rb)

    elseif type === :growth
        title_str = title !== nothing ? title : "Growth Schedules (Functional Space)"
        xlabel_str = xlabel !== nothing ? xlabel : "Stage"
        ylabel_str = ylabel !== nothing ? ylabel : "Carapace Width (mm)"
        ax = Axis(fig[1, 1], title = title_str, xlabel = xlabel_str, ylabel = ylabel_str)

        stage_vals = collect(4:10)
        for (i, params) in enumerate(params_list)
            behavior = SpeciesBehaviorImpl(params.species)
            schedule = growth_schedule(behavior)
            rows = filter(r -> r.stage in stage_vals, eachrow(schedule))
            lines!(
                ax,
                [r.stage for r in rows],
                [r.size_male_med for r in rows],
                label = "$(label_prefix)$i", linewidth = 2.5
            )
        end
        axislegend(ax, position = :lt)

    else
        error("Unsupported functional type: $type. Use :maturity, :fecundity, :selectivity, or :growth.")
    end

    return fig
end

const COUNT_PLOT_FLOOR = 1.0
log10_count(n::Real) = log10(max(n, COUNT_PLOT_FLOOR))
const GUI_EARLY_STAGES = FIRST_COHORT_STAGE:3
const SEX_DENSITY_ALPHA = 0.45
const SIZE_DENSITY_BANDWIDTH_MM = 3.0
const PELAGIC_STAGE_LABELS = ("z1", "z2", "m")

function create_empty_annual_data()
    df = empty_annual_production()
    df.recruits = Float64[]
    df.recruits_male = Float64[]
    df.cumulative_catch = Float64[]
    df.mean_weight_legal_kg = Float64[]
    df.mean_weight_male_kg = Float64[]
    df.mean_weight_female_kg = Float64[]
    df.mean_weight_total_kg = Float64[]
    return df
end

function kde_density(sizes, grid;
    bandwidth = SIZE_DENSITY_BANDWIDTH_MM, scale::Symbol = :probability)
    scale in (:probability, :count) ||
        error("scale must be :probability or :count, got $scale")
    vals = [Float64(s) for s in sizes if isfinite(s)]
    n = length(vals)
    out = zeros(Float64, length(grid))
    n == 0 && return out
    h = Float64(bandwidth)
    h > 0 || error("bandwidth must be positive, got $h")
    k = 1 / (h * sqrt(2 * pi))
    for s in vals
        @inbounds for (i, x) in enumerate(grid)
            z = (x - s) / h
            out[i] += k * exp(-0.5 * z * z)
        end
    end
    return scale === :probability ? out ./ n : out
end

function cohort_stage_label(stage::Integer, params, larval_count::Integer)
    labels = params.organism.stage_labels
    idx = stage + 1
    if 1 <= idx <= length(labels)
        return String(labels[idx])
    end
    return stage < larval_count ? string(stage) : string(stage - larval_count + 1)
end

function stem!(ax, xs::AbstractVector{<:Real}, ys; color = :black, markersize = 7,
    linewidth = 2.0, label = nothing)
    xs32 = Float32.(xs)
    if ys isa Observable
        segs = lift(ys) do v
            pts = Point2f[]
            for i in eachindex(xs32)
                push!(pts, Point2f(xs32[i], 0.0f0))
                push!(pts, Point2f(xs32[i], Float32(v[i])))
            end
            pts
        end
        tops = lift(ys) do v
            [Point2f(xs32[i], Float32(v[i])) for i in eachindex(xs32)]
        end
        linesegments!(ax, segs; color = color, linewidth = linewidth, label = label)
        scatter!(ax, tops; color = color, markersize = markersize)
    else
        pts = Point2f[]
        tops = Point2f[]
        for i in eachindex(xs32)
            push!(pts, Point2f(xs32[i], 0.0f0))
            push!(pts, Point2f(xs32[i], Float32(ys[i])))
            push!(tops, Point2f(xs32[i], Float32(ys[i])))
        end
        linesegments!(ax, pts; color = color, linewidth = linewidth, label = label)
        scatter!(ax, tops; color = color, markersize = markersize)
    end
end

# ------------------------------------------------------------------------------
# Shared Dashboard Panel Setup Kernels (Common across GUI and Notebooks)
# ------------------------------------------------------------------------------


"""
    setup_spatial_panel!(ax, env_field, xs, ys, sizes, colors)

Populate spatial thermal environment heatmap with `:thermal` colormap and
superimposed demographic agent particles. Accepts either Observables or Arrays.
"""
function setup_spatial_panel!(
    ax,
    env_field,
    xs,
    ys,
    sizes,
    colors;
    colormap = :thermal,
    colorrange = nothing,
    exclusion_lines = nothing,
    exclusion_rects = nothing
)
    cr = if colorrange !== nothing
        colorrange
    elseif env_field isa AbstractArray
        valid_vals = filter(!isnan, env_field)
        if isempty(valid_vals)
            (0.0, 1.0)
        else
            ext = extrema(valid_vals)
            ext[1] == ext[2] ? (ext[1] - 1.0, ext[2] + 1.0) : ext
        end
    else
        nothing
    end

    hm = if cr !== nothing
        heatmap!(ax, env_field; colormap = colormap, colorrange = cr, rasterize = 2)
    else
        heatmap!(ax, env_field; colormap = colormap, rasterize = 2)
    end

    if exclusion_rects !== nothing
        poly!(
            ax, exclusion_rects;
            color = RGBAf(1.0, 0.75, 0.0, 0.22),
            strokecolor = :darkorange,
            strokewidth = 2.0,
            linestyle = :dash
        )
    end

    pts = if xs isa Observable && ys isa Observable
        lift((x, y) -> [Point2f(x[i], y[i]) for i in 1:min(length(x), length(y))], xs, ys)
    elseif xs isa Observable
        xs
    else
        Point2f.(xs, ys)
    end

    color_obs = if colors isa Observable
        lift(c -> [parse(RGBf, s) for s in c], colors)
    else
        colors
    end

    scatter!(
        ax, pts;
        markersize = sizes,
        color = color_obs,
        strokewidth = 0.5,
        strokecolor = RGBAf(0.05f0, 0.05f0, 0.05f0, 0.85f0)
    )
    if exclusion_lines !== nothing
        linesegments!(ax, exclusion_lines; color = :crimson, linewidth = 2.5, linestyle = :dash)
    end
    return hm
end


"""
    setup_abundance_panel!(ax, ts_total, ts_females, ts_males, ts_legal)

Populate log10 abundance trajectories for Total, Mature Females, Mature Males,
and Legal Fishable Males. Accepts either Observables or Arrays.
"""
function setup_abundance_panel!(ax, ts_total, ts_females, ts_males, ts_legal)
    lines!(ax, ts_total, label = "Total Organisms", color = :royalblue, linewidth = 2.0)
    lines!(ax, ts_females, label = "Mature Females", color = :crimson, linewidth = 1.8)
    lines!(ax, ts_males, label = "Mature Males", color = :seagreen, linewidth = 1.8)
    lines!(ax, ts_legal, label = "Legal Fishable Males", color = :purple, linewidth = 2.0)
    return axislegend(
        ax, position = :rt, labelsize = 9, framevisible = true,
        framecolor = (:gray75, 0.6), backgroundcolor = (:white, 0.88),
        padding = (5, 5, 3, 3), margin = (6, 6, 6, 6), patchsize = (14, 8)
    )
end

"""
    setup_stages_panel!(ax, half_w, base_agg, base_agent, n_male_st, n_fem_st,
                        egg_y, agg_y, male_y, female_y)

Populate grouped stage abundance forest marks (`stem!`), splitting brooded egg
and early aggregate cohort stages 50/50 and individuated stages by sex.
"""
function setup_stages_panel!(ax, half_w, base_agg, base_agent, n_male_st, n_fem_st,
                             egg_y, agg_y, male_y, female_y)
    # Lines and dots for each stage, with male/female pairs for every instar.
    scatter!(ax, [1.0 - half_w], egg_y; color = :royalblue, label = "Males", markersize = 8)
    scatter!(ax, [1.0 + half_w], egg_y; color = :crimson, label = "Females", markersize = 8)
    lines!(ax, base_agg .- half_w, agg_y; color = :royalblue, linewidth = 1.5)
    scatter!(ax, base_agg .- half_w, agg_y; color = :royalblue, markersize = 8)
    lines!(ax, base_agg .+ half_w, agg_y; color = :crimson, linewidth = 1.5)
    scatter!(ax, base_agg .+ half_w, agg_y; color = :crimson, markersize = 8)
    lines!(ax, base_agent[1:n_male_st] .- half_w, male_y; color = :royalblue, linewidth = 1.5)
    scatter!(ax, base_agent[1:n_male_st] .- half_w, male_y; color = :royalblue, markersize = 8)
    lines!(ax, base_agent[1:n_fem_st] .+ half_w, female_y; color = :crimson, linewidth = 1.5)
    scatter!(ax, base_agent[1:n_fem_st] .+ half_w, female_y; color = :crimson, markersize = 8)
    return axislegend(
        ax, position = :rt, labelsize = 9, framevisible = true,
        framecolor = (:gray75, 0.6), backgroundcolor = (:white, 0.88),
        padding = (5, 5, 3, 3), margin = (6, 6, 6, 6), patchsize = (14, 8)
    )
end

"""
    setup_size_density_panel!(ax, imm_m, mat_m, imm_f, mat_f, legal_size; peak = nothing)

Populate normalized size probability densities for immature/mature males and females
alongside the legal size reference line.
"""
function setup_size_density_panel!(ax, imm_m, mat_m, imm_f, mat_f, legal_size; peak = nothing)
    lines!(ax, imm_m; color = :royalblue, linewidth = 1.5, linestyle = :dash, label = "Immature Males")
    lines!(ax, mat_m; color = :slategrey, linewidth = 2.2, label = "Mature Males")
    lines!(ax, imm_f; color = :crimson, linewidth = 1.5, linestyle = :dash, label = "Immature Females")
    lines!(ax, mat_f; color = :darkorange, linewidth = 2.2, label = "Mature Females")
    
    if legal_size isa Observable
        peak_obs = peak === nothing ? Observable(1.0f0) : peak
        legal_line = lift(legal_size, peak_obs) do size, max_density
            Point2f[Point2f(size, 0.0), Point2f(size, max_density)]
        end
        lines!(ax, legal_line; color = :purple, linewidth = 1.5,
            linestyle = :dot, label = "Legal size (male)")
    elseif peak !== nothing
        vlines!(ax, legal_size, 0.0f0, peak;
                color = :purple, linewidth = 1.5, linestyle = :dot, label = "Legal size (male)")
    else
        vlines!(ax, [legal_size];
                color = :purple, linewidth = 1.5, linestyle = :dot, label = "Legal size (male)")
    end
    return axislegend(
        ax, position = :rt, labelsize = 9, framevisible = true,
        framecolor = (:gray75, 0.6), backgroundcolor = (:white, 0.88),
        padding = (5, 5, 3, 3), margin = (6, 6, 6, 6), patchsize = (14, 8)
    )
end

"""
    setup_ogive_panel!(ax, legal_size, realized_males, realized_females)

Populate theoretical maturity curves, selectivity retention, and realized binned observations.
"""
function setup_ogive_panel!(ax, legal_size, realized_males, realized_females;
                            behavior = default_species_behavior())
    cw_ref = 20.0:1.0:140.0
    lines!(ax, cw_ref, [maturity(behavior, 0, log(c); deterministic = true) for c in cw_ref],
           color = :black, linewidth = 2.0, label = "Theoretical Male")
    lines!(ax, cw_ref, [maturity(behavior, 1, log(c); deterministic = true) for c in cw_ref],
           color = :grey40, linewidth = 2.0, linestyle = :dash, label = "Theoretical Female")
    # The empirical markers estimate "has ever matured", so the cumulative curve
    # is the like-for-like theoretical reference; the per-ecdysis curve is kept
    # because its parameters are the ones the species ogive defines.
    cum_male, cum_female = cumulative_maturity_curves(collect(cw_ref); behavior = behavior)
    lines!(ax, cw_ref, cum_male, color = :black, linewidth = 1.2,
           linestyle = :dot, label = "Cumulative Male")
    lines!(ax, cw_ref, cum_female, color = :grey40, linewidth = 1.2,
           linestyle = :dashdot, label = "Cumulative Female")
    selectivity_curve = if legal_size isa Observable
        lift(s50 -> [selectivity(behavior, c; s50 = s50) for c in cw_ref], legal_size)
    else
        [selectivity(behavior, c; s50 = legal_size) for c in cw_ref]
    end
    lines!(ax, cw_ref, selectivity_curve,
           color = :purple, linewidth = 2.0, label = "Theoretical S(L)")
    
    scatter!(ax, realized_males, color = :royalblue, markersize = 8, label = "Realized Males")
    scatter!(ax, realized_females, color = :crimson, markersize = 8, label = "Realized Females")
    return axislegend(
        ax, position = :lt, labelsize = 9, framevisible = true,
        framecolor = (:gray75, 0.6), backgroundcolor = (:white, 0.88),
        padding = (5, 5, 3, 3), margin = (6, 6, 6, 6), patchsize = (14, 8)
    )
end

"""
    setup_macro_panel!(ax, ts_biomass, ts_catch, obs_pts, sch_pts, dd_pts, les_pts;
                       label_obs = "Annual Surveyed Biomass", label_sch = "Schaefer Fit",
                       label_dd = "Delay-Diff Fit", label_les = "Leslie Fit")

Populate biomass and catch trajectories alongside macro-ecological surplus production,
delay-difference, and Leslie model fits.
"""
function setup_macro_panel!(ax, ts_biomass, ts_catch, obs_pts, sch_pts, dd_pts, les_pts;
                            label_obs = "Annual Surveyed Biomass",
                            label_sch = "Schaefer Fit",
                            label_dd = "Delay-Diff Fit",
                            label_les = "Leslie Fit",
                            label_catch = "Annual Catch",
                            baseline_biomass = nothing)
    if baseline_biomass !== nothing
        lines!(ax, baseline_biomass, label = "Unzoned Baseline", color = (:gray, 0.6), linewidth = 1.6, linestyle = :dot)
    end
    lines!(ax, ts_biomass, label = "Legal Fishable Biomass", color = :purple, linewidth = 2.2)
    lines!(ax, ts_catch, label = label_catch, color = :darkorange, linewidth = 1.8, linestyle = :dash)
    scatter!(ax, obs_pts, color = :black, markersize = 8, label = label_obs)
    lines!(ax, sch_pts, color = :royalblue, linewidth = 2.0, linestyle = :dash, label = label_sch)
    lines!(ax, dd_pts, color = :seagreen, linewidth = 2.0, linestyle = :dashdot, label = label_dd)
    lines!(ax, les_pts, color = :darkorange, linewidth = 2.2, label = label_les)
    return axislegend(
        ax, position = :lt, labelsize = 9, framevisible = true,
        framecolor = (:gray75, 0.6), backgroundcolor = (:white, 0.88),
        padding = (5, 5, 3, 3), margin = (6, 6, 6, 6), patchsize = (14, 8)
    )
end

"""
    setup_stock_recruitment_panel!(ax, sr_pts, ricker_pts, bh_pts)

Populate realized log10 spawner-recruit points and fitted Ricker and Beverton-Holt curves.
"""
function setup_stock_recruitment_panel!(
    ax,
    sr_pts,
    ricker_pts,
    bh_pts;
    markersize = 12,
    linewidth = 3.0,
    labelsize = 10
)
    scatter!(
        ax, sr_pts;
        color = :seagreen,
        markersize = markersize,
        strokewidth = 1.0,
        strokecolor = :black,
        label = "Realized Male Recruits"
    )
    lines!(ax, ricker_pts; color = :crimson, linewidth = linewidth, label = "Ricker Fit")
    lines!(
        ax, bh_pts;
        color = :royalblue,
        linewidth = linewidth,
        linestyle = :dash,
        label = "Beverton�Holt Fit"
    )
    return axislegend(
        ax;
        position = :rb,
        labelsize = labelsize,
        framevisible = true,
        framecolor = (:gray75, 0.6),
        backgroundcolor = (:white, 0.88),
        padding = (6, 6, 4, 4),
        margin = (8, 8, 8, 8),
        patchsize = (18, 10)
    )
end

"""
    COLUMN_GAP

Space reserved between the figure's columns, in pixels. Makie inserts its own gap
as well; this is subtracted so the two plotting columns still fit inside the window
once the figure's default gap is accounted for.
"""

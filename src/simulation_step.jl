"""
    refresh_local_crowding!(model)

Partition the domain into coarse `B x B` tiles (`B = local_crowding_box_size`, or
`round(Int, grid_nx / 5)` when `<= 0`) and compute the ratio of empirically measured
benthic density (`stage >= 11` or `is_mature`) to `benthic_carrying_capacity_density`
in each tile in `O(N)` time.
"""
function refresh_local_crowding!(model)
    env = model.params.environment
    sim = model.params.simulation
    nx, ny = size(model.temperature_field)
    raw_B = env.local_crowding_box_size
    B = max(1, min(nx, ny, raw_B > 0 ? raw_B : round(Int, min(nx, ny) / 5)))
    nbx = max(1, cld(nx, B))
    nby = max(1, cld(ny, B))
    counts = zeros(Float64, nbx, nby)
    for org in allagents(model)
        (org.stage >= EMPIRICALLY_MEASURED_STAGE || org.is_mature) || continue
        tx = clamp(fld(org.pos[1] - 1, B) + 1, 1, nbx)
        ty = clamp(fld(org.pos[2] - 1, B) + 1, 1, nby)
        counts[tx, ty] += 1.0
    end
    tile_area_km2 = max(1.0e-9, ((B * max(0.01, sim.unit_meters))^2) / 1.0e6)
    k_den = max(1.0e-6, env.benthic_carrying_capacity_density)
    ratios = (counts ./ tile_area_km2) ./ k_den
    props = abmproperties(model)
    props[:crowding_ratios] = ratios
    props[:crowding_box_size] = B
    props[:crowding_tile_delta] = (1.0 / tile_area_km2) / k_den
    return ratios
end

function decrement_local_crowding!(org::Organism, model)
    (org.stage >= EMPIRICALLY_MEASURED_STAGE || org.is_mature) || return nothing
    props = abmproperties(model)
    ratios = get(props, :crowding_ratios, nothing)
    ratios === nothing && return nothing
    B = get(props, :crowding_box_size, 1)::Int
    delta = get(props, :crowding_tile_delta, 0.0)::Float64
    nbx, nby = size(ratios)
    tx = clamp(fld(org.pos[1] - 1, B) + 1, 1, nbx)
    ty = clamp(fld(org.pos[2] - 1, B) + 1, 1, nby)
    ratios[tx, ty] = max(0.0, ratios[tx, ty] - delta)
    return nothing
end

function local_crowding_ratio(pos::Tuple{Int, Int}, model)::Float64
    props = abmproperties(model)
    ratios = get(props, :crowding_ratios, nothing)
    ratios === nothing && return 0.0
    B = get(props, :crowding_box_size, 1)::Int
    nbx, nby = size(ratios)
    # Bilinear interpolation across B x B tile centers for C^0 continuity
    fx = clamp((pos[1] - 0.5) / B + 0.5, 1.0, Float64(nbx))
    fy = clamp((pos[2] - 0.5) / B + 0.5, 1.0, Float64(nby))
    x0 = floor(Int, fx)
    y0 = floor(Int, fy)
    x1 = min(nbx, x0 + 1)
    y1 = min(nby, y0 + 1)
    wx = fx - x0
    wy = fy - y0
    r00 = ratios[x0, y0]
    r10 = ratios[x1, y0]
    r01 = ratios[x0, y1]
    r11 = ratios[x1, y1]
    return (1.0 - wx) * ((1.0 - wy) * r00 + wy * r01) + wx * ((1.0 - wy) * r10 + wy * r11)
end

function local_crowding_feedback(org::Organism, model)::Float64
    (org.stage >= EMPIRICALLY_MEASURED_STAGE || org.is_mature) || return 1.0
    r = local_crowding_ratio(org.pos, model)
    r > 1.0 || return 1.0
    return 1.0 + (r - 1.0)^model.params.environment.benthic_carrying_capacity_exponent
end

function crowding_escape_direction(pos::Tuple{Int, Int}, model)::Tuple{Float64, Float64}
    props = abmproperties(model)
    ratios = get(props, :crowding_ratios, nothing)
    ratios === nothing && return (0.0, 0.0)
    B = get(props, :crowding_box_size, 1)::Int
    nbx, nby = size(ratios)
    tx = clamp(fld(pos[1] - 1, B) + 1, 1, nbx)
    ty = clamp(fld(pos[2] - 1, B) + 1, 1, nby)
    cur = ratios[tx, ty]
    cur > 1.0 || return (0.0, 0.0)
    best_val = cur
    best_dx = 0
    best_dy = 0
    for dy in -1:1, dx in -1:1
        (dx == 0 && dy == 0) && continue
        nx_t = tx + dx
        ny_t = ty + dy
        (1 <= nx_t <= nbx && 1 <= ny_t <= nby) || continue
        v = ratios[nx_t, ny_t]
        if v < best_val
            best_val = v
            best_dx = dx
            best_dy = dy
        end
    end
    mag = hypot(best_dx, best_dy)
    return mag > 0.0 ? (best_dx / mag, best_dy / mag) : (0.0, 0.0)
end

"""
    organism_disperse!(org::Organism, model; rng) -> Tuple{Int, Int}

Execute spatial movement and habitat taxis for an `Organism` agent governed by
process toggles `use_movement` and `use_directed_movement`.
"""
function organism_disperse!(
    org::Organism,
    model;
    rng::AbstractRNG = abmrng(model)
)
    # Check movement toggle
    if !model.params.toggles.use_movement
        return org.pos
    end

    # Energy-depleted lethargy: the individual may stay put when energetics are active.
    if model.params.toggles.use_energetics && org.energy_reserve <= 0.0 &&
       rand(rng) < model.params.organism.energy_deficit_removal_probability
        return org.pos
    end

    sim = model.params.simulation
    env = model.params.environment
    step_cells = (env.max_move_m_per_year / max(1.0, sim.days_per_year)) *
                 sim.dt / max(0.01, sim.unit_meters)
    if step_cells <= 0.0
        return org.pos
    end
    if step_cells < 1.0 && rand(rng) > step_cells
        return org.pos
    end
    move_radius = max(1, round(Int, step_cells))
    candidates = [org.pos; collect(nearby_positions(org.pos, model, move_radius))]

    if !model.params.toggles.use_directed_movement
        # Stochastic random walk: discrete neighbor choice, but only onto
        # marine cells (depth >= 20 m and positive habitat), mirroring the
        # directed branch's rejection of land.
        valid = [p for p in candidates if begin
            cx, cy = p[1], p[2]
            model.depth_field[cx, cy] >= 20.0 &&
                model.habitat_quality_field[cx, cy] > 0.0
        end]
        isempty(valid) && (valid = [org.pos])
        chosen_pos = valid[rand(rng, 1:length(valid))]
        if chosen_pos != org.pos
            move_agent!(org, chosen_pos, model)
        end
        return org.pos
    end

    # Benthic habitat taxis: evaluate local environmental suitability + crowding repulsion.
    env = model.params.environment
    t_opt = env.habitat_temperature_optimum
    t_sigma = env.habitat_temperature_sigma
    t_max = env.temp_pref_max
    food_weight = env.habitat_food_weight
    half_sat = env.half_saturation_food
    crowd_exp = env.benthic_carrying_capacity_exponent
    cur_crowd = local_crowding_ratio(org.pos, model)
    (cgx, cgy) = cur_crowd > 1.0 ? crowding_escape_direction(org.pos, model) : (0.0, 0.0)

    utilities = Float64[]
    escape_utilities = Float64[]
    aquatic_candidates = Tuple{Int, Int}[]
    for pos in candidates
        cx, cy = pos
        cdepth = model.depth_field[cx, cy]
        if cdepth <= 0.0
            push!(utilities, 0.0)
            push!(escape_utilities, 0.0)
            continue
        end
        push!(aquatic_candidates, pos)
        ctemp = model.temperature_field[cx, cy]
        cfood = model.food_availability_field[cx, cy]
        chabitat = model.habitat_quality_field[cx, cy]

        s_temp = exp(-((ctemp - t_opt)^2) / (2.0 * t_sigma^2))
        s_food = cfood / (cfood + half_sat)
        cand_crowd = local_crowding_ratio(pos, model)
        s_crowd = cand_crowd > 1.0 ? 1.0 / (1.0 + (cand_crowd - 1.0)^crowd_exp) : 1.0
        dx = cx - org.pos[1]
        dy = cy - org.pos[2]
        d_mag = hypot(dx, dy)
        crowd_bias = (cur_crowd > 1.0 && d_mag > 0.0) ?
            1.0 + 0.35 * ((dx * cgx + dy * cgy) / d_mag) : 1.0

        if cdepth < 20.0 || chabitat <= 0.0 || ctemp >= t_max
            u = 0.0
        else
            u = chabitat * s_temp * (1.0 + food_weight * s_food) * s_crowd * crowd_bias
        end
        push!(utilities, u)

        depth_def = max(0.0, 20.0 - cdepth)
        s_depth_esc = exp(-((depth_def / 10.0)^2))
        u_esc = max(1.0e-12, s_depth_esc * s_temp * (0.1 + max(0.0, chabitat)) * s_crowd * crowd_bias)
        push!(escape_utilities, u_esc)
    end

    tau = env.movement_softmax_temperature
    max_u = maximum(utilities)
    if max_u > 0.0
        weights = [u > 0.0 ? exp((u - max_u) / tau) : 0.0 for u in utilities]
        if sum(weights) > 0.0
            chosen_pos = sample_weighted(candidates, weights, rng)
            if chosen_pos != org.pos
                move_agent!(org, chosen_pos, model)
            end
        end
    elseif !isempty(aquatic_candidates)
        # Inhospitable escape: probe 8 compass directions at longer range if local gradient is flat
        nx_g, ny_g = size(model.temperature_field)
        probe_radii = (max(move_radius * 3, round(Int, nx_g * 0.05)),
                       max(move_radius * 8, round(Int, nx_g * 0.15)))
        best_probe_score = -Inf
        best_ux = 0.0
        best_uy = 0.0
        has_probe = false
        for rad in probe_radii, ang_idx in 0:7
            ang = ang_idx * (pi / 4.0)
            ux = cos(ang)
            uy = sin(ang)
            px = clamp(round(Int, org.pos[1] + rad * ux), 1, nx_g)
            py = clamp(round(Int, org.pos[2] + rad * uy), 1, ny_g)
            pdepth = model.depth_field[px, py]
            pdepth > 0.0 || continue
            ptemp = model.temperature_field[px, py]
            phab = model.habitat_quality_field[px, py]
            s_temp_p = exp(-((ptemp - t_opt)^2) / (2.0 * t_sigma^2))
            s_depth_p = exp(-((max(0.0, 20.0 - pdepth) / 10.0)^2))
            hosp_bonus = (pdepth >= 20.0 && phab > 0.0 && ptemp < t_max) ? 2.0 : 0.0
            score = hosp_bonus + s_depth_p * s_temp_p * (0.1 + max(0.0, phab))
            if score > best_probe_score
                best_probe_score = score
                best_ux = ux
                best_uy = uy
                has_probe = true
            end
        end
        max_esc = maximum(escape_utilities)
        esc_weights = Float64[]
        for (idx, pos) in enumerate(candidates)
            u_esc = escape_utilities[idx]
            if u_esc <= 0.0
                push!(esc_weights, 0.0)
                continue
            end
            dx = pos[1] - org.pos[1]
            dy = pos[2] - org.pos[2]
            d_mag = hypot(dx, dy)
            dir_bonus = (has_probe && d_mag > 0.0) ? 0.5 * ((dx * best_ux + dy * best_uy) / d_mag) : 0.0
            push!(esc_weights, exp(((u_esc - max_esc) + dir_bonus) / tau))
        end
        if sum(esc_weights) > 0.0
            chosen_pos = sample_weighted(candidates, esc_weights, rng)
            if chosen_pos != org.pos
                move_agent!(org, chosen_pos, model)
            end
        end
    end

    return org.pos
end

function _decrement_demographic_caches!(
    model, org::Organism, legal_size::Real, adult_size::Real
)
    model.n_benthic_organisms -= 1
    is_mature_male(org) && (model.n_mature_males -= 1)
    is_mature_female(org) && (model.n_mature_females -= 1)
    is_legal_male(org, legal_size, adult_size) && (model.n_legal_males -= 1)
    return nothing
end

"""
    agent_step!(org::Organism, model)

Execute one simulation time step for an individual `Organism`. Biological processes
are applied modularly based on the feature toggles in `model.params.toggles`.
"""
function agent_step!(org::Organism, model)
    org.age_days += model.dt
    # `model.params` is a symbol lookup into the model's properties dictionary on
    # every access, and this function reads it a dozen times per organism per day.
    # Hoist parameter references once per step.
    params = model.params
    day_of_year = current_day_of_year(model)
    dt = model.dt

    toggles = params.toggles
    use_energetics = toggles.use_energetics
    use_degree_days = toggles.use_degree_days
    use_cannibalism = toggles.use_cannibalism
    in_fishing_season = fishery_open(params, day_of_year)
    legal_size = params.fishery.legal_size_male
    adult_size = params.organism.adult_size_threshold
    temp = model.temperature_field[org.pos...]

    # 1. Energetics (Holling Type II & Kleiber consumption)
    if use_energetics
        food = model.food_availability_field[org.pos...]
        dE_dt, intake = calculate_energy_change(
            temp, food, org.size; params = params, mass = org.mass, dt = dt
        )
        org.energy_reserve += dE_dt * dt
        model.food_availability_field[org.pos...] = max(0.0, food - intake * dt)
    end

    # 2. Degree-day accumulation (Boltzmann-Arrhenius physiological degree-days)
    if use_degree_days
        org.degree_days += arrhenius_degree_day_increment(temp, dt; params = params)
    end

    # 3. Development, Ecdysis & Terminal Molt Maturity
    was_mm = is_mature_male(org)
    was_mf = is_mature_female(org)
    was_lm = is_legal_male(org, legal_size, adult_size)
    perform_development!(org.behavior, org, model; temp = temp)
    now_mm = is_mature_male(org)
    now_mf = is_mature_female(org)
    now_lm = is_legal_male(org, legal_size, adult_size)
    (now_mm != was_mm) && (model.n_mature_males += (now_mm ? 1 : -1))
    (now_mf != was_mf) && (model.n_mature_females += (now_mf ? 1 : -1))
    (now_lm != was_lm) && (model.n_legal_males += (now_lm ? 1 : -1))

    # 4. Mortality
    local_density = use_cannibalism ?
                    Float64(count(_ -> true, nearby_agents(org, model, 1))) : 0.0
    causes = mortality_components(org, temp, local_density, model.current_time;
        params = params,
        density_feedback = max(density_feedback(model), local_crowding_feedback(org, model)))

    if rand(abmrng(model)) < causes.total
        cause = sample_mortality_cause(causes, abmrng(model))
        cause === :baseline && (model.deaths_baseline += 1)
        cause === :predation && (model.deaths_predation += 1)
        cause === :soft_shell && (model.deaths_soft_shell += 1)
        cause === :starvation && (model.deaths_starvation += 1)
        cause === :thermal && (model.deaths_thermal += 1)
        cause === :senescence && (model.deaths_senescence += 1)
        cause === :cannibalism && (model.deaths_cannibalism += 1)
        _decrement_demographic_caches!(model, org, legal_size, adult_size)
        decrement_local_crowding!(org, model)
        remove_agent!(org, model)
        return nothing
    end

    # 5. Fishery Harvest
    active_boxes = get(abmproperties(model), :exclusion_boxes, ExclusionBox[])
    in_exclusion = !isempty(active_boxes) &&
                   is_in_exclusion_zones(org.pos[1], org.pos[2], active_boxes)
    if in_fishing_season &&
       org.pos[1] > get(abmproperties(model), :no_take_line, 0) &&
       !in_exclusion
        min_cc = params.fishery.min_harvest_shell_condition
        harvest_eligible = now_lm &&
            (!params.fishery.require_mature_harvest || org.is_mature) &&
            (min_cc <= 1 || shell_condition(org, model.current_time; params = params) >= min_cc)
        if harvest_eligible
            sel = selectivity(
                org.behavior,
                org.size;
                s50 = legal_size,
                s50_sigma = org.behavior.params.selectivity_s50_sigma
            )
            fishing_prob = if params.fishery.fishing_harvest_rate_annual > 0.0
                f_start = params.fishery.fishing_season_start
                f_end = params.fishery.fishing_season_end
                dpy = max(1.0, params.simulation.days_per_year)
                season_days = f_start <= f_end ? (f_end - f_start + 1.0) :
                    ((dpy - f_start + 1.0) + f_end)
                h_annual = min(0.999999, max(0.0, params.fishery.fishing_harvest_rate_annual))
                f_daily = -log(1.0 - h_annual) / max(1.0, season_days)
                1.0 - exp(-f_daily * sel * dt)
            else
                p_daily = clamp(params.fishery.fishing_probability_daily * sel, 0.0, 1.0)
                (dt == 1.0 || p_daily == 0.0) ?
                    p_daily : (p_daily >= 1.0 ? 1.0 : -expm1(dt * log1p(-p_daily)))
            end
            if rand(abmrng(model)) < fishing_prob
                model.total_catch_numbers += 1
                model.total_catch_biomass_kg += (org.mass / 1000.0)
                model.deaths_fishery += 1
                _decrement_demographic_caches!(model, org, legal_size, adult_size)
                decrement_local_crowding!(org, model)
                remove_agent!(org, model)
                return nothing
            end
        end
    end

    # 6. Locomotion / Spatial Dispersal
    organism_disperse!(org, model)

    # 7. Reproduction
    perform_reproduction!(org.behavior, org, model)

    return nothing
end

function update_demographic_caches!(model)
    # Both thresholds are read once per organism. The compiler cannot hoist them
    # out of the loop because the loop body is opaque, so leaving them in place
    # meant resolving two nested parameter accesses per agent per day.
    legal_size = model.params.fishery.legal_size_male
    adult_size = model.params.organism.adult_size_threshold
    benthic_count = 0
    mat_males = 0
    mat_females = 0
    legal_males = 0
    for org in allagents(model)
        benthic_count += 1
        if is_mature_male(org)
            mat_males += 1
        elseif is_mature_female(org)
            mat_females += 1
        end
        if is_legal_male(org, legal_size, adult_size)
            legal_males += 1
        end
    end
    model.n_benthic_organisms = benthic_count
    model.n_mature_males = mat_males
    model.n_mature_females = mat_females
    model.n_legal_males = legal_males
    return nothing
end

"""
    model_step!(model)

Advance environmental state, advance aggregate cohorts, and update demographic caches
for one simulation time step.
"""
function model_step!(model)
    dt = model.dt
    sim = model.params.simulation
    old_time = model.current_time
    model.current_time += dt

    # Year boundary detection for annual resets
    if floor(old_time / sim.days_per_year) < floor(model.current_time / sim.days_per_year)
        model.annual_eggs_spawned = 0.0
    end

    # 1. Environmental updates (Temperature & Food)
    #
    # These touch every cell, so at a 1000 x 1000 grid they are 1e6 elements per
    # field per day. Both updates are written to avoid allocating: a
    # `rand(rng, Normal(0, sd), dims)` here would allocate a second full-size
    # matrix every step, which is 8 MB per day and 5.8 GB over a two-year run, and
    # would also make every other allocation in the step wait on the collector.
    day_of_year = mod(model.current_time, sim.days_per_year)
    sinusoidal_factor = sin(2.0 * π * (day_of_year - sim.temp_seasonal_phase_day) /
                           sim.days_per_year)

    env = model.params.environment
    t_offset = env.temp_offset
    t_mult = env.temp_multiplier

    # Deterministic thermal regime: offset and seasonal amplitude multipliers.
    # Stochastic thermal noise is removed in favor of deterministic drivers.
    seasonal_target = t_offset + t_mult * sinusoidal_factor
    temperature = model.temperature_field
    mprops = abmproperties(model)
    has_monthly = env.use_geodata &&
                  haskey(mprops, :monthly_bottom) &&
                  model.monthly_bottom !== nothing

    if has_monthly
        # Monthly dynamic hydrographic sequence with linear interpolation between month midpoints
        # Midpoint of month m is (m - 0.5) * days_per_year / 12
        month_frac = (day_of_year / sim.days_per_year) * 12.0
        m1 = mod(floor(Int, month_frac - 0.5), 12) + 1
        m2 = mod(m1, 12) + 1
        frac = (month_frac - 0.5) - floor(month_frac - 0.5)

        b1 = model.monthly_bottom[m1]
        b2 = model.monthly_bottom[m2]
        s1 = model.monthly_surface[m1]
        s2 = model.monthly_surface[m2]

        mean_b = haskey(mprops, :mean_bottom) && model.mean_bottom !== nothing ?
                 model.mean_bottom : b1
        mean_s = haskey(mprops, :mean_surface) && model.mean_surface !== nothing ?
                 model.mean_surface : s1

        surface_temp = model.surface_temperature_field
        @. surface_temp = (((1.0 - frac) * s1 + frac * s2) - mean_s) * t_mult +
                          mean_s + t_offset
        @. temperature = (((1.0 - frac) * b1 + frac * b2) - mean_b) * t_mult +
                         mean_b + t_offset
        if haskey(mprops, :depth_field)
            hsi = model.habitat_quality_field
            @. hsi = clamp(
                calculate_habitat_suitability(
                    temperature,
                    model.depth_field;
                    temp_pref_min = env.temp_pref_min,
                    temp_half = env.temp_pref_opt,
                    temp_zero_threshold = env.temp_pref_max,
                    depth_opt = env.depth_opt,
                    depth_sigma = env.depth_sigma
                ) * env.habitat_multiplier + env.habitat_offset,
                0.0, 1.0
            )
        end
    elseif env.use_geodata && haskey(mprops, :baseline_temperature_field)
        base_field = model.baseline_temperature_field
        base_surf = get(mprops, :baseline_surface_temperature_field, base_field)
        surface_temp = get(mprops, :surface_temperature_field, temperature)
        @. surface_temp = base_surf + t_mult * sinusoidal_factor + t_offset
        @. temperature = base_field + t_mult * sinusoidal_factor + t_offset
        if haskey(mprops, :depth_field)
            hsi = model.habitat_quality_field
            @. hsi = clamp(
                calculate_habitat_suitability(
                    temperature,
                    model.depth_field;
                    temp_pref_min = env.temp_pref_min,
                    temp_half = env.temp_pref_opt,
                    temp_zero_threshold = env.temp_pref_max,
                    depth_opt = env.depth_opt,
                    depth_sigma = env.depth_sigma
                ) * env.habitat_multiplier + env.habitat_offset,
                0.0, 1.0
            )
        end
    else
        surface_temp = get(mprops, :surface_temperature_field, temperature)
        fill!(surface_temp, seasonal_target)
        fill!(temperature, seasonal_target)
    end

    # Published for the agent phase, which needs the same day of year for every
    # organism and used to recompute the modulo once per agent per day.
    model.day_of_year = day_of_year
    abmproperties(model)[:day_of_year_time] = model.current_time

    # Food dynamics via exact exponential integration toward `f_max`
    food_avail = env.food_availability
    f_max = env.food_max * food_avail
    f_rate = env.food_replenishment_rate * food_avail
    food_decay = exp(-f_rate * dt)
    food_field = model.food_availability_field
    @. food_field = max(0.0, f_max + (food_field - f_max) * food_decay)

    # 2. Advance pre-individuation aggregate cohort groups (stages 0 through 5)
    step_aggregate_groups!(model)

    # 3. Refresh the density multiplier once for this step.
    #
    # It depends only on the population, so evaluating it per organism recomputed
    # the same value once per agent per day, walking the aggregate cohorts each
    # time. It is refreshed once per step instead, and *after* the cohorts have
    # advanced: individuation adds recruits to the population the agents are about
    # to face, so reading it before would apply last step's density to this step's
    # animals.
    model.density_feedback = benthic_density_feedback(model)
    refresh_local_crowding!(model)

    # 4. Update demographic aggregate caches
    update_demographic_caches!(model)

    # 5. Optional step callback hook
    if haskey(abmproperties(model), :step_callback) && model.step_callback !== nothing
        model.step_callback(model)
    end

    return nothing
end

"""
    safe_mean(x)

Mean of `x`, returning `0.0` when it is empty.

`Agents` hands aggregators a one-shot generator, not a collection, so
`mean(x)` throws on an empty one and probing with `isempty(x)` first consumes an
element. The obvious fix is `collect(x)` then `mean`, which is correct but
allocates a `Vector` per column per step: with about ten mean columns collected
every day, that is ten population-sized allocations per simulated day, and it is
why observation collection costs so much more than the dynamics themselves.

This accumulates in one pass with no allocation. The population counts change
between steps and can reach zero, so it has to handle an empty input anyway.
"""
function safe_mean(x)
    total = 0.0
    n = 0
    for v in x
        total += v
        n += 1
    end
    return n == 0 ? 0.0 : total / n
end

"""
    safe_sum(x)

Sum of `x`, returning `0.0` when it is empty.

`Agents._add_col_data!` calls `agg(generator)` with no `init`, so a bare `sum`
throws `reducing over an empty collection is not allowed` the moment the
population reaches zero. That is precisely the run this model produces: the
population declines, and rather than recording the final empty state the run
crashed inside the data-collection step. `length` and `count` are already safe on
an empty input; `sum` and `mean` are the two that are not.
"""
safe_sum(x) = sum(x; init = 0.0)

"""
    total_sum

Total function with `sum`'s name, so a column aggregated with it is still called
`sum_*`. See [`NamedAggregate`](@ref) for why the name matters.
"""
const total_sum = NamedAggregate(:sum, safe_sum)

"""
    default_agent_observations(params::IBMParameters)

Standard per-agent observations recorded by `run_simulation`.

The biological predicates take their thresholds from `params` — legal size and
the adult size boundary are species settings — so the observation list is built
from the model's own parameters rather than from hardcoded defaults.
"""
function default_agent_observations(params::IBMParameters)
    adult_size = params.organism.adult_size_threshold
    legal_size = params.fishery.legal_size_male
    obs = [
        (:stage, length),
        (:stage, safe_mean),
        (:size, safe_mean),
        (:mass, safe_mean),
        (:mass, total_sum),
        (named_predicate(is_adult_male, :is_adult_male), count),
        (is_mature_male, count),
        (is_mature_female, count),
        (named_predicate(is_legal_male, :is_legal_male, legal_size, adult_size), count),
        (is_ovigerous, count),
        (mass_if_mature_female, total_sum),
        (mass_if_mature_male, total_sum),
        (
            named_predicate(
                mass_if_legal_male,
                :mass_if_legal_male,
                legal_size,
                adult_size
            ),
            total_sum
        )
    ]
    # Per-stage counts, so extract_annual_stage_matrix can use real stage
    # structure instead of reconstructing it from totals (M12).
    for st in 0:params.organism.max_stage_male
        push!(obs, (named_predicate(is_stage, Symbol("stage_$(st)"), st), count))
    end
    return obs
end

"""
    prototype_organism(model)

Construct a representative `Organism` instance for data collection schema
introspection.

# Arguments
- `model`: Simulation model containing environment properties and parameters.

# Returns
- `Organism`: Fully populated individual prototype organism.
"""
function prototype_organism(model)
    beh = hasproperty(model, :species_behavior) ?
        model.species_behavior : default_species_behavior()
    return Organism(
        1, (1, 1), 1, female, beh, 0.0, 1.0, 0.01, 1.0, 0.0, 0.0, false, 0, 0.0, 0,
        false
    )
end

function Agents.init_agent_dataframe(
    model::Agents.StandardABM{<:Any, Organism},
    properties::Vector{<:Tuple}
)
    headers = Vector{String}(undef, 1 + length(properties))
    types = Vector{Vector}(undef, 1 + length(properties))
    headers[1] = "time"
    types[1] = model isa EventQueueABM ? Float64[] : Int[]

    agent_source = nagents(model) > 0 ?
        Iterators.take(allagents(model), 1) :
        (prototype_organism(model),)

    for (i, property) in enumerate(properties)
        k, agg = property
        headers[i + 1] = Agents.dataname(property)
        current_type = typeof(agg(Agents.get_data(a, k, identity) for a in agent_source))
        types[i + 1] = current_type[]
    end
    return DataFrame(types, headers)
end

function Agents.init_agent_dataframe(
    model::Agents.StandardABM{<:Any, Organism},
    properties::AbstractArray
)
    A = agenttype(model)
    utypes = Agents.union_types(A)
    std_headers = length(utypes) > 1 ? 3 : 2

    headers = Vector{String}(undef, std_headers + length(properties))
    headers[1] = "time"
    headers[2] = "id"
    for i in 1:length(properties)
        headers[i + std_headers] = Agents.dataname(properties[i])
    end

    types = Vector{Vector}(undef, std_headers + length(properties))
    types[1] = model isa EventQueueABM ? Float64[] : Int[]
    types[2] = Int[]

    sample_agent = nagents(model) > 0 ?
        first(allagents(model)) :
        prototype_organism(model)

    for (i, k) in enumerate(properties)
        current_type = typeof(Agents.get_data(sample_agent, k, identity))
        types[i + std_headers] = current_type[]
    end
    return DataFrame(types, headers)
end

"""
    run_simulation(model, n_steps; adata=nothing, mdata=nothing, when=nothing, step_callback=nothing)

High-level wrapper executing `n_steps` of simulation using `Agents.run!`.
"""
function run_simulation(
    model,
    n_steps::Int;
    adata = nothing,
    mdata = nothing,
    when = nothing,
    step_callback = nothing
)
    if step_callback !== nothing
        model.step_callback = step_callback
    end

    default_adata = default_agent_observations(model.params)

    default_mdata = [
        :total_eggs_spawned,
        :total_recruits_settled,
        :total_catch_numbers,
        :total_catch_biomass_kg,
        :total_molts,
        :deaths_baseline,
        :deaths_predation,
        :deaths_soft_shell,
        :deaths_starvation,
        :deaths_thermal,
        :deaths_senescence,
        :deaths_cannibalism,
        :deaths_fishery,
        :n_benthic_organisms,
        :n_mature_males,
        :n_mature_females,
        :n_legal_males
    ]

    actual_adata = (adata === nothing) ? default_adata : adata
    actual_mdata = (mdata === nothing) ? default_mdata : mdata

    if when === nothing
        return run!(model, n_steps; adata = actual_adata, mdata = actual_mdata)
    else
        return run!(model, n_steps; adata = actual_adata, mdata = actual_mdata,
                    when = when)
    end
end

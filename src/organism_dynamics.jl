"""
    organism_dynamics.jl

Biological physiological dynamics, bioenergetics, ecdysis (molting), mortality,
and reproduction for hybrid aggregate and individual-based organism models.
"""

using DataFrames
using Distributions
using Random
using LinearAlgebra

# Maximum viable time in a pelagic stage before an escalating over-age hazard
# applies, and the number of extra days that scales it.
const LARVAL_MAX_STAGE_DAYS = 84.0
const LARVAL_OVERAGE_SCALE_DAYS = 10.0

"""
    _logistic_safe(x::Real)

Numerically stable logistic sigmoid function:
```math
\\sigma(x) = \\frac{1}{1 + e^{-x}}
```

# Arguments
- `x::Real`: Logit or linear predictor value.

# Returns
`Float64`: Probability in the open interval (0, 1).
"""
function _logistic_safe(x::Real)
    if x >= 0.0
        z = exp(-x)
        return 1.0 / (1.0 + z)
    else
        z = exp(x)
        return z / (1.0 + z)
    end
end

"""
    stage_size_lower_bound(behavior::SpeciesBehavior, stage::Real, sex)

Compute the empirical lower bound of morphometric size for a given species, stage,
and sex.

The stage-size curve is a property of the species, so it lives on the behaviour.
A behaviour that does not provide it is an error — it used to build a
`SpeciesBehaviorImpl()` and call that, discarding the argument, so a second species
would silently be measured against snow crab stage bounds.
"""
function stage_size_lower_bound(behavior::SpeciesBehavior, stage::Real, sex)
    return error(
        """
        $(typeof(behavior)) does not implement stage_size_lower_bound.
        The stage-size curve must be defined for the behaviour, not defaulted to one \
        species' curve here.
        """,
    )
end

stage_size_lower_bound(behavior::SpeciesBehavior, stage::AbstractArray, sex) =
    stage_size_lower_bound.(Ref(behavior), stage, Ref(sex))

"""
    get_stage_size(behavior::SpeciesBehavior, stage::Real, sex; type=:mid, rng=Random.default_rng())

Compute or sample carapace size (mm) for a given developmental `stage` and `sex`.

# Options for `type`
- `:lb`: Lower bound for the stage.
- `:ub`: Upper bound for the stage (lower bound of next stage).
- `:mid`: Midpoint between lower and upper bounds.
- `:random`: Stochastically sampled variate strictly bounded within `[lb, ub]`
  using a symmetric `Beta(2.5, 2.5)` distribution centered at `mid`.

# Arguments
- `behavior::SpeciesBehavior`: Species-specific behavioral dispatch.
- `stage::Real`: Stage index.
- `sex`: Sex indicator (`0`/`:male`/`male` or `1`/`:female`/`female`).
- `type::Symbol`: `:lb`, `:ub`, `:mid`, or `:random`.
- `rng::AbstractRNG`: Random number generator.

# Returns
Estimated carapace size in millimeters.
"""
function get_stage_size(
    behavior::SpeciesBehavior,
    stage::Real,
    sex;
    type::Symbol = :mid,
    rng::AbstractRNG = Random.default_rng(),
    params::IBMParameters = IBMParameters()
)
    # The stage size curve saturates at the asymptotic size, so it already
    # respects the ceiling. Clamping keeps the invariant true even if the curve
    # is re-fitted by hand against a different asymptote, which is the one way a
    # caller could otherwise reintroduce an impossible animal.
    is_female = (sex == 1 || sex == :female || Symbol(sex) == :female)
    size_cap = is_female ? params.species.max_size_female : params.species.max_size_male
    lb = min(stage_size_lower_bound(behavior, stage, sex), size_cap)
    ub = min(stage_size_lower_bound(behavior, stage + 1.0, sex), size_cap)
    if type === :lb
        return lb
    elseif type === :ub
        return ub
    elseif type === :mid
        return (lb + ub) / 2.0
    elseif type === :random
        u = rand(rng, Beta(params.organism.stage_size_sample_a, params.organism.stage_size_sample_b))
        return lb + u * (ub - lb)
    else
        error("Unknown get_stage_size type: $(type). Supported: :lb, :ub, :mid, :random")
    end
end


"""
    growth_increment(behavior::SpeciesBehavior, log_size::Real; kwargs...)

Predict the natural logarithm of post-molt size given pre-molt natural logarithm.

The implementation is a property of the species, so it lives on the behaviour
rather than here. A behaviour that does not provide it is an error.

It used to build a `SpeciesBehaviorImpl()` and call that, discarding the argument.
With one species that is invisible, because every behaviour *is* a
`SpeciesBehaviorImpl` and dispatch already picks the right method. The cost only
appears when a second species is written: it would be evaluated against snow crab
growth coefficients and produce plausible, wrong animals. Failing at the call site
is the only safe behaviour.
"""
function growth_increment(
    behavior::SpeciesBehavior,
    log_size::Real;
    kwargs...
)
    return error(
        """
        $(typeof(behavior)) does not implement growth_increment.
        Species-dependent life-history rules must be defined for the behaviour, not \
        defaulted to one species' rules here.
        """,
    )
end

"""
    predict_postgrowth_size(behavior, size; sex=0, mat=0, temp=nothing, condition=1.0, rng=Random.default_rng(), growth_quantile=nothing)

Predict post-molt size in millimeters (linear scale) from pre-molt size, sex,
maturity status, ambient temperature, condition, and individual growth quantile.
"""
function predict_postgrowth_size(
    behavior::SpeciesBehavior,
    size::Real;
    sex = 0,
    mat::Integer = 0,
    temp = nothing,
    condition::Real = 1.0,
    rng::AbstractRNG = Random.default_rng(),
    growth_quantile::Union{Nothing, Real} = nothing
)
    if size <= 0.0
        error("Size must be strictly positive, received: $(size)")
    end
    log_size = log(size)
    log_size_next = growth_increment(
        behavior,
        log_size;
        sex = sex,
        mat = mat,
        temp = temp,
        condition = condition,
        rng = rng,
        growth_quantile = growth_quantile
    )
    return exp(log_size_next)
end

"""
    growth_schedule(behavior::SpeciesBehavior; params = IBMParameters())

Construct a reference `DataFrame` summarizing empirical size bounds, medians,
and expected molt increments across developmental stages for both sexes.

The stage range comes from `OrganismParams.max_stage_*` rather than the literal
`1:14`, which had stopped at 14 while individuals could reach 16 — the table was
quietly missing the oldest stages, and after the renumbering it covered barely a
third of the life history.
"""
function growth_schedule(behavior::SpeciesBehavior;
    params::IBMParameters = IBMParameters())
    last_stage = max(params.organism.max_stage_male, params.organism.max_stage_female) - 1
    stages = 1:last_stage
    schedule = DataFrame(
        stage = collect(stages),
        size_male_lb = stage_size_lower_bound.(Ref(behavior), stages, :male),
        size_female_lb = stage_size_lower_bound.(Ref(behavior), stages, :female),
        size_male_ub = stage_size_lower_bound.(Ref(behavior), stages .+ 1, :male),
        size_female_ub = stage_size_lower_bound.(Ref(behavior), stages .+ 1, :female)
    )
    schedule.size_male_med = (schedule.size_male_lb .+ schedule.size_male_ub) ./ 2.0
    schedule.size_female_med = (schedule.size_female_lb .+ schedule.size_female_ub) ./ 2.0
    schedule.size_male_range = schedule.size_male_ub .- schedule.size_male_lb
    schedule.size_female_range = schedule.size_female_ub .- schedule.size_female_lb
    schedule.size_male_inc = zeros(Float64, length(stages))
    schedule.size_female_inc = zeros(Float64, length(stages))
    for k in 1:(length(stages) - 1)
        schedule.size_male_inc[k] = schedule.size_male_med[k + 1] - schedule.size_male_med[k]
        schedule.size_female_inc[k] = schedule.size_female_med[k + 1] - schedule.size_female_med[k]
    end
    return schedule
end

"""
    maturity(behavior::SpeciesBehavior, sex, log_size::Real; kwargs...)

Calculate the probability of transitioning to morphometric maturity during molt.
"""
function maturity(
    behavior::SpeciesBehavior,
    sex,
    log_size::Real;
    kwargs...
)
    error("maturity not implemented for $(typeof(behavior))")
end

"""
    fecundity(behavior::SpeciesBehavior, size::Real; kwargs...)

Estimate brood fecundity as an allometric function of female size.
"""
function fecundity(
    behavior::SpeciesBehavior,
    size::Real;
    kwargs...
)
    error("fecundity not implemented for $(typeof(behavior))")
end

fecundity(behavior::SpeciesBehavior, size::AbstractArray; kwargs...) =
    fecundity.(Ref(behavior), size; kwargs...)

"""
    individuation_stage(params) → Int

Stage at which an aggregate cohort transitions into individuated `Organism` agents.

`OrganismParams.juvenile_max_stage`: aggregate groups cover stages
`0:(juvenile_max_stage - 1)`, and the cohort that completes the last of them
individuates. Derived from configuration rather than the literal `6`, so
reconfiguring the juvenile span actually moves the boundary instead of leaving the
aggregate cohort to advance past a stage nothing was watching for — in which case
no individual was ever individuated and the benthic population silently received
no recruits.
"""
individuation_stage(params::IBMParameters) = params.organism.juvenile_max_stage

"""
    shell_age(org::Organism, current_time::Real, params::IBMParameters = IBMParameters()) -> Float64

Years elapsed since the individual's last moult:
`(current_time - last_growth_event_time) / days_per_year`.
"""
function shell_age(
    org::Organism,
    current_time::Real,
    params::IBMParameters = IBMParameters()
)
    elapsed_days = max(0.0, Float64(current_time) - org.last_growth_event_time)
    return elapsed_days / params.simulation.days_per_year
end

"""
    shell_age(org::Organism, params::IBMParameters = IBMParameters()) -> Float64

Time-free shell age for callers that have no simulation clock. Seeded organisms
carry a negative last-molt time (`-age_days`), so their age is recoverable; after
any molt at a non-negative time this method returns `0`, which is only correct at
`t = 0`. Prefer the three-argument method whenever `current_time` is available.
"""
function shell_age(org::Organism, params::IBMParameters = IBMParameters())
    elapsed_days = org.last_growth_event_time <= 0.0 ? -org.last_growth_event_time : 0.0
    return elapsed_days / params.simulation.days_per_year
end

"""
    shell_age_years(org::Organism, current_time::Real, params::IBMParameters = IBMParameters()) -> Float64

Years elapsed since the individual's last moult, floored at `1.0` year for
primiparous/multiparous parity classification.
"""
function shell_age_years(
    org::Organism,
    current_time::Real,
    params::IBMParameters = IBMParameters()
)
    return max(1.0, shell_age(org, current_time, params))
end

function shell_age_years(org::Organism, params::IBMParameters = IBMParameters())
    return max(1.0, shell_age(org, params))
end

"""
    fecundity(org::Organism; rng, deterministic, params)

Estimate extruded brood fecundity directly for an individual female `Organism` agent.
"""
function fecundity(
    org::Organism;
    current_time::Union{Nothing, Real} = nothing,
    rng::AbstractRNG = Random.default_rng(),
    deterministic::Bool = false,
    params::IBMParameters = IBMParameters()
)
    if org.sex !== female || !org.is_mature
        return 0
    end
    # Parity is inferred from post-ecdysis shell age, not from `sperm_clutches`.
    s_age = current_time === nothing ? shell_age_years(org, params) :
            shell_age_years(org, current_time, params)
    is_p = s_age <= params.species.primiparous_shell_age_max
    raw_eggs = fecundity(
        org.behavior,
        org.size;
        is_primiparous = is_p,
        shell_age = s_age,
        fecundity_quantile = org.trait_fecundity_quantile,
        rng = rng,
        deterministic = deterministic
    )
    return round(Int, raw_eggs)
end

"""
    selectivity(behavior::SpeciesBehavior, size::Real; kwargs...)

Calculate gear selectivity or harvest probability as a function of size.
"""
function selectivity(
    behavior::SpeciesBehavior,
    size::Real;
    kwargs...
)
    error("selectivity not implemented for $(typeof(behavior))")
end

function selectivity(
    behavior::SpeciesBehavior,
    size::AbstractArray;
    kwargs...
)
    return selectivity.(Ref(behavior), size; kwargs...)
end

"""
    growth_simulate(modes; behavior, gcv, size_cv, n_max, rng)

Simulate multi-stage population growth across defined stage modal sizes with
growth variability and size selectivity filtering.

`gcv` and `size_cv` are coefficients of variation, not sizes. Selectivity is taken
from `behavior` rather than passed in as `s50`/`s50_sigma`: those were defaulting
to a literal `50.0`, which is a second source of truth for the same quantity the
species declares as `maturity_l50_male` / `maturity_l50_female`. A caller that
changed the species ogive left this function filtering at 50 mm regardless.
"""
function growth_simulate(
    modes::Vector{Float64};
    behavior::SpeciesBehavior = default_species_behavior(),
    gcv::Float64 = 0.4,
    size_cv::Float64 = 0.05,
    n_max::Int = 10000,
    rng::AbstractRNG = Random.default_rng()
)
    n_stages = length(modes)
    incr = modes[2:end] .- modes[1:(end - 1)]
    W = zeros(Float64, n_max, n_stages)
    W[:, 1] = rand(rng, Normal(modes[1], modes[1] * size_cv), n_max)
    for j in 2:n_stages
        inc = rand(rng, Normal(incr[j - 1], incr[j - 1] * gcv), n_max)
        W[:, j] = W[:, j - 1] .+ inc
    end
    s_modes = selectivity.(Ref(behavior), modes)
    O = deepcopy(W)
    for j in 1:n_stages
        n_drop = round(Int, (1.0 - s_modes[j]) * n_max)
        if n_drop > 0
            drop_indices = randperm(rng, n_max)[1:n_drop]
            O[drop_indices, j] .= NaN
        end
    end
    return (W, O)
end

"""
    sample_population(behavior::SpeciesBehavior, year::Int = -1;
                      sex_ratio = 0.5, params = IBMParameters(),
                      rng = Random.default_rng())

Sample individual traits (degree-days, size, sex, maturity, stage) for
initializing population members.

The stage it samples is derived from `OrganismParams.juvenile_max_stage` rather
than written as a literal. The literals were `5` and `4:7`, which were correct
only while the individuation boundary sat at 6; a renumbering silently turned them
into stages three below where they belonged, and nothing failed because they were
still *valid* stage numbers — they just sampled the wrong part of the life history.
"""
function sample_population(
    behavior::SpeciesBehavior,
    year::Int = -1;
    sex_ratio::Float64 = 0.5,
    params::IBMParameters = IBMParameters(),
    rng::AbstractRNG = Random.default_rng()
)
    # The last aggregate stage is the one just below individuation; agents begin at
    # `juvenile_max_stage` itself.
    last_cohort = params.organism.juvenile_max_stage - 1
    if year == -1
        degdays = rand(rng, Uniform(0.0, params.simulation.initial_degree_days_min))
        sex = (rand(rng) < sex_ratio) ? 0 : 1
        # Individuated agents begin at the aggregate-to-agent boundary.
        stage_val = params.organism.juvenile_max_stage
        sz = get_stage_size(
            behavior, stage_val, sex; type = :random, rng = rng, params = params
        )
        mat = 0
        return (degdays=degdays, size=sz, sex=sex, mat=mat, stage=stage_val)
    else
        degdays = rand(rng, Uniform(0.0, params.simulation.initial_degree_days_min))
        stage_val = rand(rng, max(1, last_cohort - 1):(last_cohort + 2))
        sex = (rand(rng) < sex_ratio) ? 0 : 1
        sz = get_stage_size(
            behavior, stage_val, sex; type = :random, rng = rng, params = params
        )
        mat = 0
        return (degdays=degdays, size=sz, sex=sex, mat=mat, stage=stage_val)
    end
end

"""
    calculate_mass(behavior::SpeciesBehavior, size::Real, sex; kwargs...)

Compute wet body mass from size, sex, and maturity status for a species.
"""
function calculate_mass(
    behavior::SpeciesBehavior,
    size::Real,
    sex;
    kwargs...
)
    error("calculate_mass not implemented for $(typeof(behavior))")
end

function calculate_mass(
    org::Organism;
    stochastic::Bool = false,
    include_eggs::Bool = true,
    rng::AbstractRNG = Random.default_rng(),
    params::IBMParameters = IBMParameters()
)
    somatic_mass = calculate_mass(
        org.behavior,
        org.size,
        org.sex;
        mat = (is_adult(org) ? 1 : 0),
        stochastic = stochastic,
        rng = rng
    )
    egg_mass = (include_eggs && is_ovigerous(org)) ?
        (Float64(org.egg_count) * params.organism.egg_mass_g) : 0.0
    return somatic_mass + egg_mass
end

"""
    build_stages(behavior::SpeciesBehavior; kwargs...)

Construct discrete stage hierarchy for stage-transition modeling.

The stage table is species-specific, so it is defined on the behaviour. A behaviour
that does not provide it is an error rather than a silent substitution of the snow
crab table.
"""
function build_stages(
    behavior::SpeciesBehavior;
    kwargs...
)
    return error(
        """
        $(typeof(behavior)) does not implement build_stages.
        The Leslie stage table must be defined for the behaviour, not defaulted to \
        one species' table here.
        """,
    )
end


"""
    shell_condition(org::Organism, current_time::Real)

Determine the standard fisheries carapace shell condition index (1 through 5)
for an individual organism based on time elapsed since the most recent ecdysis.

# Arguments
- `org::Organism`: Individual organism agent.
- `current_time::Real`: Current simulation timestamp (days).

# Returns
`Int`: Shell condition category (1 to 5).
"""
function shell_condition(
    org::Organism,
    current_time::Real;
    params::IBMParameters = IBMParameters()
)
    elapsed_days = max(0.0, current_time - org.last_growth_event_time)
    breaks = params.organism.shell_condition_days
    category = length(breaks) + 1
    for (index, threshold) in enumerate(breaks)
        if elapsed_days < threshold
            category = index
            break
        end
    end
    return category
end

"""
    calculate_energy_change(temp, food, size; params=IBMParameters(), mass=nothing, dt=1.0)

Compute daily metabolic energy expenditure and realized food intake rate for an individual
organism given local environmental conditions and body size or mass.

# Arguments
- `temp::Real`: Local ambient temperature (°C).
- `food::Real`: Local available food resource stock.
- `size::Real`: Organism size in mm.
- `params::IBMParameters`: Simulation parameters.
- `mass`: Optional body wet mass in grams.
- `dt::Real`: Time step duration in days, used to ensure realized intake does not exceed
  available food stock over the step (`food / dt`).

# Returns
Tuple `(dE_dt, actual_intake)` in mass-scaled somatic reserve units / day (wet-mass
equivalent scaled by `mass^0.75`, rather than SI joules; converted at ecdysis to a
dimensionless condition ratio via `energy_reserve / max(energy_molt_floor, energy_molt_slope * size)`).
"""
function calculate_energy_change(
    temp::Real,
    food::Real,
    size::Real;
    params::IBMParameters = IBMParameters(),
    mass::Union{Real, Nothing} = nothing,
    dt::Real = 1.0
)
    if size <= 0.0 && (mass === nothing || mass <= 0.0)
        return (0.0, 0.0)
    end

    effective_mass = if mass !== nothing && mass > 0.0
        Float64(mass)
    else
        # No sex is known on this (scalar) code path, so average the two
        # sex-specific allometries rather than silently assuming one sex.
        beh = SpeciesBehaviorImpl(params.species)
        0.5 * (calculate_mass(beh, size, :male; mat = 0) +
               calculate_mass(beh, size, :female; mat = 0))
    end

    org = params.organism
    phen = params.phenology
    # Kleiber-style allometric metabolic consumption scaled by Boltzmann-Arrhenius factor
    # anchored at `phen.hatch_temp_ref` (3.0 °C) with activation energy `hatch_arrhenius_ea_ev`.
    mass_scaling = effective_mass^org.metabolic_mass_exponent
    metabolic_temp_factor = arrhenius_rate(
        temp;
        Ea_eV = phen.hatch_arrhenius_ea_ev,
        T_ref_C = phen.hatch_temp_ref
    )
    maintenance_cost = org.metabolic_rate_base * mass_scaling * metabolic_temp_factor

    # Holling Type II functional feeding response modulated by unimodal thermal
    # performance curve centered at `metabolic_optimal_temperature`.
    t_opt = org.metabolic_optimal_temperature
    t_sigma = org.metabolic_optimal_sigma
    thermal_modifier = exp(-((temp - t_opt)^2) / (2.0 * t_sigma^2))
    half_sat = params.environment.half_saturation_food
    food_pos = max(0.0, isfinite(food) ? Float64(food) : 0.0)
    dt_eff = max(Float64(dt), eps())
    intake_demand = org.intake_rate_base * (food_pos / (food_pos + half_sat)) *
                    mass_scaling * thermal_modifier
    actual_intake = min(intake_demand, food_pos / dt_eff)

    # Net energy assimilation. A fraction `specific_dynamic_action` of the
    # assimilated intake is spent on processing, leaving the rest for growth.
    assim_eff = params.environment.assimilation_efficiency
    sda = org.specific_dynamic_action
    if sda < 0.0 || sda > 1.0
        error("specific_dynamic_action must be within [0, 1], received: $(sda)")
    end
    usable_fraction = 1.0 - sda
    net_assimilation = (actual_intake * assim_eff * usable_fraction) - maintenance_cost

    return (net_assimilation, actual_intake)
end

function calculate_energy_change(
    org::Organism,
    temp::Real,
    food::Real;
    params::IBMParameters = IBMParameters()
)
    return calculate_energy_change(temp, food, org.size; params = params, mass = org.mass)
end

"""
    total_benthic_abundance(model)

Total benthic population size, counting both spatial individuals and the
aggregate juvenile cohorts that have not yet individuated.

Carrying capacity must be evaluated against the whole benthic population. Using
only the individuated agents understates density by an order of magnitude during
the juvenile phase, and once the aggregate cohorts are exhausted it makes
carrying capacity completely inert.
"""
function total_benthic_abundance(model)
    total = float(nagents(model))
    aggs = get(abmproperties(model), :aggregate_populations, nothing)
    if aggs !== nothing
        for grp in aggs.groups
            total += grp.abundance
        end
    end
    return total
end

"""
    empirical_measured_abundance(model)

Count the total abundance of the empirically measured benthic size fraction
(benthic instars 8 and older, corresponding to model stage >= 11).
"""
function empirical_measured_abundance(model)
    total = 0.0
    for org in allagents(model)
        if org.stage >= EMPIRICALLY_MEASURED_STAGE || org.is_mature
            total += 1.0
        end
    end
    return total
end

"""
    benthic_carrying_capacity(model)

Derive the benthic carrying capacity ceiling (`K`) for the empirically measured
size fraction (instars 8 and older). If `benthic_carrying_capacity` differs from
`benthic_carrying_capacity_density` (an explicit scalar override), or if the
spatial domain is a micro-scale test grid (`area_km2 < 0.1` km²), the scalar
`env.benthic_carrying_capacity` is returned; otherwise `K = density * area_km2`.
"""
function benthic_carrying_capacity(model)
    env = model.params.environment
    sim = model.params.simulation
    if env.benthic_carrying_capacity != env.benthic_carrying_capacity_density
        return env.benthic_carrying_capacity
    end
    density = env.benthic_carrying_capacity_density
    dims = size(model.temperature_field)
    unit_m = Float64(sim.unit_meters)
    area_km2 = (Float64(dims[1]) * Float64(dims[2]) * (unit_m^2)) / 1.0e6
    if density > 0.0 && area_km2 >= 0.1
        return density * area_km2
    end
    return env.benthic_carrying_capacity
end

"""
    benthic_density_feedback(model)

Density-dependent multiplier for natural mortality, equal to:
`1 + (N_empirical / K)^exponent`
where `N_empirical` is the abundance of the empirically measured size fraction
(benthic instars 8 and older, corresponding to model stage >= 11), and `K` is
the benthic carrying capacity derived from the user-specified density
(`benthic_carrying_capacity_density`, default 6000 / km²) across the domain area.
Younger fractions (< instar 8) are excluded from this ceiling.
"""
function benthic_density_feedback(model)
    env = model.params.environment
    k_cap = benthic_carrying_capacity(model)
    k_cap > 0.0 || return 1.0
    ratio = empirical_measured_abundance(model) / k_cap
    return 1.0 + ratio^env.benthic_carrying_capacity_exponent
end

"""
    density_feedback(model)

The density multiplier to use for this step, computed once in `model_step!` and
cached on the model.

`benthic_density_feedback` depends only on the population, not on the individual,
so evaluating it inside `agent_step!` recomputed the same value once per organism
per day, walking the aggregate cohorts each time. Profiling put a quarter of the
run's time there. The value is refreshed once per step instead, which is exactly
as current: the cohorts and the agent count do not change between `model_step!`
and the agent phase of the same step.

The cached value does go stale as soon as the agent phase removes organisms, so
read `benthic_density_feedback` directly outside a step — the GUI, the reporting
and the criteria evaluation do — rather than reading the cached value.
"""
function density_feedback(model)::Float64
    props = abmproperties(model)
    cached = get(props, :density_feedback, nothing)
    return cached === nothing ? Float64(benthic_density_feedback(model)) : Float64(cached)
end

"""
    current_day_of_year(model)

Day of the model's calendar at `model.current_time`.

`model_step!` computes it for the seasonal cycle and publishes it, so the agent
phase reads it rather than repeating the modulo for every organism. When there is
no step in progress — a GUI tick driving `agent_step!` directly, or a test — it is
computed here.
"""
function current_day_of_year(model)
    props = abmproperties(model)
    cached_time = get(props, :day_of_year_time, nothing)
    if cached_time !== nothing && cached_time == model.current_time
        return get(props, :day_of_year, mod(model.current_time, model.params.simulation.days_per_year))
    end
    return mod(model.current_time, model.params.simulation.days_per_year)
end

"""
    molt_probability(org, current_temp, current_time=0.0; params=IBMParameters())

Calculate the daily probability of undergoing ecdysis for an individual organism.
"""
function molt_probability(
    org::Organism,
    current_temp::Real,
    current_time::Real = 0.0;
    params::IBMParameters = IBMParameters()
)
    if org.is_mature || !params.toggles.use_molting
        return 0.0
    end

    min_intermolt = min_intermolt_days(org.behavior, org.stage)
    days_since_molt = current_time - org.last_growth_event_time
    if days_since_molt < min_intermolt
        return 0.0
    end

    if params.toggles.use_degree_days
        min_dd = required_degree_days(org.behavior, org.stage)
        if org.degree_days < min_dd
            return 0.0
        end
    end

    # Seasonal gate. `molt_season_min_stage` sets the first stage that must molt
    # within the season; earlier stages molt as soon as their physiological
    # requirements are met.
    if org.stage >= params.phenology.molt_season_min_stage
        day_of_year = mod(current_time, params.simulation.days_per_year)
        m_start = params.phenology.molt_season_start
        m_end = params.phenology.molt_season_end
        in_molt_season = (m_start <= m_end) ?
            (m_start <= day_of_year <= m_end) :
            (day_of_year >= m_start || day_of_year <= m_end)
        if !in_molt_season
            return 0.0
        end
    end

    if params.toggles.use_energetics
        required_energy = max(params.organism.energy_molt_floor,
                              params.organism.energy_molt_slope * org.size)
        if org.energy_reserve < required_energy
            return 0.0
        end
    end

    # Ecdysial thermal inhibition. The onset and bandwidth are configurable so
    # that inhibition can be placed above the warmest temperature reached during
    # the molt season; thresholds hardcoded below the seasonal maximum would zero
    # the molt probability for part of the season and stall development.
    onset = params.phenology.molt_thermal_onset
    bandwidth = params.phenology.molt_thermal_bandwidth
    thermal_inhibition = if params.toggles.use_thermal_stress && bandwidth > 0.0 && current_temp > onset
        max(0.0, 1.0 - ((current_temp - onset) / bandwidth)^2)
    else
        1.0
    end

    if thermal_inhibition <= 0.0
        return 0.0
    end

    progress_ratio = if params.toggles.use_degree_days
        org.degree_days / required_degree_days(org.behavior, org.stage)
    else
        days_since_molt / min_intermolt
    end

    lambda_molt = params.organism.molt_hazard_coefficient *
                     min(progress_ratio, params.organism.molt_progress_saturation) * thermal_inhibition
    p_molt = 1.0 - exp(-lambda_molt * params.simulation.dt)

    if p_molt < 0.0 || p_molt > 1.0
        error("Calculated molt probability $(p_molt) outside valid [0, 1] range.")
    end

    return p_molt
end

"""
    check_molt_conditions(org, current_temp, current_time=0.0; params=IBMParameters(), rng=nothing)

Determine whether an individual organism satisfies developmental and seasonal
conditions to initiate ecdysis.
"""
function check_molt_conditions(
    org::Organism,
    current_temp::Real,
    current_time::Real = 0.0;
    params::IBMParameters = IBMParameters(),
    rng::Union{AbstractRNG, Nothing} = nothing
)
    p_molt = molt_probability(org, current_temp, current_time; params = params)
    if p_molt <= 0.0
        return false
    end

    if rng === nothing
        return true
    else
        return rand(rng) < p_molt
    end
end

"""
    perform_molt!(org, current_time, temp=nothing; params=IBMParameters(), rng=Random.default_rng())

Execute ecdysis on `org`: evaluates terminal molt maturation, increments `stage`,
predicts post-growth size (with maturation growth penalty when maturing), updates
wet mass, resets degree-days, and deducts energetic molting expenditure.
"""
function perform_molt!(
    org::Organism,
    current_time::Real,
    temp::Union{Real, Nothing} = nothing;
    params::IBMParameters = IBMParameters(),
    rng::AbstractRNG = Random.default_rng()
)
    if org.is_mature || !params.toggles.use_molting
        return nothing
    end

    sex_code = (org.sex === female) ? 1 : 0
    condition_factor = if params.toggles.use_energetics
        req_e = max(params.organism.energy_molt_floor,
                     params.organism.energy_molt_slope * org.size)
        cond_ratio = org.energy_reserve / req_e
        base_fraction = params.organism.molt_energy_base_fraction
        base_fraction + (1.0 - base_fraction) * tanh(cond_ratio - 1.0)
    else
        1.0
    end

    max_stage = (org.sex === female) ? params.organism.max_stage_female :
                params.organism.max_stage_male
    prob_mat = maturity(
        org.behavior,
        sex_code,
        log(org.size);
        temp = temp,
        maturity_quantile = org.trait_maturity_quantile,
        rng = rng
    )
    is_maturing = (rand(rng) < prob_mat) || (org.stage + 1 >= max_stage)

    prev_mass = org.mass > 0.0 ? org.mass :
        calculate_mass(org; stochastic = false, params = params)
    next_size = predict_postgrowth_size(
        org.behavior,
        org.size;
        sex = sex_code,
        mat = is_maturing ? 1 : 0,
        temp = temp,
        condition = condition_factor,
        rng = rng,
        growth_quantile = org.trait_growth_quantile
    )
    size_cap = (org.sex === female) ? params.species.max_size_female :
               params.species.max_size_male
    target_size = min(next_size, size_cap)

    # Draw the individual wet-mass allometric residual once so structural mass
    # accretion debited from energy_reserve matches the realized post-molt mass.
    sigma_w = params.species.mass_sigma
    mass_factor = exp(rand(rng, Normal(0.0, sigma_w)) - 0.5 * sigma_w^2)
    beta_exact = if org.sex === female
        is_maturing ? params.species.mass_beta_female_mature :
                      params.species.mass_beta_female_immature
    else
        is_maturing ? params.species.mass_beta_male_mature :
                      params.species.mass_beta_male_immature
    end

    target_mass = calculate_mass(
        org.behavior, target_size, sex_code;
        mat = is_maturing ? 1 : 0, stochastic = false
    ) * mass_factor
    delta_mass = max(0.0, target_mass - prev_mass)
    pre_reserve = org.energy_reserve
    if params.toggles.use_energetics && delta_mass > 0.0 && pre_reserve < delta_mass
        avail_mass = prev_mass + max(0.0, pre_reserve)
        scaled_size = org.size *
            (avail_mass / max(prev_mass, eps()))^(1.0 / beta_exact)
        target_size = max(org.size, min(target_size, scaled_size))
        target_mass = min(
            avail_mass,
            calculate_mass(
                org.behavior, target_size, sex_code;
                mat = is_maturing ? 1 : 0, stochastic = false
            ) * mass_factor
        )
        delta_mass = max(0.0, target_mass - prev_mass)
    end

    org.size = min(target_size, size_cap)
    org.stage = min(org.stage + 1, max_stage)

    if is_maturing
        org.is_mature = true
        org.is_mating_ready = true
    end

    org.mass = target_mass
    if params.toggles.use_energetics
        overhead_cap = max(0.0, pre_reserve) * params.organism.molt_energy_retention
        org.energy_reserve = max(0.0, min(overhead_cap, pre_reserve - delta_mass))
    end
    org.last_growth_event_time = Float64(current_time)
    org.degree_days = 0.0

    return nothing
end

"""
    mortality_components(
        org::Organism,
        temp::Real,
        local_density::Real,
        current_time::Real;
        params::IBMParameters = IBMParameters(),
        density_feedback::Real = 1.0,
        on_clamp = nothing
    )

Per-cause daily mortality hazards for one organism, as a `NamedTuple`.

Returns the seven component hazards (`baseline`, `predation`, `soft_shell`,
`starvation`, `thermal`, `senescence`, `cannibalism`) plus `raw_total` before the
cap and `total` after it.

The breakdown exists so a death can be attributed to the hazard that actually
produced it. The previous code computed a single summed probability and then
attributed the death by a rule unrelated to that sum — `is_mature → senescence,
else → predation` — so a juvenile that died of background baseline mortality was
recorded as a predation death, and a mature individual that died of anything at
all was recorded as a senescence death. The published death-cause counts were
therefore fiction, and `deaths_starvation` and `deaths_thermal` were never
incremented at all despite being declared and exported in the run output.

See [`dominant_mortality_cause`](@ref) for the attribution convention.

`density_feedback` multiplies the density-independent baseline hazards. Pass
`benthic_density_feedback(model)` so that `benthic_carrying_capacity` regulates
the individuated population; without it the baseline mortality is independent of
density and carrying capacity has no effect once a cohort is fully individuated.
"""
function mortality_components(
    org::Organism,
    temp::Real,
    local_density::Real,
    current_time::Real;
    params::IBMParameters = IBMParameters(),
    density_feedback::Real = 1.0,
    on_clamp = nothing
)
    dt = params.simulation.dt
    m = params.mortality
    dpy = params.simulation.days_per_year
    # Carrying capacity density feedback applies only to the empirically measured
    # size fraction (instars 8 and older, stage >= 11); younger fractions develop
    # without a strict upper limit.
    feedback = if org.stage >= EMPIRICALLY_MEASURED_STAGE || org.is_mature
        max(1.0, Float64(density_feedback))
    else
        1.0
    end
    # Report, rather than silently absorb, a hazard that reaches the cap. A
    # capped probability is not a probability the model predicted: the individual
    # was certain to die, and the reported value is an artifact of the guard. That
    # indicates a mis-specified rate, and without a warning a run could clamp
    # every step and still look clean.
    #
    # `maxlog = 1` keeps this to one line per session: a run where the cap binds
    # daily would otherwise emit a warning per agent per day.
    default_on_clamp = function (source, raw, cap)
        @warn "daily mortality probability reached hazard_cap; the modelled hazard is at or above a certainty, so the reported probability is the cap, not the model" source =
            source raw = raw cap = cap maxlog = 1
        return nothing
    end
    report_clamp = (on_clamp === nothing) ? default_on_clamp : on_clamp

    if m.hazard_cap < 0.0 || m.hazard_cap > 1.0
        throw(ArgumentError("hazard_cap must be within [0, 1], received: $(m.hazard_cap)"))
    end
    cap = Float64(m.hazard_cap)

    # 1. Background natural mortality cumulative step hazard
    q_mort = org.trait_mortality_quantile
    if q_mort <= 0.0 || q_mort >= 1.0
        error("trait_mortality_quantile must be strictly in (0, 1), received: $(q_mort)")
    end
    individual_mort_factor = exp(
        m.baseline_trait_sigma * quantile(Normal(0.0, 1.0), q_mort)
    )
    base_rate = stage_schedule_lookup(m.baseline_rate_by_stage, org.stage)
    h_base = max(0.0, (base_rate / dpy) * individual_mort_factor * feedback * dt)

    # 2. Predation cumulative step hazard attenuated by size
    size_excess = max(0.0, org.size - m.predation_size_reference)
    h_pred = max(0.0, ((m.rate_predation / dpy) * exp(-m.predation_size_decay * size_excess)) * dt)

    # 3. Soft-shell vulnerability post-ecdysis cumulative step hazard
    days_since_molt = max(0.0, current_time - org.last_growth_event_time)
    h_soft = if days_since_molt > m.soft_shell_duration
        0.0
    else
        tau = max(m.soft_shell_decay_days, eps())
        max(0.0, ((m.rate_soft_shell / dpy) * exp(-days_since_molt / tau)) * dt)
    end

    # 4. Starvation cumulative step hazard
    h_starv = if params.toggles.use_energetics && org.energy_reserve < 0.0
        deficit = -org.energy_reserve
        crit_pool = max(0.5, org.mass * m.starvation_critical_fraction)
        max(0.0, ((m.rate_starvation / dpy) * (1.0 - exp(-deficit / crit_pool))) * dt)
    else
        0.0
    end

    # 5. Thermal stress cumulative step hazard
    h_therm = if params.toggles.use_thermal_stress && temp > m.temp_thermal_stress
        raw_h = ((m.rate_thermal / dpy) *
                 ((temp - m.temp_thermal_stress)^m.thermal_exponent)) * dt
        p_therm_alone = -expm1(-raw_h)
        p_therm_alone > cap && report_clamp(:thermal_stress, p_therm_alone, cap)
        max(0.0, raw_h)
    else
        0.0
    end

    # 6. Senescence cumulative step hazard on terminally molted adults.
    # `is_mature` *is* the terminal-molt condition: `molt_probability` returns
    # zero for a mature animal, so it never molts again whatever its stage
    # number. Gating on `stage >= max_stage` as well excluded every animal that
    # matured before its stage ceiling, which is most of them, so those animals
    # never senesced at all.
    h_sen = if params.toggles.use_senescence &&
               org.is_mature
        age_years = shell_age(org, current_time, params)
        thresh = m.senescence_age_threshold
        if age_years > thresh
            lambda_per_year = m.rate_senescence *
                              exp(m.senescence_exp_rate * (age_years - thresh))
            raw_h = max(0.0, lambda_per_year * dt / dpy)
            p_sen_alone = -expm1(-raw_h)
            p_sen_alone > cap && report_clamp(:senescence, p_sen_alone, cap)
            raw_h
        else
            0.0
        end
    else
        0.0
    end

    # 7. Cannibalism cumulative step hazard on small juveniles
    h_cann = if params.toggles.use_cannibalism &&
                org.size < m.cannibalism_size_threshold && local_density > 0.0
        max(0.0, ((m.rate_cannibalism / dpy) *
                  min(local_density / m.cannibalism_density_reference,
                      m.cannibalism_density_cap)) * dt)
    else
        0.0
    end

    # Competing-risks composition: total probability is 1 - exp(-sum(h_i)),
    # partitioned across causes proportionally to each cause's hazard share.
    h_total = h_base + h_pred + h_soft + h_starv + h_therm + h_sen + h_cann
    raw_total = h_total > 0.0 ? -expm1(-h_total) : 0.0
    inv_h = h_total > 0.0 ? (raw_total / h_total) : 0.0

    base_prob = h_base * inv_h
    predation_prob = h_pred * inv_h
    soft_shell_prob = h_soft * inv_h
    starvation_prob = h_starv * inv_h
    thermal_prob = h_therm * inv_h
    senescence_prob = h_sen * inv_h
    cannibalism_prob = h_cann * inv_h

    total_prob = clamp(raw_total, 0.0, cap)
    if raw_total > cap
        report_clamp(:total, raw_total, cap)
        scale_cap = raw_total > 0.0 ? (total_prob / raw_total) : 0.0
        base_prob *= scale_cap
        predation_prob *= scale_cap
        soft_shell_prob *= scale_cap
        starvation_prob *= scale_cap
        thermal_prob *= scale_cap
        senescence_prob *= scale_cap
        cannibalism_prob *= scale_cap
    end

    return (
        baseline = base_prob,
        predation = predation_prob,
        soft_shell = soft_shell_prob,
        starvation = starvation_prob,
        thermal = thermal_prob,
        senescence = senescence_prob,
        cannibalism = cannibalism_prob,
        raw_total = raw_total,
        total = total_prob
    )
end

"""
    sample_mortality_cause(components, rng=Random.default_rng()) -> Symbol

Sample a single mortality cause from [`mortality_components`](@ref) with
probability proportional to each cause's competing-risks share `p_k / sum(p)`.
Returns `:none` when every component is zero.
"""
function sample_mortality_cause(components, rng::AbstractRNG = Random.default_rng())
    causes = (
        :baseline, :predation, :soft_shell, :starvation,
        :thermal, :senescence, :cannibalism
    )
    total_w = 0.0
    for cause in causes
        total_w += getfield(components, cause)
    end
    total_w <= 0.0 && return :none
    u = rand(rng) * total_w
    acc = 0.0
    for cause in causes
        acc += getfield(components, cause)
        if u <= acc
            return cause
        end
    end
    return causes[end]
end

"""
    dominant_mortality_cause(components) → Symbol

Which hazard most plausibly caused a death, given [`mortality_components`](@ref).
The simulation itself attributes deaths with [`sample_mortality_cause`](@ref);
this function is a deterministic diagnostic for a components table.

Dominant-cause attribution: the largest single component wins, rather than a
fractional split across causes. A competing-risks decomposition would apportion
one death across several causes, which the integer per-cause counters cannot
represent and which would be a modelling claim stronger than the model supports —
these hazards are summed as an approximation, not as mutually exclusive causes.

Returns `:none` when every component is zero.
"""
function dominant_mortality_cause(components)
    causes = (
        :baseline, :predation, :soft_shell, :starvation,
        :thermal, :senescence, :cannibalism
    )
    best = :none
    best_value = 0.0
    for cause in causes
        v = getfield(components, cause)
        if v > best_value
            best = cause
            best_value = v
        end
    end
    return best
end

"""
    calculate_mortality_probability(org, temp, local_density, current_time;
                                    params=IBMParameters(), density_feedback=1.0)

Total daily mortality probability for one organism: baseline natural mortality,
predation, soft-shell post-molt vulnerability, starvation, thermal stress,
senescence and cannibalism, summed and capped.

This is [`mortality_components`](@ref) reduced to its total. Call that directly
when the per-cause breakdown is needed, so a death can be attributed to the
hazard that produced it rather than inferred from the organism's maturity.
"""
function calculate_mortality_probability(
    org::Organism,
    temp::Real,
    local_density::Real,
    current_time::Real;
    params::IBMParameters = IBMParameters(),
    density_feedback::Real = 1.0,
    on_clamp = nothing
)
    return mortality_components(
        org, temp, local_density, current_time;
        params = params,
        density_feedback = density_feedback,
        on_clamp = on_clamp
    ).total
end


"""
    step_aggregate_groups!(model)

Advance aggregate cohort groups (the pelagic stages from zoea1 through the last benthic cohort stage) by one time step `dt`.
Applies continuous stochastic survival (binomial trials) and probabilistic developmental
stage transitions (binomial draws scaling with accumulated physiological development).

Upon completing the last cohort stage (~4 years cumulative development), surviving individuals
undergo individuation into spatial `Organism` agents at `juvenile_max_stage` with 1:1 sex allocation.
"""
function step_aggregate_groups!(
    model;
    behavior::SpeciesBehavior = get(abmproperties(model), :species_behavior, default_species_behavior())
)
    dt = model.dt
    params = model.params
    groups = model.aggregate_populations.groups
    isempty(groups) && return nothing

    nx, ny = size(model.temperature_field)
    surviving_groups = AggregateGroup[]

    for grp in groups
        grp.age_days += dt
        cx = min(max(grp.pos[1], 1), nx)
        cy = min(max(grp.pos[2], 1), ny)
        # Pelagic stages (egg, zoea 1, zoea 2, megalopa) occupy the upper water column;
        # benthic juveniles settle to the seabed and experience bottom temperature.
        is_pelagic = grp.stage < larval_stage_count(behavior)
        props = abmproperties(model)
        temp_field = (is_pelagic && haskey(props, :surface_temperature_field)) ?
                     model.surface_temperature_field : model.temperature_field
        temp = temp_field[cx, cy]
        if params.toggles.use_degree_days
            dd_inc = arrhenius_degree_day_increment(temp, dt; params = params)
            grp.degree_days += dd_inc
        end

        # 1. Stochastic aggregate mortality. Indexed by stage so a shorter
        # schedule holds its last value for the higher stages.
        base_m = stage_schedule_lookup(
            params.mortality.aggregate_baseline_hazards, grp.stage
        )

        # Younger developmental cohorts (stages 0-5) are left without a strict
        # carrying capacity ceiling; density feedback applies to instars >= 8.
        density_feedback = 1.0

        # Thermal survival modulation: for pelagic larvae, survival is maximal at
        # 10-12°C (Ouellet & Sainte-Marie 2018), with quadratic hazard penalty
        # away from `larval_temp_opt`: h_temp(T) = 1 + 0.5 * ((T - T_opt) / sigma)^2
        thermal_mult = if is_pelagic
            t_opt = params.mortality.larval_temp_opt
            t_sig = params.mortality.larval_temp_sigma
            1.0 + 0.5 * ((temp - t_opt) / max(0.5, t_sig))^2
        else
            1.0
        end

        # Over-age developmental penalty for pelagic larvae exceeding maximum duration (84 days)
        days_in_stage = max(0.0, model.current_time - grp.last_growth_time)
        overage_hazard = if is_pelagic && days_in_stage > LARVAL_MAX_STAGE_DAYS
            params.mortality.larval_overage_hazard *
            (days_in_stage - LARVAL_MAX_STAGE_DAYS) / LARVAL_OVERAGE_SCALE_DAYS
        else
            0.0
        end

        hazard_rate = (base_m * thermal_mult * density_feedback) + overage_hazard
        cumulative_hazard = hazard_rate * dt

        if cumulative_hazard < 0.0
            error("Aggregate cumulative mortality hazard $(cumulative_hazard) cannot be negative.")
        end

        surv_prob = exp(-cumulative_hazard)
        n_curr = round(Int, grp.abundance)
        n_surv = if n_curr > 0
            rand(abmrng(model), Binomial(n_curr, surv_prob))
        else
            0
        end

        if n_surv <= 0
            continue
        end

        # 2. Continuous probabilistic transition.
        #
        # A cohort's members do not share a molt threshold. Each one draws its own
        # from a Poisson distribution whose mean is the stage's requirement, so the
        # requirement is the degree-days at which *half* the cohort has become
        # eligible — a 50% transition point, not a gate everyone crosses together.
        # That is what desynchronises a cohort, and it is why the requirement has to
        # be read as a distribution rather than as a threshold.
        #
        # The daily hazard is `h0 * P(threshold already met)`:
        #
        #     h(DD) = h0 * PoissonCDF(X; DD)
        #
        # which is zero at DD = 0, `h0 / 2` at DD = X by construction, and saturates
        # at `h0`. `h0` is `aggregate_transition_hazard`, a daily rate.
        #
        # There are deliberately no hard gates here. The previous form was a logistic
        # in `(DD - X) / (0.15 X)`, which reached its ceiling a third of the way to the
        # next stage and then held it there: the cohort left at full rate while still
        # short of the requirement, which is how a stage configured for half a year
        # was cleared in days.
        #
        # `required_degree_days` and `min_intermolt_days` are *per stage*, not
        # cumulative, and the cohort's `degree_days` is reset on transition.
        days_in_stage = max(0.0, model.current_time - grp.last_growth_time)
        (metric, req, h0) = if model.params.toggles.use_degree_days
            (grp.degree_days, required_degree_days(behavior, grp.stage),
             params.mortality.aggregate_transition_hazard)
        else
            (days_in_stage, min_intermolt_days(behavior, grp.stage),
             params.mortality.aggregate_transition_hazard)
        end

        # Fraction of the cohort whose own threshold has been reached. `req` may be
        # zero, in which case every member is eligible immediately.
        # `cdf(Poisson(req), ...)`, not `poiscdf`: `Distributions` does not export
        # `poiscdf` — it lives in `StatsFuns` — so the shorter name compiles and then
        # throws `UndefVarError` on the first cohort that reaches a transition.
        ready = if req > 0.0
            cdf(Poisson(req), floor(metric))
        else
            1.0
        end
        p_trans = ready > 0.0 ? 1 - exp(-h0 * ready * dt) : 0.0

        n_trans = (p_trans > 0.0 && n_surv > 0) ? rand(abmrng(model), Binomial(n_surv, p_trans)) : 0
        n_remain = n_surv - n_trans

        if n_remain > 0
            grp.abundance = Float64(n_remain)
            push!(surviving_groups, grp)
        end

        if n_trans > 0
            next_stage = grp.stage + 1
            benthic_anchor = Int(params.species.benthic_anchor_stage)
            if next_stage < individuation_stage(params)
                # The boundary comes from `juvenile_max_stage`. This was the literal
                # `5`, which agreed with the default `juvenile_max_stage = 6` only by
                # coincidence: configuring `juvenile_max_stage` to anything else put a
                # cohort into the aggregate branch at the stage the individuation
                # branch should have claimed, and it never became an agent.
                next_sz = (next_stage < benthic_anchor) ?
                          stage_size_lower_bound(behavior, Float64(next_stage), :male) :
                          get_stage_size(behavior, next_stage, :male;
                                     type = :random, rng = abmrng(model), params = params)
                next_wt = calculate_mass(behavior, next_sz, :male; mat = 0, stochastic = true, rng = abmrng(model))
                new_grp = AggregateGroup(
                    id = model.aggregate_populations.next_group_id,
                    stage = next_stage,
                    abundance = Float64(n_trans),
                    size = next_sz,
                    mass = next_wt,
                    age_days = grp.age_days,
                    degree_days = 0.0,
                    last_growth_time = model.current_time,
                    pos = grp.pos
                )
                model.aggregate_populations.next_group_id += 1
                push!(surviving_groups, new_grp)
                if next_stage == benthic_anchor
                    model.total_recruits_settled += n_trans
                end
            elseif next_stage >= individuation_stage(params)
                # Individuation into spatial `Organism` agents at or above the
                # configured juvenile->benthic boundary.
                ind_stage = next_stage
                depth_field = model.depth_field
                hsi_field = model.habitat_quality_field
                has_valid_marine = depth_field[cx, cy] >= 20.0 && hsi_field[cx, cy] > 0.0
                for _ in 1:n_trans
                    rec_sex = (rand(abmrng(model)) < params.leslie.male_split_fraction) ? male :
                          female
                    mean_log_sz = log(
                        get_stage_size(
                            behavior, ind_stage, rec_sex;
                            type = :random, rng = abmrng(model), params = params
                        )
                    )
                    rec_size = exp(
                        rand(
                            abmrng(model),
                            Normal(mean_log_sz, params.environment.settlement_size_log_sd)
                        )
                    )
                    rec_mass = calculate_mass(
                        behavior, rec_size, rec_sex;
                        mat = 0, stochastic = true, rng = abmrng(model)
                    )

                    radius = params.environment.settlement_dispersal_radius
                    dx = rand(abmrng(model), -radius:radius)
                    dy = rand(abmrng(model), -radius:radius)
                    rx = min(max(cx + dx, 1), nx)
                    ry = min(max(cy + dy, 1), ny)
                    valid_cell = depth_field[rx, ry] >= 20.0 && hsi_field[rx, ry] > 0.0
                    if !valid_cell
                        if has_valid_marine
                            rx, ry = cx, cy
                            valid_cell = true
                        else
                            x_lo = max(1, cx - radius)
                            x_hi = min(nx, cx + radius)
                            y_lo = max(1, cy - radius)
                            y_hi = min(ny, cy + radius)
                            for jy in y_lo:y_hi, ix in x_lo:x_hi
                                if depth_field[ix, jy] >= 20.0 && hsi_field[ix, jy] > 0.0
                                    rx, ry = ix, jy
                                    valid_cell = true
                                    break
                                end
                            end
                        end
                    end
                    valid_cell || continue

                    # Offset initial age by `-dt` because `agent_step!` runs later in the
                    # same step (`agents_first = false`) and adds `model.dt`.
                    new_org = add_agent!(
                        (rx, ry),
                        model,
                        ind_stage,
                        rec_sex,
                        max(0.0, grp.age_days - dt),
                        rec_size,
                        rec_mass,
                        model.params.organism.initial_energy,
                        model.current_time,
                        0.0,
                        false,
                        0,
                        0.0,
                        0,
                        false;
                        behavior = behavior
                    )
                    sample_individual_traits!(new_org, model, abmrng(model))
                    model.n_benthic_organisms += 1
                end
            end
        end
    end

    model.aggregate_populations.groups = merge_cohort_groups(surviving_groups)
    return nothing
end

"""
    merge_cohort_groups(groups)

Combine aggregate cohorts that share a stage and a cell.

A cohort that both survives and transitions leaves its survivor group in place and
emits a *new* group for the transitions, at the same cell and the same stage it will
occupy tomorrow. Those children fragment in turn, so the number of groups grew
geometrically with the run: a 500-day run reached 1135 groups for six stages, and
the per-step cost is linear in the group count.

Pelagic cohorts carry no individual identity, so two groups at the same stage and
cell are merged within 25 °C·d developmental quanta. Because exponential survival
and Poisson-CDF transition hazards are nonlinear in degree-days, merging is a
second-order approximation (by Jensen's inequality) rather than strictly exact in
expectation; the 25 °C·d bin width keeps within-bin hazard dispersion small.
Abundances sum; size, mass, age, degree-days and last-growth time become
abundance-weighted means.

Keyed by `(stage, cell, dd_bin)` (25 °C·d developmental quantum), so cohorts in
different cells or at distinct developmental phases within the spring hatch window
stay separate and do not pull late-stage cohorts back below ecdysis thresholds.
"""
function merge_cohort_groups(groups::AbstractVector{AggregateGroup})
    isempty(groups) && return AggregateGroup[]

    index = Dict{Tuple{Int, Int, Int, Int}, AggregateGroup}()
    merged = AggregateGroup[]

    for grp in groups
        grp.abundance <= 0.0 && continue
        dd_bin = floor(Int, grp.degree_days / 25.0)
        key = (grp.stage, Int(grp.pos[1]), Int(grp.pos[2]), dd_bin)
        existing = get(index, key, nothing)
        if existing === nothing
            # Copy, so the caller's array and the previous cohort objects are not
            # aliased into the new state.
            push!(merged, AggregateGroup(
                id = grp.id,
                stage = grp.stage,
                abundance = grp.abundance,
                size = grp.size,
                mass = grp.mass,
                age_days = grp.age_days,
                degree_days = grp.degree_days,
                last_growth_time = grp.last_growth_time,
                pos = grp.pos
            ))
            index[key] = merged[end]
            continue
        end

        total = existing.abundance + grp.abundance
        w_existing = existing.abundance
        w_new = grp.abundance
        existing.size = (w_existing * existing.size + w_new * grp.size) / total
        existing.mass = (w_existing * existing.mass + w_new * grp.mass) / total
        existing.age_days = (w_existing * existing.age_days + w_new * grp.age_days) / total
        existing.degree_days =
            (w_existing * existing.degree_days + w_new * grp.degree_days) / total
        existing.last_growth_time =
            (w_existing * existing.last_growth_time + w_new * grp.last_growth_time) / total
        existing.abundance = total
    end
    return merged
end

"""
    calculate_habitat_suitability(
        temperature::Real,
        depth::Real;
        temp_pref_min::Real = -1.5,
        temp_half::Real = 5.0,
        temp_steepness::Real = 1.0,
        depth_opt::Real = 200.0,
        depth_sigma::Real = 100.0,
        depth_min::Real = 20.0,
        temp_zero_threshold::Real = 10.0
    )::Float64

Compute the Habitat Suitability Index (HSI) for snow crab (*Chionoecetes opilio*)
as the product of thermal and bathymetric suitability components:

```math
HSI = S_T(T) \\times S_z(z)
```

# Thermal Suitability \$S_T(T)\$
A decreasing logistic response representing cold-water preference:
```math
S_T(T) = \\begin{cases}
0, & T \\ge T_{\\text{zero}} \\\\
\\frac{1}{1 + \\exp(k_T (T - T_{50}))} \\cdot w_T(T), & T > T_{50} \\\\
\\frac{1}{1 + \\exp(k_T (T - T_{50}))}, & T \\le T_{50}
\\end{cases}
```
where \$w_T(T) = \\frac{1}{2}\\left(1 + \\cos\\left(\\pi \\frac{T - T_{50}}{T_{\\text{zero}} - T_{50}}\\right)\\right)\$
smoothly tapers the probability to zero at \$T_{\\text{zero}}\$ (default 10.0 °C).

# Bathymetric Depth Suitability \$S_z(z)\$
A Gaussian response centered around optimal depth \$z_{\\text{opt}}\$ (default 200 m, \$\\sigma_z = 100\$ m)
with a smooth cosine boundary window taper at the shallow limit (\$z_{\\min} = 20\$ m) and an open-ended
deep tail:
```math
S_z(z) = \\exp\\left(-\\frac{1}{2}\\left(\\frac{z - z_{\\text{opt}}}{\\sigma_z}\\right)^2\\right) \\cdot w_{\\text{shallow}}(z)
```
where \$w_{\\text{shallow}}(z)\$ smoothly tapers to zero at \$z_{\\min}\$.

# Arguments
- `temperature`: Bottom water temperature in °C.
- `depth`: Bathymetric seabed depth in meters (positive down).
- `temp_pref_min`: Lower thermal preference threshold below which HSI tapers to zero (default: -1.5 °C).
- `temp_half`: Temperature of 50% thermal suitability / optimal inflection (default: 5.0 °C).
- `temp_steepness`: Logistic slope parameter (default: 1.0).
- `depth_opt`: Optimal modal depth (default: 200.0 m).
- `depth_sigma`: Gaussian dispersion around modal depth (default: 100.0 m).
- `depth_min`: Shallow depth limit below which HSI is zero (default: 20.0 m).
- `temp_zero_threshold`: Temperature at which HSI tapers strictly to zero (default: 10.0 °C).

# Returns
Habitat suitability index as a `Float64` in `[0.0, 1.0]`.
"""

function calculate_habitat_suitability(
    temperature::Real,
    depth::Real;
    temp_pref_min::Real = -1.5,
    temp_half::Real = 5.0,
    temp_steepness::Real = 1.0,
    depth_opt::Real = 200.0,
    depth_sigma::Real = 100.0,
    depth_min::Real = 20.0,
    temp_zero_threshold::Real = 10.0
)::Float64
    return TethysHabitat.habitat_suitability(
        temperature, depth;
        temp_pref_min = temp_pref_min,
        temp_half = temp_half,
        temp_steepness = temp_steepness,
        depth_opt = depth_opt,
        depth_sigma = depth_sigma,
        depth_min = depth_min,
        temp_zero_threshold = temp_zero_threshold
    )
end

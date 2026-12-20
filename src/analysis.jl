"""
Data aggregation and statistical analysis tools for organism IBM outputs.

Provides functions to compute empirical maturity ogives, population snapshots,
and growth metrics across stages and life stages.
"""

using DataFrames
using Distributions
using LinearAlgebra
using Optim
using Printf
using Random
using Statistics

"""
    compute_empirical_ogive(df::DataFrame, target_sex::Sex, bins::AbstractRange)

Calculate the empirical proportion of mature organisms within discrete carapace
width bins for a specified sex.

This is a **cross-sectional** measure: it pools every individual of the given
size regardless of age or molt history, so it estimates the probability that an
individual of that size *has ever* matured. The theoretical maturity function
`maturity(sex, log(size))` is instead the probability at a *single ecdysis*.
These are different quantities, related by `1 - (1 - p)^k` where `k` is the
number of ecdyses an individual has had at that size, so the two curves are not
expected to coincide and should not be compared as though they were.

Bins with few individuals are returned with their counts so callers can weight or
discard them; without the counts a proportion computed from two individuals looks
identical to one computed from two hundred.

# Arguments
- `df::DataFrame`: Agent data table containing `:size`, `:sex`, and `:is_mature`.
- `target_sex::Sex`: Sex to evaluate (`male` or `female`).
- `bins::AbstractRange`: Size bin boundaries (e.g. `20.0:5.0:120.0`).
- `min_count::Int`: Bins holding fewer than this many individuals are skipped
  entirely, since their proportions are not interpretable.

# Returns
NamedTuple `(bin_centers, prop_mature, counts)`:
- `bin_centers::Vector{Float64}`: Midpoint size of each reported bin.
- `prop_mature::Vector{Float64}`: Proportion mature in each reported bin.
- `counts::Vector{Int}`: Number of individuals behind each proportion.
"""
function compute_empirical_ogive(
    df::DataFrame,
    target_sex::Union{Sex, Integer},
    bins::AbstractRange;
    min_count::Int = 1
)
    s_target = (target_sex isa Integer) ? ((target_sex == 0) ? male : female) : target_sex
    sex_df = filter(row -> row.sex == s_target, df)
    bin_centers = Float64[]
    prop_mature = Float64[]
    counts = Int[]

    sz_col = :size
    n_bins = length(bins) - 1
    for k in 1:n_bins
        b_min = bins[k]
        b_max = bins[k + 1]

        in_bin = filter(row -> b_min <= row[sz_col] < b_max, sex_df)
        n_in_bin = nrow(in_bin)
        n_in_bin < min_count && continue
        push!(bin_centers, (b_min + b_max) / 2.0)
        if :is_mature in propertynames(in_bin)
            n_mature = count(row -> row.is_mature == true, eachrow(in_bin))
        else
            n_mature = count(s -> s >= 12, in_bin.stage)
        end
        push!(prop_mature, n_mature / n_in_bin)
        push!(counts, n_in_bin)
    end

    return (bin_centers = bin_centers, prop_mature = prop_mature, counts = counts)
end

"""
    compute_empirical_ogive(model, target_sex, bins; min_count=1)

Cross-sectional maturity ogive for `model` and `target_sex`. Accepts `target_sex`
as a `Sex` enum (`male`, `female`) or integer (0 = male, 1 = female). See the
`DataFrame` method for the definition of the quantity returned and the meaning of
`min_count`.
"""
function compute_empirical_ogive(
    model,
    target_sex::Union{Sex, Integer},
    bins::AbstractRange;
    min_count::Int = 1
)
    organisms = collect(allagents(model))
    if isempty(organisms)
        return (bin_centers = Float64[], prop_mature = Float64[], counts = Int[])
    end

    df = DataFrame(
        size = [c.size for c in organisms],
        sex = [c.sex for c in organisms],
        stage = [c.stage for c in organisms],
        is_mature = [c.is_mature for c in organisms]
    )

    actual_sex = if target_sex isa Integer
        (target_sex == 0) ? male : female
    else
        target_sex
    end

    return compute_empirical_ogive(df, actual_sex, bins; min_count = min_count)
end


"""
    cumulative_maturity_curves(sizes, target_sex=nothing; stages=build_stages())

Cumulative ("has ever matured") probability at each size in `sizes`, from the
per-ecdysis `maturity` schedule. With `target_sex` given, returns a single vector
for that sex; with `target_sex === nothing`, returns `(male, female)`.

Each size is taken to have accumulated one maturity opportunity per stage whose
representative size it is at or above, so the value is
``1 - \\prod_{lo \\leq size} (1 - p(lo))``. This is the curve a cross-sectional ogive
estimates, so it is the correct reference for comparing against simulated data.
See [`maturity_ogive_residuals`](@ref).
"""
function cumulative_maturity_curves(
    sizes::AbstractVector{<:Real},
    target_sex::Union{Nothing, Sex, Integer} = nothing;
    behavior::SpeciesBehavior = default_species_behavior(),
    stages::Vector{StageDefinition} = build_stages(behavior)
)
    if isempty(sizes)
        return (target_sex === nothing) ? (Float64[], Float64[]) : Float64[]
    end
    sexes = (target_sex === nothing) ? (male, female) : (target_sex,)
    curves = map(sexes) do sx
        s_target = (sx isa Integer) ? ((sx == 0) ? male : female) : sx
        sex_code = (s_target === male) ? 0 : 1
        # Each ecdysis happens at a stage's representative size, so the maturity
        # draw for that stage is evaluated there. Stage *lower* bounds would
        # systematically understate the accumulated probability, because every
        # bound sits below the current size and the per-ecdysis curve rises with
        # size.
        midpoints = sort!([
            Float64(st.size_mean) for st in stages
            if st.sex === s_target || st.sex === undifferentiated
        ])
        isempty(midpoints) && return zeros(Float64, length(sizes))

        # The ecdysis count is an integer, so the raw product is a step function
        # of size. A cross-sectional ogive is smooth in size, and bins fall
        # between the stage midpoints, so interpolate the cumulative values
        # between midpoints. Monotonicity is preserved because the underlying
        # values increase with midpoint.
        discrete = Float64[]
        surv = 1.0
        for m in midpoints
            surv *= (1.0 - maturity(behavior, sex_code, log(m); deterministic = true))
            push!(discrete, 1.0 - surv)
        end

        map(sizes) do sz_v
            sz = Float64(sz_v)
            sz <= midpoints[1] && return discrete[1]
            sz >= midpoints[end] && return discrete[end]
            j = searchsortedlast(midpoints, sz)
            lo, hi = midpoints[j], midpoints[j + 1]
            denom = hi - lo
            w = denom > 0.0 ? (sz - lo) / denom : 0.0
            return discrete[j] + w * (discrete[j + 1] - discrete[j])
        end
    end

    return (target_sex === nothing) ? (curves[1], curves[2]) : curves[1]
end

"""
    maturity_ogive_residuals(ogive, target_sex; stages=build_stages()) → Vector{Float64}

Squared differences between a cross-sectional ogive from
[`compute_empirical_ogive`](@ref) and the matching *cumulative* theoretical curve.

`maturity(sex, log(size))` is the probability of maturing at a **single ecdysis**,
whereas the empirical ogive pools every individual of a size regardless of age and
therefore estimates the probability of having **ever** matured. Comparing the two
directly is biased against realistic values by construction: an individual at size
`s` has already ecdysed out of every earlier stage, so it has had one maturity
opportunity per stage at or below `s`. With per-ecdysis probabilities `p_i` over
those stages the cumulative probability is ``1 - \\prod_i (1 - p_i)``.

The opportunities are derived from the stage size ranges rather than supplied as a
constant, so the comparison stays like-for-like as the stage model changes. A bin
with no completed stage yet falls back to the single-ecdysis probability, which is
the only opportunity that exists at that size.
"""
function maturity_ogive_residuals(
    ogive,
    target_sex::Union{Sex, Integer};
    stages::Vector{StageDefinition} = build_stages()
)
    isempty(ogive.bin_centers) && return Float64[]
    expected = cumulative_maturity_curves(
        ogive.bin_centers,
        target_sex;
        stages = stages
    )
    return [(ogive.prop_mature[i] - expected[i])^2 for i in eachindex(expected)]
end

"""
    maturity_ogive_mismatch(ogive, target_sex; stages=build_stages()) → Float64

RMSE between a cross-sectional maturity ogive and the matching cumulative
theoretical curve. See [`maturity_ogive_residuals`](@ref) for why the cumulative
curve is the like-for-like comparison. Returns `0.0` for an empty ogive, matching
the previous treatment of "no data" as "no error".
"""
function maturity_ogive_mismatch(
    ogive,
    target_sex::Union{Sex, Integer};
    stages::Vector{StageDefinition} = build_stages()
)
    sq_errors = maturity_ogive_residuals(ogive, target_sex; stages = stages)
    return isempty(sq_errors) ? 0.0 : sqrt(mean(sq_errors))
end

"""
    summarize_population(model)

Compute a statistical snapshot of the current living population in `model`,
including demographic stage distributions and stock biomass indicators.

# Returns
NamedTuple with fields:
- `total_organisms::Int`: Count of alive organisms.
- `total_biomass_kg::Float64`: Total wet biomass of living organisms in kilograms.
- `female_ssb_kg::Float64`: Spawning stock biomass of mature females (kg).
- `male_mature_biomass_kg::Float64`: Biomass of mature males (kg).
- `total_ssb_kg::Float64`: Total spawning stock biomass (mature males + females) in kg.
- `legal_biomass_kg::Float64`: Commercially fishable biomass of legal males in kg.
- `mean_mass::Float64`: Mean body mass across the population in grams.
- `n_males::Int`: Total males.
- `n_females::Int`: Total females.
- `n_adults::Int`: Total mature adults.
- `n_adult_males::Int`: Total adult males.
- `n_adult_females::Int`: Total adult females.
- `n_juveniles::Int`: Total benthic juveniles.
- `n_larvae::Int`: Total planktonic larvae (zoea + megalopa).
- `mean_size::Float64`: Mean size (mm).
- `size_by_stage::Dict{Int, Float64}`: Mean size mapped by stage.
- `count_by_stage::Dict{Int, Int}`: Organism count mapped by stage.
"""
function summarize_population(model)
    orgs = collect(allagents(model))
    total = length(orgs)

    props = abmproperties(model)
    tot_spawned = get(props, :total_eggs_spawned, 0)
    tot_settled = get(props, :total_recruits_settled, 0)

    n_m = count(c -> c.sex === male, orgs)
    n_f = count(c -> c.sex === female, orgs)
    # Maturity-based counts. These are the reproductive classes, so they exclude
    # large individuals that never passed the maturity process.
    n_adm = count(is_mature_male, orgs)
    n_adf = count(is_mature_female, orgs)
    n_ad = n_adm + n_adf
    n_ovig = count(is_ovigerous, orgs)
    tot_eggs = sum(c.egg_count for c in orgs; init = 0)
    adult_sz = model.params.organism.adult_size_threshold
    n_juv = count(c -> !is_adult(c) && c.stage >= 4, orgs)
    n_larv = count(c -> c.stage < 4, orgs)

    count_by_aggregate_stage = Dict{Int, Int}()
    size_by_aggregate_stage = Dict{Int, Float64}()
    mass_by_aggregate_stage = Dict{Int, Float64}()
    n_stage_0 = 0
    n_stages_1_to_5 = 0

    if haskey(props, :aggregate_populations)
        agg_groups = props[:aggregate_populations].groups
        juv_max = model.params.organism.juvenile_max_stage
        n_stage_0 = round(Int, sum(g.abundance for g in agg_groups if g.stage == 0; init = 0.0))
        n_stages_1_to_5 = round(Int, sum(g.abundance for g in agg_groups if g.stage in 1:5; init = 0.0))
        tot_eggs += n_stage_0
        n_larv += round(Int, sum(g.abundance for g in agg_groups if g.stage in (1, 2, 3); init = 0.0))
        n_juv += round(Int, sum(g.abundance for g in agg_groups if 4 <= g.stage < juv_max; init = 0.0))

        for stg in 0:(juv_max - 1)
            stg_grps = filter(g -> g.stage == stg, agg_groups)
            tot_ab = sum(g.abundance for g in stg_grps; init = 0.0)
            count_by_aggregate_stage[stg] = round(Int, tot_ab)
            if tot_ab > 0
                size_by_aggregate_stage[stg] = sum(g.size * g.abundance for g in stg_grps) / tot_ab
                mass_by_aggregate_stage[stg] = sum(g.mass * g.abundance for g in stg_grps) / tot_ab
            else
                size_by_aggregate_stage[stg] = 0.0
                mass_by_aggregate_stage[stg] = 0.0
            end
        end
    end

    mean_size = isempty(orgs) ? 0.0 : mean(c.size for c in orgs)
    mean_wt = isempty(orgs) ? 0.0 : mean(c.mass for c in orgs)

    # Stock biomass metrics (converted from grams to kilograms).
    # Spawning stock uses the *mature* classes, because only mature females
    # extrude broods. Counting large-but-immature individuals here inflated the
    # stock and biased the surplus-production term that divides by it.
    tot_biomass = sum(c.mass for c in orgs; init = 0.0) / 1000.0
    f_ssb = sum(mass_if_mature_female, orgs; init = 0.0) / 1000.0
    m_mat_b = sum(mass_if_mature_male, orgs; init = 0.0) / 1000.0
    tot_ssb = f_ssb + m_mat_b

    legal_sz = model.params.fishery.legal_size_male
    n_leg = count(c -> is_legal_male(c, legal_sz, adult_sz), orgs)
    leg_b = sum(c -> mass_if_legal_male(c, legal_sz, adult_sz), orgs; init = 0.0) / 1000.0

    all_stages = sort(unique(vcat(collect(keys(count_by_aggregate_stage)), Int[c.stage for c in orgs])))
    size_by_stage = Dict{Int, Float64}()
    count_by_stage = Dict{Int, Int}()
    mass_by_stage = Dict{Int, Float64}()

    size_by_stage_male = Dict{Int, Float64}()
    count_by_stage_male = Dict{Int, Int}()
    mass_by_stage_male = Dict{Int, Float64}()

    size_by_stage_female = Dict{Int, Float64}()
    count_by_stage_female = Dict{Int, Int}()
    mass_by_stage_female = Dict{Int, Float64}()

    for stg in all_stages
        stg_orgs = filter(c -> c.stage == stg, orgs)
        stg_m = filter(c -> c.stage == stg && c.sex === male, orgs)
        stg_f = filter(c -> c.stage == stg && c.sex === female, orgs)

        agg_cnt = get(count_by_aggregate_stage, stg, 0)
        agg_sz = get(size_by_aggregate_stage, stg, 0.0)
        agg_wt = get(mass_by_aggregate_stage, stg, 0.0)

        n_ind = length(stg_orgs)
        tot_cnt = n_ind + agg_cnt
        count_by_stage[stg] = tot_cnt

        tot_sz = sum(c.size for c in stg_orgs; init = 0.0) + (agg_sz * agg_cnt)
        size_by_stage[stg] = (tot_cnt > 0) ? (tot_sz / tot_cnt) : 0.0

        tot_wt = sum(c.mass for c in stg_orgs; init = 0.0) + (agg_wt * agg_cnt)
        mass_by_stage[stg] = (tot_cnt > 0) ? (tot_wt / tot_cnt) : 0.0

        agg_m = round(Int, agg_cnt / 2)
        agg_f = agg_cnt - agg_m

        tot_m = length(stg_m) + agg_m
        tot_f = length(stg_f) + agg_f
        count_by_stage_male[stg] = tot_m
        count_by_stage_female[stg] = tot_f

        sz_m = sum(c.size for c in stg_m; init = 0.0) + (agg_sz * agg_m)
        sz_f = sum(c.size for c in stg_f; init = 0.0) + (agg_sz * agg_f)
        size_by_stage_male[stg] = (tot_m > 0) ? (sz_m / tot_m) : 0.0
        size_by_stage_female[stg] = (tot_f > 0) ? (sz_f / tot_f) : 0.0

        wt_m = sum(c.mass for c in stg_m; init = 0.0) + (agg_wt * agg_m)
        wt_f = sum(c.mass for c in stg_f; init = 0.0) + (agg_wt * agg_f)
        mass_by_stage_male[stg] = (tot_m > 0) ? (wt_m / tot_m) : 0.0
        mass_by_stage_female[stg] = (tot_f > 0) ? (wt_f / tot_f) : 0.0
    end

    return (
        total_organisms = total,
        total_biomass_kg = tot_biomass,
        female_ssb_kg = f_ssb,
        male_mature_biomass_kg = m_mat_b,
        total_ssb_kg = tot_ssb,
        legal_biomass_kg = leg_b,
        legal_numbers = n_leg,
        n_legal_males = n_leg,
        total_mature_females = n_adf,
        total_mature_males = n_adm,
        total_fishable_male_mass_kg = leg_b,
        total_mature_male_mass_kg = m_mat_b,
        total_mature_female_mass_kg = f_ssb,
        total_egg_production = tot_spawned,
        mean_mass = mean_wt,
        n_males = n_m,
        n_females = n_f,
        n_adults = n_ad,
        n_adult_males = n_adm,
        n_adult_females = n_adf,
        n_ovigerous_females = n_ovig,
        total_eggs_brooded = tot_eggs,
        total_eggs_spawned = tot_spawned,
        total_recruits_settled = tot_settled,
        n_juveniles = n_juv,
        n_larvae = n_larv,
        mean_size = mean_size,
        n_stage_0 = n_stage_0,
        n_stages_1_to_5 = n_stages_1_to_5,
        count_by_aggregate_stage = count_by_aggregate_stage,
        size_by_aggregate_stage = size_by_aggregate_stage,
        mass_by_aggregate_stage = mass_by_aggregate_stage,
        size_by_stage = size_by_stage,
        count_by_stage = count_by_stage,
        mass_by_stage = mass_by_stage,
        size_by_stage_male = size_by_stage_male,
        count_by_stage_male = count_by_stage_male,
        mass_by_stage_male = mass_by_stage_male,
        size_by_stage_female = size_by_stage_female,
        count_by_stage_female = count_by_stage_female,
        mass_by_stage_female = mass_by_stage_female
    )
end

"""
    extract_stock_recruitment(model)

Hatch records recorded within `model`.

If `abmproperties(model)[:clutch_hatch_records]` holds rows, they are returned as a
`DataFrame`.

Hatching releases stage-1 larvae. Settlement at stage 4 happens months later from
an aggregate cohort that carries no clutch identity, so these records state
hatchlings, not settled recruits; the annual method
`extract_stock_recruitment(agent_df, model_df)` is the spawner-to-settled-recruit
pairing.

# Returns
`DataFrame` with columns:
- `time`: Hatch timestamp (days).
- `spawners`: Maternal egg proxy in thousands (`egg_count / 1000.0`).
- `egg_count`: Total eggs in the clutch.
- `mother_size`, `mother_mass`: Maternal carapace width (mm) and body mass (g).
- `hatchlings`: Stage-1 larvae released.
- `hatchlings_per_spawner`: Hatchlings per unit spawner proxy.
- `density_feedback`: Crowding multiplier at hatching, `1 + (N/K)^exponent`.
"""
function extract_stock_recruitment(model)
    props = abmproperties(model)
    if haskey(props, :clutch_hatch_records)
        raw_df = props[:clutch_hatch_records]
        if nrow(raw_df) > 0
            df = DataFrame(
                time = raw_df.hatch_time,
                spawners = raw_df.egg_count ./ 1000.0,
                egg_count = raw_df.egg_count,
                mother_size = raw_df.mother_size,
                mother_mass = raw_df.mother_mass,
                hatchlings = raw_df.hatchlings,
                density_feedback = raw_df.density_feedback
            )
            df.hatchlings_per_spawner = [
                (df.spawners[i] > 0.0) ? (df.hatchlings[i] / df.spawners[i]) : 0.0
                for i in 1:nrow(df)
            ]
            return df
        end
    end

    return DataFrame(
        time = Float64[],
        spawners = Float64[],
        egg_count = Int[],
        mother_size = Float64[],
        mother_mass = Float64[],
        hatchlings = Int[],
        density_feedback = Float64[],
        hatchlings_per_spawner = Float64[]
    )
end

"""
    extract_stock_recruitment(agent_df::DataFrame, model_df::DataFrame; lag_days=nothing, window_days=nothing, days_per_year=365.0)

Derive population-level annual stock-recruitment timeseries from simulation dataframes.

For each annual cohort window `[t, t + window_days]`, maternal spawner proxy (eggs spawned)
is paired with the resulting benthic recruitment settling in the subsequent lagged window
`[t + lag_days, t + lag_days + window_days]`.

# Arguments
- `agent_df::DataFrame`: Time-stepped agent data collected during simulation.
- `model_df::DataFrame`: Time-stepped model-level data (`:total_eggs_spawned`, `:total_recruits_settled`).
- `lag_days::Real`: Egg incubation plus larval development lag. Defaults to
  `days_per_year`, so the cohort windows stay aligned with the model's calendar
  under a leap-year configuration.
- `window_days::Real`: Annual aggregation window (default: `days_per_year`).
- `days_per_year::Real`: Calendar length to use when either window is not given.

# Returns
`DataFrame` with columns:
- `year::Int`: Spawning cohort index (1, 2, ...).
- `time_spawn::Float64`: Spawning cohort start time.
- `spawners::Float64`: Thousands of eggs spawned in the cohort window.
- `eggs_spawned::Int`: Total eggs extruded in the cohort window.
- `recruits::Int`: Net new Stage 4 recruits settled during the lagged window.
- `recruits_per_spawner::Float64`: Ratio of recruits per unit spawner.
"""
function extract_stock_recruitment(
    agent_df::DataFrame,
    model_df::DataFrame;
    lag_days::Union{Nothing, Real} = nothing,
    window_days::Union{Nothing, Real} = nothing,
    days_per_year::Real = 365.0
)
    # The cohort windows are calendar-year windows, so they have to be the
    # model's calendar. Both defaults used to be the literal 365.0, which silently
    # misaligned every cohort under a leap-year configuration.
    lag = lag_days === nothing ? Float64(days_per_year) : Float64(lag_days)
    window = window_days === nothing ? Float64(days_per_year) : Float64(window_days)
    if nrow(model_df) < 2
        return DataFrame(
            year = Int[],
            time_spawn = Float64[],
            spawners = Float64[],
            eggs_spawned = Int[],
            recruits = Int[],
            recruits_per_spawner = Float64[]
        )
    end

    t_max = maximum(model_df.time)
    n_cohorts = floor(Int, (t_max - lag) / window)

    res_year = Int[]
    res_t_spawn = Float64[]
    res_spawners = Float64[]
    res_eggs = Int[]
    res_recruits = Int[]
    res_rps = Float64[]

    # Cumulative counters are step functions of time, so the value at a window
    # boundary is the last sample at or before it. Reading `first(sub).counter`
    # and `last(sub).counter` instead loses the increment between the previous
    # window's last sample and this window's first one.
    ordered = sort(model_df, :time)
    function counter_at(column::Symbol, t::Real)
        value = 0.0
        for row in eachrow(ordered)
            row.time <= t || break
            value = Float64(row[column])
        end
        return value
    end

    for y in 1:n_cohorts
        t_spawn_start = (y - 1) * window
        t_spawn_end = y * window
        t_rec_start = t_spawn_start + lag
        t_rec_end = t_spawn_end + lag

        delta_eggs = round(Int, counter_at(:total_eggs_spawned, t_spawn_end) -
                                counter_at(:total_eggs_spawned, t_spawn_start))
        delta_rec = round(Int, counter_at(:total_recruits_settled, t_rec_end) -
                               counter_at(:total_recruits_settled, t_rec_start))
        if delta_eggs < 0 || delta_rec < 0
            error("Cumulative counters decreased over a window; expected monotone " *
                  "egg and recruit totals. Got eggs=$(delta_eggs), recruits=$(delta_rec).")
        end

        s_val = delta_eggs / 1000.0
        rps_val = (s_val > 0.0) ? (delta_rec / s_val) : 0.0

        if delta_eggs > 0 || delta_rec > 0
            push!(res_year, y)
            push!(res_t_spawn, t_spawn_start)
            push!(res_spawners, s_val)
            push!(res_eggs, delta_eggs)
            push!(res_recruits, delta_rec)
            push!(res_rps, rps_val)
        end
    end

    return DataFrame(
        year = res_year,
        time_spawn = res_t_spawn,
        spawners = res_spawners,
        eggs_spawned = res_eggs,
        recruits = res_recruits,
        recruits_per_spawner = res_rps
    )
end

"""
    fit_stock_recruitment(spawners, recruits; model_type=:both)

Fit classical fisheries stock-recruitment relationships to empirical `(spawners, recruits)`
observations using analytical least-squares transformations.

# Formulations
1. **Beverton-Holt Model**:
   ``R(S) = \\frac{\\alpha S}{1 + \\beta S}``
   Linearized via reciprocal transformation: ``\\frac{S}{R} = a + b S``,
   where ``\\alpha = 1/a`` and ``\\beta = b/a``.
   - Asymptotic maximum recruitment: ``R_{\\max} = \\alpha / \\beta``.
   - Half-saturation spawner abundance: ``S_{50} = 1 / \\beta``.

2. **Ricker Model**:
   ``R(S) = \\alpha S \\exp(-\\beta S)``
   Linearized via logarithmic transformation: ``\\ln\\left(\\frac{R}{S}\\right) = u - v S``,
   where ``\\alpha = \\exp(u)`` and ``\\beta = v``.
   - Spawner abundance producing peak recruitment: ``S_{\\max} = 1 / \\beta``.
   - Peak recruitment: ``R_{\\max} = \\frac{\\alpha}{\\beta e}``.

# Arguments
- `spawners::AbstractVector{<:Real}`: Vector of spawner proxies (biomass in kg or 10³ eggs).
- `recruits::AbstractVector{<:Real}`: Vector of recruit counts.
- `model_type::Symbol`: `:beverton_holt`, `:ricker`, or `:both` (default: `:both`).

# Returns
NamedTuple containing fitted parameters, goodness-of-fit metrics (``R^2``, AIC),
predictor functions, and optimal model selection.
"""
function fit_stock_recruitment(
    spawners::AbstractVector{<:Real},
    recruits::AbstractVector{<:Real};
    model_type::Symbol = :both
)
    valid_idx = findall(
        i -> spawners[i] > 0.0 && recruits[i] > 0.0,
        eachindex(spawners, recruits)
    )
    n = length(valid_idx)

    if n < 3
        s_mean = isempty(spawners) ? 1.0 : mean(spawners)
        r_mean = isempty(recruits) ? 1.0 : mean(recruits)
        fallback_alpha = (s_mean > 0.0) ? (r_mean / s_mean) : 1.0

        bh_pred = s -> fallback_alpha * s
        rk_pred = s -> fallback_alpha * s

        return (
            n_obs = n,
            is_fitted = false,
            beverton_holt = (
                alpha = fallback_alpha, beta = 0.0, R_max = Inf, S_50 = Inf,
                R2 = 0.0, aic = 0.0, predict = bh_pred
            ),
            ricker = (
                alpha = fallback_alpha, beta = 0.0, S_max = Inf, R_max = Inf,
                R2 = 0.0, aic = 0.0, predict = rk_pred
            ),
            best_model = :none
        )
    end

    s_sub = Float64.(spawners[valid_idx])
    r_sub = Float64.(recruits[valid_idx])
    r_mean = mean(r_sub)
    ss_tot = sum((r - r_mean)^2 for r in r_sub)
    ss_tot = (ss_tot > 1e-12) ? ss_tot : 1.0

    # 1. Beverton-Holt fit: S/R = a + b S
    y_bh = s_sub ./ r_sub
    s_bar = mean(s_sub)
    y_bh_bar = mean(y_bh)
    cov_s_ybh = sum((s_sub[i] - s_bar) * (y_bh[i] - y_bh_bar) for i in 1:n)
    var_s = sum((s - s_bar)^2 for s in s_sub)
    var_s = (var_s > 1e-12) ? var_s : 1.0

    b_bh = cov_s_ybh / var_s
    a_bh = y_bh_bar - b_bh * s_bar

    alpha_bh = (a_bh > 1e-6) ? (1.0 / a_bh) : (r_mean / s_bar)
    beta_bh = (a_bh > 1e-6 && b_bh > 0.0) ? (b_bh / a_bh) : 0.0

    bh_pred = s -> (alpha_bh * s) / (1.0 + beta_bh * s)
    ss_res_bh = sum((r_sub[i] - bh_pred(s_sub[i]))^2 for i in 1:n)
    r2_bh = (ss_tot > 0.0) ? max(0.0, 1.0 - (ss_res_bh / ss_tot)) : 0.0
    aic_bh = n * log(max(1e-12, ss_res_bh / n)) + 4.0
    r_max_bh = (beta_bh > 0.0) ? (alpha_bh / beta_bh) : Inf
    s_50_bh = (beta_bh > 0.0) ? (1.0 / beta_bh) : Inf

    # 2. Ricker fit: ln(R/S) = u - v S
    y_rk = log.(r_sub ./ s_sub)
    y_rk_bar = mean(y_rk)
    cov_s_yrk = sum((s_sub[i] - s_bar) * (y_rk[i] - y_rk_bar) for i in 1:n)
    v_rk = -cov_s_yrk / var_s
    u_rk = y_rk_bar + v_rk * s_bar

    alpha_rk = exp(u_rk)
    beta_rk = v_rk

    rk_pred = s -> alpha_rk * s * exp(-beta_rk * s)
    ss_res_rk = sum((r_sub[i] - rk_pred(s_sub[i]))^2 for i in 1:n)
    r2_rk = (ss_tot > 0.0) ? max(0.0, 1.0 - (ss_res_rk / ss_tot)) : 0.0
    aic_rk = n * log(max(1e-12, ss_res_rk / n)) + 4.0
    s_max_rk = (beta_rk > 0.0) ? (1.0 / beta_rk) : Inf
    r_max_rk = (beta_rk > 0.0) ? (alpha_rk / (beta_rk * exp(1.0))) : Inf

    best_m = if model_type === :beverton_holt
        :beverton_holt
    elseif model_type === :ricker
        :ricker
    else
        (aic_bh <= aic_rk) ? :beverton_holt : :ricker
    end

    return (
        n_obs = n,
        is_fitted = true,
        beverton_holt = (
            alpha = alpha_bh,
            beta = beta_bh,
            R_max = r_max_bh,
            S_50 = s_50_bh,
            R2 = r2_bh,
            aic = aic_bh,
            predict = bh_pred
        ),
        ricker = (
            alpha = alpha_rk,
            beta = beta_rk,
            S_max = s_max_rk,
            R_max = r_max_rk,
            R2 = r2_rk,
            aic = aic_rk,
            predict = rk_pred
        ),
        best_model = best_m
    )
end

"""
    summarize_stock_recruitment(sr_df; fits=nothing)

Produce a formatted textual summary of stock-recruitment dynamics and parameter estimates.
"""
function summarize_stock_recruitment(sr_df::DataFrame; fits = nothing)
    n = nrow(sr_df)
    if n == 0
        return "No stock-recruitment records available for analysis."
    end

    # The table may come from either extractor: the annual method carries
    # `recruits` (settled stage 4), the clutch method `hatchlings` (stage 1).
    recruit_col = (:recruits in propertynames(sr_df)) ? :recruits :
                  ((:hatchlings in propertynames(sr_df)) ? :hatchlings : nothing)
    recruit_col === nothing && error(
        "Stock-recruitment table has neither a `recruits` nor a `hatchlings` column.")
    ratio_col = (recruit_col === :recruits) ? :recruits_per_spawner :
                :hatchlings_per_spawner
    ratio_vals = hasproperty(sr_df, ratio_col) ? sr_df[!, ratio_col] :
                 (sr_df[!, recruit_col] ./ max.(sr_df.spawners, eps()))

    actual_fits = (fits === nothing) ?
        fit_stock_recruitment(sr_df.spawners, sr_df[!, recruit_col]) : fits

    buf = IOBuffer()
    println(buf, "="^70)
    println(buf, "       ORGANISM STOCK-RECRUITMENT ANALYSIS REPORT       ")
    println(buf, "="^70)
    println(buf, " Observations (cohorts/clutches) : ", n)
    println(buf, " Mean Spawner Index              : ", round(mean(sr_df.spawners), digits = 2))
    println(buf, " Mean Recruitment                : ",
            round(mean(sr_df[!, recruit_col]), digits = 2), " (", recruit_col, ")")
    println(buf, " Mean Recruits / Spawner         : ", round(mean(ratio_vals), digits = 3))
    println(buf, "-"^70)

    if actual_fits.is_fitted
        bh = actual_fits.beverton_holt
        rk = actual_fits.ricker
        println(buf, " [Beverton-Holt Model: R = α·S / (1 + β·S)]")
        println(buf, "   - Alpha (initial slope α)   : ", round(bh.alpha, digits = 4))
        println(buf, "   - Beta  (capacity param β)  : ", round(bh.beta, digits = 6))
        println(buf, "   - Asymptotic Max Recruits   : ", isfinite(bh.R_max) ? round(bh.R_max, digits = 1) : "Inf")
        println(buf, "   - Half-Saturation Stock S50 : ", isfinite(bh.S_50) ? round(bh.S_50, digits = 2) : "Inf")
        println(buf, "   - Coefficient of Determination R²: ", round(bh.R2, digits = 3))
        println(buf, "   - AIC Score                 : ", round(bh.aic, digits = 2))
        println(buf, "-"^70)

        println(buf, " [Ricker Model: R = α·S·exp(-β·S)]")
        println(buf, "   - Alpha (density-indep rate): ", round(rk.alpha, digits = 4))
        println(buf, "   - Beta  (overcompensation)  : ", round(rk.beta, digits = 6))
        println(buf, "   - Peak Spawner Stock S_max  : ", isfinite(rk.S_max) ? round(rk.S_max, digits = 2) : "Inf")
        println(buf, "   - Maximum Recruitment R_max : ", isfinite(rk.R_max) ? round(rk.R_max, digits = 1) : "Inf")
        println(buf, "   - Coefficient of Determination R²: ", round(rk.R2, digits = 3))
        println(buf, "   - AIC Score                 : ", round(rk.aic, digits = 2))
        println(buf, "-"^70)
        println(buf, " Preferred Model by AIC        : ", uppercase(string(actual_fits.best_model)))
    else
        println(buf, " Insufficient sample size for parametric non-linear curve fitting (N < 3).")
    end
    println(buf, "="^70)

    return String(take!(buf))
end


# Modular analysis components
include("analysis_io.jl")
include("analysis_surplus.jl")
include("analysis_leslie_criteria.jl")
include("analysis_empirical.jl")

# ==============================================================================
# Package-Local Persistence & Annual Production Extraction
# ==============================================================================

"""
    resolve_simulation_results_path(path::AbstractString) -> String

Resolve a results collection path beneath `data/results`. Paths outside the project are rejected.
"""
function resolve_simulation_results_path(path::AbstractString)::String
    value = strip(String(path))
    isempty(value) && throw(ArgumentError("simulation results path cannot be empty"))
    namespace = tethysbio_data_path("results")
    if isabspath(value)
        return tethysbio_project_path(value)
    end
    relative = normpath(value)
    if relative == "." || relative == ".." ||
        startswith(relative, "..$(Base.Filesystem.path_separator)")
        throw(ArgumentError("simulation results paths must remain inside $(namespace): $(path)"))
    end
    return tethysbio_project_path(joinpath(namespace, relative))
end

function _simulation_results_metadata(
    dt_year::Real,
    frequency_days::Real,
    snapshot_day::Union{Nothing, Real},
    meta::AbstractDict
)
    keys_out = String["dt_year", "frequency_days", "snapshot_day"]
    values_out = String[string(dt_year), string(frequency_days), string(snapshot_day)]
    for key in sort!(collect(keys(meta)); by = string)
        push!(keys_out, string(key))
        push!(values_out, repr(meta[key]))
    end
    return DataFrame(key = keys_out, value = values_out)
end

function _write_annual_production_collection(
    path::AbstractString,
    ann_df::DataFrame;
    dt_year::Real,
    frequency_days::Real,
    snapshot_day::Union{Nothing, Real},
    meta::AbstractDict
)
    collection = resolve_simulation_results_path(path)
    mkpath(collection)
    annual_path = joinpath(collection, "annual_production.parquet")
    open(annual_path; write = true, create = true, truncate = true) do io
        Parquet2.writefile(io, annual_path, ann_df; compression_codec = :zstd)
    end
    metadata_path = joinpath(collection, "run_metadata.parquet")
    metadata = _simulation_results_metadata(dt_year, frequency_days, snapshot_day, meta)
    open(metadata_path; write = true, create = true, truncate = true) do io
        Parquet2.writefile(io, metadata_path, metadata; compression_codec = :zstd)
    end
    return collection
end

"""
    save_simulation_results(path, agent_df, model_df; dt_year=365.0,
                            frequency_days=dt_year, snapshot_day=274.0,
                            recruitment_stage=nothing, male_split_fraction=0.5,
                            meta=Dict())

Extract annual production indicators and save them as compressed Parquet tables inside
TethysBio's `data/results` directory. The collection contains `annual_production.parquet`
and `run_metadata.parquet`.

# Returns
The absolute path to the collection directory.
"""
function save_simulation_results(
    path::AbstractString,
    agent_df::DataFrame,
    model_df::DataFrame;
    dt_year::Real = 365.0,
    frequency_days::Real = dt_year,
    snapshot_day::Union{Nothing, Real} = 274.0,
    recruitment_stage::Union{Nothing, Int} = nothing,
    male_split_fraction::Float64 = 0.5,
    meta::AbstractDict = Dict{Symbol, Any}()
)
    ann_df = extract_annual_production(
        agent_df,
        model_df;
        dt_year = Float64(dt_year),
        frequency_days = Float64(frequency_days),
        snapshot_day = isnothing(snapshot_day) ? nothing : Float64(snapshot_day),
        recruitment_stage = recruitment_stage,
        male_split_fraction = male_split_fraction
    )
    return _write_annual_production_collection(
        path,
        ann_df;
        dt_year = dt_year,
        frequency_days = frequency_days,
        snapshot_day = snapshot_day,
        meta = meta
    )
end

"""
    load_simulation_results(path) -> DataFrame

Load the `annual_production` Parquet table from a package-local results collection.
"""
function load_simulation_results(path::AbstractString)
    collection = resolve_simulation_results_path(path)
    table_path = joinpath(collection, "annual_production.parquet")
    isfile(table_path) || error("Annual production Parquet table not found: $(table_path)")
    dataset = open(table_path, "r") do io
        Parquet2.Dataset(io)
    end
    try
        return DataFrame(dataset; copycols = true)
    finally
        close(dataset)
    end
end

"""
    ANNUAL_PRODUCTION_SCHEMA

Authoritative column order and element type of the `extract_annual_production`
output. Both the empty and the populated path assemble their `DataFrame` from
this, so a run too short to produce a sample still has the same schema as a full
one. Previously the empty path returned 14 columns and the populated path 17, so
`.day` failed only on the runs you were already debugging.
"""
const ANNUAL_PRODUCTION_SCHEMA = (
    # `sample_index`, not `year`: it counts snapshots, so it reads 1, 2, 3...
    # regardless of the calendar date a run starts on. The calendar position of
    # a snapshot is `day` (day of year) plus `time` (elapsed days).
    (:sample_index, Int),
    (:day, Float64),
    (:time, Float64),
    (:total_numbers, Float64),
    (:total_biomass_kg, Float64),
    (:legal_numbers, Float64),
    (:mature_females, Float64),
    (:mature_males, Float64),
    (:fishable_male_biomass_kg, Float64),
    (:mature_male_biomass_kg, Float64),
    (:mature_female_biomass_kg, Float64),
    (:total_egg_production, Float64),
    (:annual_egg_production, Float64),
    (:catch_total, Float64),
    (:catch_legal, Float64),
    (:surplus_production_total, Float64),
    (:surplus_production_legal, Float64)
)

"""
    empty_annual_production(agent_df = nothing; recruitment_stage = nothing,
                            male_split_fraction = 0.5) → DataFrame

Zero-row `DataFrame` carrying the full annual production schema.

The per-stage columns are added when `agent_df` carries them, and
`recruits_male` when a `recruitment_stage` is supplied and the matching stage
count was collected, so the empty path has the same columns as the populated
one for the same arguments.
"""
function empty_annual_production(
    agent_df = nothing;
    recruitment_stage::Union{Nothing, Int} = nothing,
    male_split_fraction::Float64 = 0.5
)
    df = DataFrame(
        [name => Vector{T}() for (name, T) in ANNUAL_PRODUCTION_SCHEMA]
    )
    # Keep the empty path schema-identical to the populated one, including the
    # dynamically propagated per-stage columns, so a short run returns the same
    # columns as a long one (M12).
    if agent_df !== nothing
        for st in 0:30
            src_col = Symbol("count_stage_$(st)")
            dst_col = Symbol("stage_$(st + 1)")
            if src_col in propertynames(agent_df)
                df[!, dst_col] = Float64[]
            end
        end
        if recruitment_stage !== nothing &&
           Symbol("count_stage_$(recruitment_stage)") in propertynames(agent_df)
            df[!, :recruits_male] = Float64[]
        end
    end
    return df
end

"""
    annual_production_targets(t_max::Real; dt_year = 365.0,
                              frequency_days = dt_year,
                              snapshot_day = 274.0) → Vector{Float64}

Elapsed times at which [`extract_annual_production`](@ref) takes its snapshots.

When `frequency_days` equals `dt_year` the result is one time per year at
`snapshot_day`. When `frequency_days` is sub-annual the result starts one
interval in and steps by `frequency_days`. The regime depends only on
`frequency_days`, so an explicit `snapshot_day` always takes effect.

Shared with the live-snapshot progress reporting in the CLI script, so the
printed progress lines land on the same instants as the data rows.
"""
function annual_production_targets(
    t_max::Real;
    dt_year::Real = 365.0,
    frequency_days::Real = dt_year,
    snapshot_day::Union{Nothing, Real} = 274.0
)
    freq = (frequency_days > 0.0) ? Float64(frequency_days) : Float64(dt_year)
    is_annual = isapprox(freq, dt_year; rtol = 0.0, atol = 1e-9)
    first_day = if is_annual
        (snapshot_day === nothing) ? Float64(dt_year) : Float64(snapshot_day)
    else
        freq
    end

    targets = Float64[]
    t_curr = first_day
    while t_curr <= t_max
        push!(targets, t_curr)
        t_curr += freq
    end
    return targets
end

"""
    extract_annual_production(agent_df::DataFrame, model_df::DataFrame;
                              dt_year::Float64 = 365.0,
                              frequency_days::Float64 = dt_year,
                              snapshot_day::Union{Nothing, Float64} = 274.0)

Aggregate simulation output into abundance, demographic components, commercial catches,
and realized surplus production metrics sampled at specified intervals.

Sampling times are governed by `frequency_days` (default: 365.0 days = 1 year) and
`snapshot_day` (default: 274.0 = ~1 September). When `frequency_days` equals
`dt_year`, one snapshot is taken per year at day `snapshot_day`
(t = (yr - 1) * dt_year + snapshot_day), and the `day` column is that same
`snapshot_day` for every row. When `frequency_days` is sub-annual, snapshots are
taken every `frequency_days` days starting one interval in, and `day` is the
genuine day of year for each sample. The choice of regime depends only on
`frequency_days`, so passing `snapshot_day` explicitly always takes effect.

# Arguments
- `agent_df::DataFrame`: Agent time-series metrics.
- `model_df::DataFrame`: Model time-series metrics.
- `dt_year::Float64`: Days per annual time step (default: 365.0).
- `frequency_days::Float64`: Output sampling frequency in days (default: 365.0 = 1 year).
- `snapshot_day::Union{Nothing, Float64}`: Day of calendar year (1-365) to sample snapshots
  (default: 274.0 = ~1 September).
- `recruitment_stage::Union{Nothing, Int}`: Biological stage whose male abundance is
  recorded as `recruits_male`; `nothing` omits the column.
- `male_split_fraction::Float64`: Male share used to split the pooled stage count.

# Returns
`DataFrame` with columns:
- `sample_index::Int`: Snapshot counter (1, 2, ...). Not a calendar year: it counts
  samples, so a run starting on any date reads the same.
- `day::Float64`: Calendar day of year at each snapshot.
- `time::Float64`: Elapsed days at snapshot.
- `total_numbers::Float64`: Total living organism abundance (N_t).
- `total_biomass_kg::Float64`: Total wet mass of the population in kg.
- `legal_numbers::Float64`: Legal-sized adult male abundance (N_{legal, t}).
- `mature_females::Float64`: Total number of morphometrically mature females.
- `mature_males::Float64`: Total number of morphometrically mature males.
- `fishable_male_biomass_kg::Float64`: Total wet mass of legal fishable males in kg.
- `mature_male_biomass_kg::Float64`: Total wet mass of mature males in kg.
- `mature_female_biomass_kg::Float64`: Total wet mass of mature females (SSB_F) in kg.
- `total_egg_production::Float64`: Cumulative egg production across the stock.
- `annual_egg_production::Float64`: Egg production during the interval.
- `catch_total::Float64`: Harvest removal during interval in numbers (C_t).
- `catch_legal::Float64`: Commercial catch of legal males during interval.
  Identical to `catch_total` in this model, because the fishery removes an animal
  only when it passes the legal-size test.
- `surplus_production_total::Float64`: Realized production (N_{t+1} - N_t + C_t).
  The final sample is `NaN`: production over the last interval needs the next
  sample and is not estimable.
- `surplus_production_legal::Float64`: Realized legal production (same convention).
- `recruits_male::Float64`: Male abundance at `recruitment_stage`, present only when
  that stage was requested and its count was collected.

The empty and populated paths are both built from `ANNUAL_PRODUCTION_SCHEMA`, so
a short run returns the same columns as a long one.
"""
function extract_annual_production(
    agent_df::DataFrame,
    model_df::DataFrame;
    dt_year::Float64 = 365.0,
    frequency_days::Float64 = dt_year,
    snapshot_day::Union{Nothing, Float64} = 274.0,
    recruitment_stage::Union{Nothing, Int} = nothing,
    male_split_fraction::Float64 = 0.5
)
    if isempty(agent_df) || !(:time in propertynames(agent_df))
        return empty_annual_production(
            agent_df;
            recruitment_stage = recruitment_stage,
            male_split_fraction = male_split_fraction
        )
    end
    t_max = maximum(agent_df.time)
    freq = (frequency_days > 0.0) ? frequency_days : dt_year
    t_targets = annual_production_targets(
        t_max;
        dt_year = dt_year,
        frequency_days = frequency_days,
        snapshot_day = snapshot_day
    )
    n_samples = length(t_targets)

    if n_samples < 1
        return empty_annual_production(
            agent_df;
            recruitment_stage = recruitment_stage,
            male_split_fraction = male_split_fraction
        )
    end

    num_col = if :length_stage in propertynames(agent_df)
        :length_stage
    elseif :count_stage in propertynames(agent_df)
        :count_stage
    elseif :total_organisms in propertynames(agent_df)
        :total_organisms
    elseif :total_numbers in propertynames(agent_df)
        :total_numbers
    else
        first(names(agent_df))
    end

    tot_mass_col = if :sum_mass in propertynames(agent_df)
        :sum_mass
    elseif :sum_weight in propertynames(agent_df)
        :sum_weight
    elseif :total_biomass_kg in propertynames(agent_df)
        :total_biomass_kg
    else
        nothing
    end

    # No fallback to an adult-male count here: the legal-male count is defined by
    # the configured legal size, and substituting a size-threshold count for it
    # would report a number that ignores the fishery regulation.
    legal_col = if :count_is_legal_male in propertynames(agent_df)
        :count_is_legal_male
    elseif :legal_numbers in propertynames(agent_df)
        :legal_numbers
    else
        nothing
    end

    mat_f_col = if :count_is_mature_female in propertynames(agent_df)
        :count_is_mature_female
    elseif :count_is_adult_female in propertynames(agent_df)
        :count_is_adult_female
    elseif :mature_females in propertynames(agent_df)
        :mature_females
    elseif :n_adult_females in propertynames(agent_df)
        :n_adult_females
    else
        nothing
    end

    mat_m_col = if :count_is_mature_male in propertynames(agent_df)
        :count_is_mature_male
    elseif :count_is_adult_male in propertynames(agent_df)
        :count_is_adult_male
    elseif :mature_males in propertynames(agent_df)
        :mature_males
    elseif :n_adult_males in propertynames(agent_df)
        :n_adult_males
    else
        nothing
    end

    leg_mass_col = if :sum_mass_if_legal_male in propertynames(agent_df)
        :sum_mass_if_legal_male
    elseif :fishable_male_biomass_kg in propertynames(agent_df)
        :fishable_male_biomass_kg
    elseif :legal_biomass_kg in propertynames(agent_df)
        :legal_biomass_kg
    else
        nothing
    end

    mat_m_mass_col = if :sum_mass_if_mature_male in propertynames(agent_df)
        :sum_mass_if_mature_male
    elseif :mature_male_biomass_kg in propertynames(agent_df)
        :mature_male_biomass_kg
    else
        nothing
    end

    mat_f_mass_col = if :sum_mass_if_mature_female in propertynames(agent_df)
        :sum_mass_if_mature_female
    elseif :mature_female_biomass_kg in propertynames(agent_df)
        :mature_female_biomass_kg
    elseif :female_ssb_kg in propertynames(agent_df)
        :female_ssb_kg
    else
        nothing
    end

    total_n_vec = Float64[]
    total_m_vec = Float64[]
    legal_n_vec = Float64[]
    mat_f_n_vec = Float64[]
    mat_m_n_vec = Float64[]
    leg_mass_vec = Float64[]
    mat_m_mass_vec = Float64[]
    mat_f_mass_vec = Float64[]
    time_vec = Float64[]
    year_vec = Int[]

    for k in 1:n_samples
        t_target = t_targets[k]
        idx = argmin(abs.(agent_df.time .- t_target))
        push!(year_vec, k)
        push!(time_vec, agent_df.time[idx])
        push!(total_n_vec, Float64(agent_df[idx, num_col]))

        tm_val = if tot_mass_col in (:sum_mass, :sum_weight)
            Float64(agent_df[idx, tot_mass_col]) / 1000.0
        elseif tot_mass_col !== nothing
            Float64(agent_df[idx, tot_mass_col])
        else
            0.0
        end
        push!(total_m_vec, tm_val)

        l_val = (legal_col !== nothing) ? Float64(agent_df[idx, legal_col]) : 0.0
        push!(legal_n_vec, l_val)

        mf_val = (mat_f_col !== nothing) ? Float64(agent_df[idx, mat_f_col]) : 0.0
        push!(mat_f_n_vec, mf_val)

        mm_val = (mat_m_col !== nothing) ? Float64(agent_df[idx, mat_m_col]) : 0.0
        push!(mat_m_n_vec, mm_val)

        lm_val = if leg_mass_col == :sum_mass_if_legal_male
            Float64(agent_df[idx, leg_mass_col]) / 1000.0
        elseif leg_mass_col !== nothing
            Float64(agent_df[idx, leg_mass_col])
        else
            0.0
        end
        push!(leg_mass_vec, lm_val)

        mmm_val = if mat_m_mass_col == :sum_mass_if_mature_male
            Float64(agent_df[idx, mat_m_mass_col]) / 1000.0
        elseif mat_m_mass_col !== nothing
            Float64(agent_df[idx, mat_m_mass_col])
        else
            0.0
        end
        push!(mat_m_mass_vec, mmm_val)

        mfm_val = if mat_f_mass_col == :sum_mass_if_mature_female
            Float64(agent_df[idx, mat_f_mass_col]) / 1000.0
        elseif mat_f_mass_col !== nothing
            Float64(agent_df[idx, mat_f_mass_col])
        else
            0.0
        end
        push!(mat_f_mass_vec, mfm_val)
    end

    catch_vec = zeros(Float64, n_samples)
    egg_prod_cum_vec = zeros(Float64, n_samples)
    egg_prod_ann_vec = zeros(Float64, n_samples)

    # 1. Handle Egg Production (Cumulative and Periodical/Annual)
    if :total_eggs_spawned in propertynames(model_df) || :total_egg_production in propertynames(model_df)
        cum_col = if :total_eggs_spawned in propertynames(model_df)
            :total_eggs_spawned
        else
            :total_egg_production
        end

        for k in 1:n_samples
            t_target = t_targets[k]
            idx = argmin(abs.(model_df.time .- t_target))
            egg_prod_cum_vec[k] = Float64(model_df[idx, cum_col])
        end
        egg_prod_ann_vec[1] = egg_prod_cum_vec[1]
        for k in 2:n_samples
            egg_prod_ann_vec[k] = max(0.0, egg_prod_cum_vec[k] - egg_prod_cum_vec[k - 1])
        end
    end

    # 2. Handle Catch (Periodical)
    if :total_catch_numbers in propertynames(model_df)
        cum_catches = Float64[]
        for k in 1:n_samples
            t_target = t_targets[k]
            idx = argmin(abs.(model_df.time .- t_target))
            push!(cum_catches, Float64(model_df.total_catch_numbers[idx]))
        end
        catch_vec[1] = cum_catches[1]
        for k in 2:n_samples
            catch_vec[k] = max(0.0, cum_catches[k] - cum_catches[k - 1])
        end
    end

    sp_total = zeros(Float64, n_samples)
    sp_legal = zeros(Float64, n_samples)
    for k in 1:(n_samples - 1)
        sp_total[k] = total_n_vec[k + 1] - total_n_vec[k] + catch_vec[k + 1]
        sp_legal[k] = legal_n_vec[k + 1] - legal_n_vec[k] + catch_vec[k + 1]
    end
    # Production over the final interval cannot be computed: it needs the next
    # sample. Record it as `NaN` rather than copying the previous interval's value,
    # which would report a real number that no data support.
    sp_total[n_samples] = NaN
    sp_legal[n_samples] = NaN

    # Genuine day of year, so this is correct for annual and sub-annual sampling
    # alike. With an annual frequency it is constant at `snapshot_day`.
    day_vec = [mod(t, dt_year) == 0.0 ? dt_year : mod(t, dt_year) for t in time_vec]
    sample_index_vec = Int.(year_vec)

    cols = (
        sample_index = sample_index_vec,
        day = day_vec,
        time = time_vec,
        total_numbers = total_n_vec,
        total_biomass_kg = total_m_vec,
        legal_numbers = legal_n_vec,
        mature_females = mat_f_n_vec,
        mature_males = mat_m_n_vec,
        fishable_male_biomass_kg = leg_mass_vec,
        mature_male_biomass_kg = mat_m_mass_vec,
        mature_female_biomass_kg = mat_f_mass_vec,
        total_egg_production = egg_prod_cum_vec,
        annual_egg_production = egg_prod_ann_vec,
        catch_total = catch_vec,
        # The same series as `catch_total`, and that is not a shortcut. `agent_step!`
        # removes an animal through the fishery only when `is_legal_male` passes, so
        # every animal this model harvests is a legal male and the two catch series
        # cannot differ. They are reported separately because stock assessment
        # convention separates them, and a caller that assumes they are independent
        # would double-count the removals. If a configuration ever admits sublegal
        # harvest, this stops being true and the two columns must be computed
        # separately.
        catch_legal = catch_vec,
        surplus_production_total = sp_total,
        surplus_production_legal = sp_legal
    )

    df = DataFrame([name => cols[name] for (name, _) in ANNUAL_PRODUCTION_SCHEMA])

    # Propagate per-stage counts from the agent observations (count_stage_i)
    # into the annual table as stage_i columns, so extract_annual_stage_matrix
    # can use the real stage structure instead of reconstructing it (M12).
    for st in 0:30
        src_col = Symbol("count_stage_$(st)")
        dst_col = Symbol("stage_$(st + 1)")
        if src_col in propertynames(agent_df)
            stage_vec = Float64[]
            for k in 1:n_samples
                idx = argmin(abs.(agent_df.time .- t_targets[k]))
                push!(stage_vec, Float64(agent_df[idx, src_col]))
            end
            df[!, dst_col] = stage_vec
        end
    end

    # Male recruitment index at `recruitment_stage`, used by the delay-difference
    # fit and the stock-recruitment panel. The per-stage counts pool both sexes,
    # so they are split with the same allocation applied at individuation.
    if recruitment_stage !== nothing
        0.0 <= male_split_fraction <= 1.0 || throw(ArgumentError(
            "male_split_fraction must be within [0, 1], received: $(male_split_fraction)"))
        src_col = Symbol("count_stage_$(recruitment_stage)")
        if src_col in propertynames(agent_df)
            stage_col = Symbol("stage_$(recruitment_stage + 1)")
            df[!, :recruits_male] = male_split_fraction .* df[!, stage_col]
        end
    end

    return df
end


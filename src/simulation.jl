"""
    simulation.jl

Simulation engine for the organism Individual-Based Model (IBM).

Implements spatial environment initialization, daily agent stepping (energetics,
molting, natural and fishing mortality, dispersal, mating, and hatching), daily
environmental stepping (seasonal temperature cycling and food replenishment),
and simulation execution governed by granular process toggles.
"""

using Agents
using DataFrames
using Random
using Statistics
using Distributions
using TOML

"""
    parameter_structs() → Tuple of (field, struct, section)

Single source of truth for the configuration surface. The field is the name of the
slot holding that struct inside `IBMParameters`, the struct is its type, and the
section is the TOML section that carries it.

`config_field_types`, `config_section_map`, `reconstruct_params` and
`ibm_configuration_sections` all derive from this, so a new parameter struct
cannot be added to one and forgotten in another — the omission mode that let the
GUI's Reset button drop a parameter, and that let a documented TOML key fail the
"every TOML key is a parameter" check.
"""
parameter_structs() = (
    (:toggles, ProcessToggles, "toggles"),
    (:simulation, SimulationParams, "simulation"),
    (:environment, EnvironmentParams, "environment"),
    (:organism, OrganismParams, "organism"),
    (:species, SpeciesParams, "species"),
    (:phenology, PhenologyParams, "phenology"),
    (:mortality, MortalityParams, "mortality"),
    (:fishery, FisheryParams, "fishery"),
    (:output, OutputParams, "output"),
    (:leslie, LeslieParams, "leslie"),
    (:criteria, CriteriaParams, "criteria"),
)

"""
    config_field_types()

Map every declared parameter field to its type, derived from the parameter
structs. Field names are unique across the structs, so this map is
unambiguous and stays correct as structs gain fields.
"""
function config_field_types()
    types = Dict{Symbol, DataType}()
    for (_, struct_type, _) in parameter_structs()
        for field in fieldnames(struct_type)
            types[field] = fieldtype(struct_type, field)
        end
    end
    return types
end

"""
    config_field_type(key::Symbol)

Declared type of parameter `key`, or `nothing` when the name is not a parameter.
Used to coerce command-line strings to the type the struct expects.
"""
config_field_type(key::Symbol) = get(config_field_types(), key, nothing)

"""
    parameter_struct_defaults()

Collect the declared default of every field across all parameter structs into a
flat `Dict{Symbol, Any}`. This is the single source of truth for default values
and is derived automatically, so a new struct field appears here with no edit.
"""
function parameter_struct_defaults()
    defaults = Dict{Symbol, Any}()
    for (_, struct_type, _) in parameter_structs()
        base = struct_type()
        for field in fieldnames(struct_type)
            defaults[field] = getfield(base, field)
        end
    end
    return defaults
end

"""
    default_ibm_configuration()

Return the default configuration dictionary for the organism IBM simulation,
specifying spatial grid geometry, runtime duration, environmental forcings,
bioenergetics, life-history phenology, fishery dynamics, process toggles, and
output handling.

Values come from the parameter struct defaults, so `configs/default.toml` and
the structs can never silently disagree: the TOML is the documented,
user-editable record, and the structs are the programmatic fallback.

# Returns
`Dict{Symbol, Any}` containing all baseline parameter keys and values.
"""
function default_ibm_configuration()
    config = parameter_struct_defaults()

    # Grid is addressed as a pair in the flat configuration, so derive it from
    # the struct's `grid_nx`/`grid_ny` fields.
    config[:grid] = (config[:grid_nx], config[:grid_ny])

    # Result collections and generated files are kept under the project directory.
    config[:output_dir] = "outputs"
    config[:save_path] = "simulation_results"
    config[:animation_file] = "organism_animation.mp4"

    # Default n_agents is the sum of the initial sex cohort vectors.
    config[:n_agents] = round(
        Int,
        sum(config[:initial_female_cohort]) + sum(config[:initial_male_cohort])
    )

    sync_grid_dimensions!(config)
    return config
end

"""
    sync_grid_dimensions!(config::AbstractDict; explicit=nothing)

Keep the two representations of the spatial grid in agreement.

`grid_nx` and `grid_ny` are the declared parameter fields, while `grid` is the
`(nx, ny)` pair that the model constructor consumes. Whichever spelling a
configuration layer supplies, the other is derived from it.

Configurations are assembled in layers (defaults, baseline file, species overlay,
command line, keyword overrides). Without the `explicit` set, a value inherited
from an earlier layer would masquerade as a local choice and overwrite what the
current layer actually set, so callers pass the keys this layer supplied.

# Arguments
- `config`: configuration dictionary, modified in place.
- `explicit`: keys set by the current layer, or `nothing` to accept whichever
  spelling is already present.
"""
function sync_grid_dimensions!(
    config::AbstractDict;
    explicit::Union{Nothing, Union{AbstractSet, AbstractVector}} = nothing
)
    grid_set = (explicit === nothing || :grid in explicit) && haskey(config, :grid)
    nx_set = (explicit === nothing || :grid_nx in explicit) && haskey(config, :grid_nx)
    ny_set = (explicit === nothing || :grid_ny in explicit) && haskey(config, :grid_ny)

    if grid_set
        grid_value = config[:grid]
        if isa(grid_value, AbstractVector)
            config[:grid] = (Int(grid_value[1]), Int(grid_value[2]))
        end
        if isa(config[:grid], Tuple)
            config[:grid_nx] = Int(config[:grid][1])
            config[:grid_ny] = Int(config[:grid][2])
        end
    elseif nx_set || ny_set
        nx = Int(get(config, :grid_nx, 100))
        ny = Int(get(config, :grid_ny, 100))
        config[:grid_nx] = nx
        config[:grid_ny] = ny
        config[:grid] = (nx, ny)
    end
    return config
end

"""
    runtime_config_keys() → Set{Symbol}

Configuration keys that are meaningful to a run but are not parameter struct
fields: paths, CLI-only switches, and the `grid` pair that the flat configuration
uses in place of `grid_nx`/`grid_ny`.

`load_ibm_configuration` treats a key that is neither a declared parameter nor one
of these as a mistake, because it is otherwise copied into the configuration and
then silently dropped when the parameter structs are built.
"""
runtime_config_keys() = Set{Symbol}([
    :n_agents,
    :grid,
    :unit,
    :cell_size_m,
    :output_dir,
    :save_path,
    :animation_file,
    :log_file,
    :csv_prefix,
    :save,
    :plot,
    :help,
    :gui,
    :gui_simple,
    :config_file,
    :species_config_file,
    :fishery_on,
])

"""
    cli_switch_keys() → Set{Symbol}

Command-line switch names that are consumed while parsing the argument vector and
never appear as a key in a configuration file.

`--config` is the reason this is separate from [`runtime_config_keys`](@ref): the
pre-scan uses it to locate the configuration files before the main loop runs, and
it is recorded on the config dict as `config_file`, never as `config`. A switch
like that must not be reported as an unrecognized parameter when the generic
branch encounters it, and it must not be accepted as a TOML key either.
"""
cli_switch_keys() = Set{Symbol}([:config, :html])

"""
    known_config_keys() → Set{Symbol}

Every key a configuration file may legitimately declare: all parameter struct
fields plus [`runtime_config_keys`](@ref).
"""
known_config_keys() = union(Set(keys(config_field_types())), runtime_config_keys())

"""
    unknown_config_keys(file_keys; known = known_config_keys()) → Vector{Symbol}

Subset of `file_keys` that names neither a declared parameter nor a runtime key,
sorted for a stable message.
"""
function unknown_config_keys(
    file_keys;
    known::Set{Symbol} = known_config_keys()
)
    return sort!(collect(setdiff(Set(file_keys), known)))
end

"""
    load_ibm_configuration(filepath::String; base_config=nothing)

Read a TOML configuration file and return a flat `Dict{Symbol, Any}` of settings,
optionally overlaying loaded values on top of a `base_config` dictionary.
Alias keys are normalized via `sync_grid_dimensions!`.

Keys that are neither declared parameters nor runtime keys are reported as a
warning. They used to be copied into the configuration and then dropped without a
word when the parameter structs were built, so a typo, an abbreviation, or a key
renamed in an overlay silently did nothing.
"""
function load_ibm_configuration(
    filepath::String;
    base_config::Union{Nothing, AbstractDict} = nothing
)
    if !isfile(filepath)
        error("Configuration file not found: $(filepath)")
    end

    raw = TOML.parsefile(filepath)
    flat = base_config === nothing ? Dict{Symbol, Any}() : deepcopy(base_config)

    # Track which keys this file actually set. Layers are loaded in order
    # (defaults, baseline, species overlay), so a value inherited from an
    # earlier layer must never be allowed to overwrite an explicit value from
    # the file being loaded.
    file_keys = Set{Symbol}()
    for (section, kvs) in raw
        if isa(kvs, AbstractDict)
            for (k, v) in kvs
                key = Symbol(k)
                flat[key] = v
                push!(file_keys, key)
            end
        else
            key = Symbol(section)
            flat[key] = kvs
            push!(file_keys, key)
        end
    end

    sync_grid_dimensions!(flat; explicit = file_keys)

    if haskey(flat, :unit) && !haskey(flat, :unit_meters)
        flat[:unit_meters] = Float64(flat[:unit])
    elseif haskey(flat, :cell_size_m) && !haskey(flat, :unit_meters)
        flat[:unit_meters] = Float64(flat[:cell_size_m])
    end

    # If n_agents was not explicitly set in the loaded file, update or initialize it
    # from the resolved initial cohort vectors.
    if !(:n_agents in file_keys) && haskey(flat, :initial_female_cohort) &&
       haskey(flat, :initial_male_cohort)
        flat[:n_agents] = round(
            Int,
            sum(flat[:initial_female_cohort]) + sum(flat[:initial_male_cohort])
        )
    end

    # Report keys that will have no effect. Silently dropping them is how a
    # misspelled or renamed key survived in a shipped configuration file: the run
    # completes, the setting simply never applies, and nothing says so.
    unknown = unknown_config_keys(file_keys)
    if !isempty(unknown)
        @warn "configuration file declares keys that are not parameters and will be ignored" file =
            filepath keys = unknown
    end

    return flat
end
load_ibm_configuration(filepath::String, base_config::AbstractDict) =
    load_ibm_configuration(filepath; base_config = base_config)


"""
    ibm_configuration_sections()

Ordered list of TOML section names used by `save_ibm_configuration`.
"""
ibm_configuration_sections() = [section for (_, _, section) in parameter_structs()]

"""
    config_section_map()

Derive the configuration key to TOML section mapping directly from the parameter
struct definitions, so that adding a field to any parameter struct automatically
routes it to the correct section. This removes the hand-maintained duplicate
mapping that previously had to be edited in lockstep with the structs.
"""
function config_section_map()
    section_map = Dict{Symbol, String}()
    for (_, struct_type, section) in parameter_structs()
        for field in fieldnames(struct_type)
            section_map[field] = section
        end
    end
    return section_map
end

"""
    save_ibm_configuration(filepath::String, config::AbstractDict)

Serialize a simulation configuration dictionary to a structured TOML file.
Keys are routed to sections by `config_section_map()`.
"""
function save_ibm_configuration(filepath::String, config::AbstractDict)
    sections = Dict{String, Dict{String, Any}}(
        name => Dict{String, Any}() for name in ibm_configuration_sections()
    )
    section_map = config_section_map()

    # `grid` is a derived pair of `grid_nx`/`grid_ny`; persisting it as well
    # would duplicate those fields in the emitted TOML.
    write_grid = !(haskey(config, :grid_nx) && haskey(config, :grid_ny))

    for (k, v) in config
        sym_k = Symbol(k)
        (sym_k === :grid && !write_grid) && continue
        sec = get(section_map, sym_k, "simulation")
        # TOML has no tuple type, so render tuples as arrays.
        value = isa(v, Tuple) ? [Int(x) for x in v] : v
        sections[sec][string(sym_k)] = value
    end

    open(filepath, "w") do io
        TOML.print(io, sections)
    end

    return filepath
end

"""
    initialize_model(config_filepath::String; kwargs...)

Initialize an individual-based model loading base parameters from a TOML configuration
file, with optional keyword argument overrides.
"""
Base.@kwdef mutable struct ModelProperties{B<:SpeciesBehavior}
    current_time::Float64 = 0.0
    temperature_field::Matrix{Float64}
    surface_temperature_field::Matrix{Float64}
    depth_field::Matrix{Float64}
    baseline_temperature_field::Matrix{Float64}
    baseline_surface_temperature_field::Matrix{Float64}
    food_availability_field::Matrix{Float64}
    habitat_quality_field::Matrix{Float64}
    monthly_bottom::Any = nothing
    monthly_surface::Any = nothing
    mean_bottom::Union{Nothing, Float64, Matrix{Float64}} = nothing
    mean_surface::Union{Nothing, Float64, Matrix{Float64}} = nothing
    mean_hsi::Union{Nothing, Float64, Matrix{Float64}} = nothing
    dt::Float64 = 1.0
    params::IBMParameters = IBMParameters()
    total_eggs_spawned::Int = 0
    annual_eggs_spawned::Float64 = 0.0
    total_recruits_settled::Int = 0
    total_catch_numbers::Int = 0
    total_catch_biomass_kg::Float64 = 0.0
    total_molts::Int = 0
    deaths_predation::Int = 0
    deaths_baseline::Int = 0
    deaths_soft_shell::Int = 0
    deaths_starvation::Int = 0
    deaths_thermal::Int = 0
    deaths_senescence::Int = 0
    deaths_cannibalism::Int = 0
    deaths_fishery::Int = 0
    n_benthic_organisms::Int = 0
    n_mature_males::Int = 0
    n_mature_females::Int = 0
    n_legal_males::Int = 0
    clutch_hatch_records::DataFrame = DataFrame(
        hatch_time = Float64[],
        mother_size = Float64[],
        mother_mass = Float64[],
        egg_count = Int[],
        hatchlings = Int[],
        density_feedback = Float64[]
    )
    aggregate_populations::AggregatePopulations = AggregatePopulations()
    species_behavior::B = default_species_behavior()
    day_of_year::Float64 = 0.0
    day_of_year_time::Float64 = 0.0
    step_callback::Any = nothing
    scheduler::Any = nothing
    seeded_activation_order::Bool = true
    density_feedback::Float64 = 1.0
    no_take_line::Int = 0
    exclusion_boxes::Vector{ExclusionBox} = ExclusionBox[]
    crowding_ratios::Matrix{Float64} = zeros(Float64, 1, 1)
    crowding_box_size::Int = 1
    crowding_tile_delta::Float64 = 0.0
end

Base.haskey(p::ModelProperties, k::Symbol) = hasfield(typeof(p), k)
Base.getindex(p::ModelProperties, k::Symbol) = getfield(p, k)
Base.setindex!(p::ModelProperties, v, k::Symbol) = setfield!(p, k, convert(fieldtype(typeof(p), k), v))
Base.get(p::ModelProperties, k::Symbol, default) = hasfield(typeof(p), k) ? getfield(p, k) : default

function initialize_model(config_filepath::String; kwargs...)
    config = load_ibm_configuration(config_filepath)
    return initialize_model(config; kwargs...)
end

"""
    struct_from_config(::Type{T}, config::AbstractDict) where {T}

Build parameter struct `T` from its own declared defaults, overriding any field
whose name appears in `config` and coercing the value to the field's declared
type.

Constructing the structs field-by-field at each call site duplicated the field
list, so a parameter added to a struct silently kept its default whenever the
duplicated list was not updated in step. Deriving the values from `T`'s own
definition makes that class of drift impossible.
"""
function struct_from_config(::Type{T}, config::AbstractDict) where {T}
    values = Any[]
    for field in fieldnames(T)
        declared = fieldtype(T, field)
        if haskey(config, field)
            push!(values, coerce_to_declared(declared, config[field], field))
        else
            push!(values, getfield(T(), field))
        end
    end
    return T(values...)
end

"""
    coerce_to_declared(declared::Type, value, field::Symbol)

Convert a configuration value to a parameter field's declared type, converting
numeric widths (a TOML float landing on an `Int` field, or vice versa) and
leaving values that already match alone.

Strings are parsed rather than rejected: `Float64("3.5")` is a `MethodError` in
Julia, so a numeric setting that arrived as text (a command-line argument, an
environment variable, a hand-edited overlay that quoted its numbers) could not be
coerced at all, which is the one case this function exists to handle.

Raises with a message naming the field and the offending value if the conversion
is impossible. Use [`try_coerce_to_declared`](@ref) for a non-throwing form.
"""
function coerce_to_declared(declared::Type, value, field::Symbol)
    declared === Any && return value
    try
        if declared <: Bool
            return value isa Bool ? value :
                   !(lowercase(strip(string(value))) in ("false", "0", "no", "off", ""))
        elseif declared <: Integer
            value isa Integer && return value
            f = to_number(value, field)
            return round(Int, f)
        elseif declared <: AbstractFloat
            value isa Real && return Float64(value)
            return to_number(value, field)
        elseif declared <: AbstractString
            return string(value)
        elseif declared <: AbstractVector
            values = value isa AbstractVector ? value : [value]
            # A vector parameter may be declared with a non-numeric element type.
            # `stage_labels` is a list of plot names, and coercing its entries with
            # `to_number` failed on the first one, so every configuration load that
            # carried a name list raised rather than reading it.
            if eltype(declared) <: AbstractString
                # Broadcast over the *element* type. `declared.(x)` would call
                # `Vector{String}(x)`, which is not a constructor.
                return eltype(declared).(string.(values))
            end
            parsed = [to_number(v, field) for v in values]
            return declared <: AbstractVector{<:Integer} ?
                   declared.(Int.(round.(Int, parsed))) : declared(Float64.(parsed))
        end
        return declared === typeof(value) ? value : convert(declared, value)
    catch err
        err isa CoercionError && rethrow()
        error(
            "Configuration value for `$(field)` could not be converted to " *
            "$(declared): got $(repr(value)) ($(sprint(showerror, err)))"
        )
    end
end

"""
    CoercionError

Raised internally when a configuration value cannot be converted to the declared
type, carrying the field name so the message can name it.
"""
struct CoercionError <: Exception
    field::Symbol
    declared::Type
    value::Any
end

function Base.showerror(io::IO, e::CoercionError)
    print(io, "configuration value for `", e.field, "` cannot be converted to ",
        e.declared, ": got ", repr(e.value))
    return nothing
end

"""
    to_number(value, field::Symbol) → Float64

Numeric value of `value`, parsing it if it is text. Used by
[`coerce_to_declared`](@ref) so that a quoted number from a configuration source
is accepted rather than rejected with a `MethodError`.
"""
function to_number(value, field::Symbol)
    value isa Real && return Float64(value)
    if value isa AbstractString
        parsed = tryparse(Float64, strip(value))
        parsed === nothing || return parsed
    elseif value isa AbstractChar || value isa Symbol
        parsed = tryparse(Float64, strip(string(value)))
        parsed === nothing || return parsed
    end
    throw(CoercionError(field, Float64, value))
end

"""
    try_coerce_to_declared(declared::Type, value, field::Symbol) → Union{Some, Nothing}

Non-throwing [`coerce_to_declared`](@ref). Returns `Some(converted)` on success
and `nothing` when the value cannot be converted, so a caller that wants to
distinguish "bad setting" from "good setting" need not catch.
"""
function try_coerce_to_declared(declared::Type, value, field::Symbol)
    try
        return Some(coerce_to_declared(declared, value, field))
    catch
        return nothing
    end
end

"""
    fishery_open(params::IBMParameters, day_of_year) -> Bool

Whether the fishery is open to harvest on a given day of the year.

The window is `fishery.fishing_season_start` to `fishing_season_end`, given in
the same day convention as every other seasonal window in the model: the
day-of-year is `mod(time, days_per_year)`, so `0` is the first day of the model
year. It may wrap the year end: a start greater than the end is a season running
from the start through the end of the year and into the next. A plain
`start <= day <= end` test reduces that to *never open*, and the failure is
invisible, because an always-closed season looks exactly like the fishery having
been switched off.
"""
function fishery_open(params::IBMParameters, day_of_year::Real)
    fishery_active(params) || return false
    f = params.fishery
    dpy = params.simulation.days_per_year
    lo, hi = f.fishing_season_start, f.fishing_season_end
    d = mod(day_of_year, dpy)
    for (name, v) in (("fishing_season_start", lo), ("fishing_season_end", hi))
        if !(0.0 <= v <= dpy)
            @warn "Fishing season bound lies outside the calendar; the fishery " *
                  "will never open." parameter = name value = v days_per_year = dpy maxlog = 1
            return false
        end
    end
    lo <= hi && return lo <= d <= hi
    return d >= lo || d <= hi
end

"""
    initialize_model(config::AbstractDict; kwargs...)

Initialize an individual-based model from a configuration dictionary,
with optional keyword argument overrides.
"""
function initialize_model(config::AbstractDict; kwargs...)
    merged = deepcopy(config)
    # Keyword overrides are the highest-precedence layer, so they must be applied
    # to the grid pair before the grid is read back out of the merged dictionary.
    override_keys = Set(Symbol.(keys(kwargs)))
    for (k, v) in kwargs
        merged[Symbol(k)] = v
    end
    sync_grid_dimensions!(merged; explicit = override_keys)

    if haskey(merged, :unit) && !haskey(merged, :unit_meters)
        merged[:unit_meters] = Float64(merged[:unit])
    elseif haskey(merged, :cell_size_m) && !haskey(merged, :unit_meters)
        merged[:unit_meters] = Float64(merged[:cell_size_m])
    end

    grid_dim = get(merged, :grid, (50, 50))
    if isa(grid_dim, AbstractVector)
        grid_dim = (Int(grid_dim[1]), Int(grid_dim[2]))
    end

    dt = Float64(get(merged, :dt, 1.0))
    seed = get(merged, :seed, 1234)

    # Parameter structs are built generically from the merged configuration. Each
    # struct is instantiated from its own declared defaults and any field present in
    # the configuration is overridden, coerced to the field's declared type. Listing
    # fields by hand here meant a new parameter silently fell back to its default
    # whenever this function was not updated alongside the struct.
    toggles = struct_from_config(ProcessToggles, merged)
    env = struct_from_config(EnvironmentParams, merged)
    org_params = struct_from_config(OrganismParams, merged)
    phen = struct_from_config(PhenologyParams, merged)
    fish = struct_from_config(FisheryParams, merged)
    mort = struct_from_config(MortalityParams, merged)
    spec = struct_from_config(SpeciesParams, merged)
    leslie_params = struct_from_config(LeslieParams, merged)
    crit = struct_from_config(CriteriaParams, merged)
    outp = struct_from_config(OutputParams, merged)

    params = IBMParameters(
        toggles = toggles,
        # Built from the configuration, not field by field. It used to be assembled
        # from `dt`, `seed` and the grid alone, so everything else the file declares
        # — including the three initial-abundance vectors — was silently dropped on
        # this path, and a run configured through a file seeded nothing at all.
        # `dt`, `seed` and the grid are already in `merged`: `sync_grid_dimensions!`
        # wrote the pair from `:grid`, so they are read here rather than restated.
        simulation = struct_from_config(SimulationParams, merged),
        environment = env,
        organism = org_params,
        phenology = phen,
        # These four were never built from `merged` and so were silently dropped on
        # the configuration path: `[mortality]`, `[species]`, `[leslie]` and
        # `[criteria]` had no effect on a run started from a file, and every value in
        # them fell back to the struct default. `[mortality]` was the expensive one —
        # it made every "which mortality term is doing this" experiment return the
        # same answer, because the rates under test were never the ones being used.
        mortality = mort,
        fishery = fish,
        output = outp,
        species = spec,
        leslie = leslie_params,
        criteria = crit
    )

    # Drop `grid` from the splat: it has already been normalised above, and
    # leaving it in would override the normalised tuple with the raw vector.
    kwargs_filtered = Dict(k => v for (k, v) in kwargs if k != :grid)
    return initialize_model(
        grid = grid_dim,
        dt = dt,
        params = params,
        seed = seed,
        n_agents = get(merged, :n_agents, nothing);
        kwargs_filtered...
    )
end

"""
    build_habitat_quality_field(params::EnvironmentParams, grid::Tuple{Int, Int}, rng::AbstractRNG)

Generate the initial synthetic habitat suitability index (HSI) field on `grid`.

In synthetic mode (`use_geodata == false`), `params.habitat_offset` acts as the mean
suitability (defaulting to `params.habitat_quality_mean` when 0.0), and
`params.habitat_multiplier` scales the standard deviation / amplitude of spatial noise:
`clamp.(randn(rng, grid) .* (habitat_multiplier * habitat_quality_sd) .+ μ, 0.0, 1.0)`.
"""
function build_habitat_quality_field(params::EnvironmentParams,
    grid::Tuple{Int, Int}, rng::AbstractRNG)
    μ = params.habitat_offset != 0.0 ? params.habitat_offset : params.habitat_quality_mean
    σ = params.habitat_multiplier * params.habitat_quality_sd
    field = clamp.(randn(rng, grid) .* σ .+ μ, 0.0, 1.0)
    return field
end

"""
    build_geodata_environmental_fields(
        env_params::EnvironmentParams,
        grid::Tuple{Int, Int};
        depth_map::Union{Nothing, Matrix{Float64}} = nothing,
        verbose::Bool = false
    )

Construct bathymetry, bottom temperature, and habitat suitability index (HSI)
fields using datasets stored locally within TethysBio.

# Mathematical and Analytical Workflow
1. Spatial coordinate mesh:
   Discretizes the spatial domain `(domain_lon, domain_lat)` into regular `nx` by `ny`
   geographic coordinates.
2. Seabed Bathymetry:
   If `depth_map` is not provided, loads bathymetric data from the local TethysBio data
   directory or fetches it there.
   Depth is extracted as `max(0.0, -elevation)`.
3. Seabed Bottom Temperature:
   Loads local climatological hydrography (Zarr or NetCDF) and samples temperature
   at seabed depth `z`.
4. Habitat Suitability Index (HSI):
   Evaluates `calculate_habitat_suitability(temperature, depth)` across the grid.

# Arguments
- `env_params`: `EnvironmentParams` specifying domain bounds and data providers.
- `grid`: Spatial grid dimensions `(nx, ny)`.
- `depth_map`: Optional pre-computed depth matrix.
- `verbose`: Diagnostic reporting toggle.

# Returns
NamedTuple `(depth = depth_field, temperature = temp_field, hsi = hsi_field)`.
"""
function build_geodata_environmental_fields(
    env_params::EnvironmentParams,
    grid::Tuple{Int, Int};
    depth_map::Union{Nothing, Matrix{Float64}} = nothing,
    verbose::Bool = false
)
    nx, ny = grid
    lon_bounds = env_params.domain_lon
    lat_bounds = env_params.domain_lat
    length(lon_bounds) >= 2 || error("domain_lon requires [min_lon, max_lon]")
    length(lat_bounds) >= 2 || error("domain_lat requires [min_lat, max_lat]")

    lon_range = (Float64(lon_bounds[1]), Float64(lon_bounds[2]))
    lat_range = (Float64(lat_bounds[1]), Float64(lat_bounds[2]))

    lons = range(lon_range[1], lon_range[2], length = nx)
    lats = range(lat_range[1], lat_range[2], length = ny)

    # 1. Bathymetric depth field
    depth_field = if depth_map !== nothing
        size(depth_map) == grid || error(
            "depth_map dimensions $(size(depth_map)) do not match grid $(grid)")
        abs.(Float64.(copy(depth_map)))
    else
        store_dir = TethysBio.environmental_store_dir(env_params)
        mkpath(store_dir)
        bathy_path = TethysBio.local_bathymetry_path(store_dir)
        if bathy_path === nothing
            bathy_path = TethysBio.fetch_local_bathymetry!(
                env_params, store_dir; verbose = true
            )
        end
        bathy_ds = TethysBio.load_environmental_dataset(
            bathy_path; backend = endswith(bathy_path, ".nc") ? :ncdatasets : nothing
        )
        bathy_itp = TethysBio.environmental_bathymetry_interpolator(bathy_ds)
        d_mat = zeros(Float64, nx, ny)
        for j in 1:ny, i in 1:nx
            val = bathy_itp(lons[i], lats[j])
            if !isfinite(val)
                val = scotian_shelf_regional_elevation(lons[i], lats[j])
            end
            d_mat[i, j] = max(0.0, -val)
        end
        d_mat
    end

    # 2. Bottom and upper water column (pelagic) temperature from hydrography
    store_dir = TethysBio.environmental_store_dir(env_params)
    hydro_path = TethysBio.local_hydrography_path(env_params, store_dir)

    monthly_bottom = Vector{Matrix{Float64}}(undef, 12)
    monthly_surface = Vector{Matrix{Float64}}(undef, 12)

    has_hydro_data = false
    if hydro_path !== nothing && (isfile(hydro_path) || isdir(hydro_path))
        try
            hydro_ds = TethysBio.load_environmental_dataset(hydro_path)
            if hasproperty(hydro_ds, :variables)
                h_lons_raw, _ = TethysBio.environmental_axis(hydro_ds, :lon)
                h_lats_raw, _ = TethysBio.environmental_axis(hydro_ds, :lat)
                h_deps_raw, _ = TethysBio.environmental_axis(hydro_ds, :depth)

                z_coords = if !isempty(h_deps_raw) && minimum(h_deps_raw) > -0.5 * maximum(abs, h_deps_raw)
                    -Float64.(h_deps_raw)
                else
                    Float64.(h_deps_raw)
                end

                p_lon = issorted(h_lons_raw) ? (1:length(h_lons_raw)) : sortperm(h_lons_raw)
                p_lat = issorted(h_lats_raw) ? (1:length(h_lats_raw)) : sortperm(h_lats_raw)
                p_z = issorted(z_coords) ? (1:length(z_coords)) : sortperm(z_coords)

                h_lons = Float64.(h_lons_raw[p_lon])
                h_lats = Float64.(h_lats_raw[p_lat])
                h_z = Float64.(z_coords[p_z])

                t_var_name = haskey(hydro_ds.variables, "thetao") ? "thetao" :
                             (haskey(hydro_ds.variables, "t_an") ? "t_an" : "temperature")
                t_data_raw = hydro_ds.variables[t_var_name].data
                has_time = ndims(t_data_raw) == 4
                nx_h, ny_h = length(h_lons), length(h_lats)

                for m in 1:12
                    raw_slice = has_time ? t_data_raw[:, :, :, m] : t_data_raw
                    if size(raw_slice, 1) == length(h_lats_raw) && size(raw_slice, 2) == length(h_lons_raw)
                        raw_slice = permutedims(raw_slice, (2, 1, 3))
                    end
                    slice_sorted = Float64.(raw_slice[p_lon, p_lat, p_z])
                    b_2d = fill(NaN, nx_h, ny_h)
                    s_2d = fill(NaN, nx_h, ny_h)
                    for j in 1:ny_h, i in 1:nx_h
                        col = slice_sorted[i, j, :]
                        valid_k = findall(!isnan, col)
                        if !isempty(valid_k)
                            b_2d[i, j] = col[first(valid_k)]
                            s_2d[i, j] = col[last(valid_k)]
                        end
                    end
                    fill_land_nearest!(b_2d)
                    fill_land_nearest!(s_2d)
                    itp_b = LinearInterpolation((h_lons, h_lats), b_2d,
                                                extrapolation_bc = Interpolations.Flat())
                    itp_s = LinearInterpolation((h_lons, h_lats), s_2d,
                                                extrapolation_bc = Interpolations.Flat())
                    b_mat = zeros(Float64, nx, ny)
                    s_mat = zeros(Float64, nx, ny)
                    for j in 1:ny, i in 1:nx
                        b_mat[i, j] = itp_b(lons[i], lats[j])
                        s_mat[i, j] = itp_s(lons[i], lats[j])
                    end
                    monthly_bottom[m] = b_mat
                    monthly_surface[m] = s_mat
                end
                has_hydro_data = true
            end
        catch err
            verbose && @warn "Hydrography load failed; falling back to the modelled climatology." exception = err
            has_hydro_data = false
        end
    end

    if !has_hydro_data
        for m in 1:12
            month_offset = sin(2.0 * π * (m - 3.0) / 12.0)
            b_mat = zeros(Float64, nx, ny)
            s_mat = zeros(Float64, nx, ny)
            for j in 1:ny, i in 1:nx
                b_val = DashboardShared.aoi_bottom_temperature(depth_field[i, j], lats[j]) + month_offset * 1.5
                b_mat[i, j] = b_val
                s_mat[i, j] = max(0.0, b_val + 4.0 + month_offset * 3.0)
            end
            monthly_bottom[m] = b_mat
            monthly_surface[m] = s_mat
        end
    end

    # Baseline/initial temperature field
    target_m = env_params.temperature_month == 0 ? 1 : env_params.temperature_month
    temp_field = copy(monthly_bottom[target_m])
    surface_temp_field = copy(monthly_surface[target_m])
    hsi_field = zeros(Float64, nx, ny)
    for j in 1:ny, i in 1:nx
        hsi_field[i, j] = calculate_habitat_suitability(
            temp_field[i, j], depth_field[i, j];
            temp_pref_min = env_params.temp_pref_min,
            temp_half = env_params.temp_pref_opt,
            temp_zero_threshold = env_params.temp_pref_max,
            depth_opt = env_params.depth_opt,
            depth_sigma = env_params.depth_sigma
        )
    end

    return (
        depth = depth_field,
        temperature = temp_field,
        surface_temperature = surface_temp_field,
        hsi = hsi_field,
        monthly_bottom = monthly_bottom,
        monthly_surface = monthly_surface
    )
end

"""
    initialize_model(; grid=(50, 50), ...)

Construct and populate an `Agents.StandardABM` representing the organism ecosystem.

# Arguments
- `n_agents::Union{Int, Nothing}`: Optional override for total seeded benthic agents (default: `nothing`, using cohort vectors).
- `grid::Tuple{Int, Int}`: Grid spatial dimensions `(nx, ny)` (default: `(50, 50)`).
- `temp_map::Union{Nothing, Matrix{Float64}}`: Optional initial temperature field.
- `food_map::Union{Nothing, Matrix{Float64}}`: Optional initial food density field.
- `dt::Float64`: Time step in days (default: 1.0).
- `params::IBMParameters`: Parameters and process toggles.
- `behavior::Union{Nothing, SpeciesBehavior}`: Optional custom species behavior. If nothing, created from params.species.
- `seed::Union{Nothing, Int}`: Optional RNG seed. A fixed seed makes a run
  repeatable only up to the activation order; see `scheduler`.
- `scheduler`: Agent activation order. Defaults to
  `Agents.Schedulers.Randomly()`, which draws its order from the model's RNG, so
  a fixed seed fixes the activation order by construction while still using every
  thread. The Agents.jl default, `Schedulers.fastest`, takes the agent
  container's own id order, which is not derived from the RNG and is not
  guaranteed stable. That matters here because organisms interact: mortality,
  mate search and cannibalism all read neighbours, so the activation order is
  part of the state transition.

# Returns
Configured and populated `StandardABM` instance ready for simulation.
"""
function initialize_model(;
    n_agents::Union{Int, Nothing} = nothing,
    grid::Tuple{Int, Int} = (50, 50),
    temp_map::Union{Nothing, Matrix{Float64}} = nothing,
    food_map::Union{Nothing, Matrix{Float64}} = nothing,
    habitat_map::Union{Nothing, Matrix{Float64}} = nothing,
    dt::Float64 = 1.0,
    params::IBMParameters = IBMParameters(),
    behavior::Union{Nothing, SpeciesBehavior} = nothing,
    seed::Union{Nothing, Int} = nothing,
    scheduler = Agents.Schedulers.Randomly(),
    kwargs...
)
    # Create species behavior from params if not provided
    if behavior === nothing
        behavior = SpeciesBehaviorImpl(params.species)
    end
    
    space = GridSpace(grid; periodic = false)

    rng = if seed === nothing
        Random.default_rng()
    else
        Random.Xoshiro(seed)
    end

    # Record the seed that was actually used so that saved configurations and run
    # reports reproduce the run.
    if seed !== nothing && params.simulation.seed != seed
        params = reconstruct_params(params; seed = seed)
    end

    # Propagate the time step into the parameter struct so that hazards and
    # ageing agree. Otherwise model.dt and params.simulation.dt diverge on
    # this code path and every biological rate is scaled by the wrong dt.
    if params.simulation.dt != dt
        params = reconstruct_params(params; dt = dt)
    end

    initial_depth = if haskey(kwargs, :depth_map) && kwargs[:depth_map] !== nothing
        copy(kwargs[:depth_map])
    else
        nothing
    end

    initial_temp = if temp_map !== nothing
        copy(temp_map)
    else
        nothing
    end

    initial_habitat = if habitat_map !== nothing
        copy(habitat_map)
    else
        nothing
    end

    if params.environment.use_geodata
        geo_env = build_geodata_environmental_fields(
            params.environment,
            grid;
            depth_map = initial_depth
        )
        if initial_depth === nothing
            initial_depth = geo_env.depth
        end
        if initial_temp === nothing
            initial_temp = geo_env.temperature
        end
        if initial_habitat === nothing
            initial_habitat = clamp.(
                geo_env.hsi .* params.environment.habitat_multiplier .+
                params.environment.habitat_offset,
                0.0, 1.0
            )
        end
    end

    if initial_depth === nothing
        initial_depth = fill(150.0, grid)
    end
    if initial_temp === nothing
        initial_temp = fill(params.environment.temp_offset, grid)
    end
    if initial_habitat === nothing
        initial_habitat = build_habitat_quality_field(params.environment, grid, rng)
    end

    initial_food = if food_map === nothing
        fill((params.environment.food_max * params.environment.food_availability) / 2.0, grid)
    else
        copy(food_map)
    end

    initial_surface_temp = if params.environment.use_geodata && @isdefined(geo_env)
        geo_env.surface_temperature
    else
        copy(initial_temp)
    end

    mean_bottom = if params.environment.use_geodata && @isdefined(geo_env) &&
                     geo_env.monthly_bottom !== nothing
        mean(geo_env.monthly_bottom)
    else
        nothing
    end
    mean_surface = if params.environment.use_geodata && @isdefined(geo_env) &&
                      geo_env.monthly_surface !== nothing
        mean(geo_env.monthly_surface)
    else
        nothing
    end
    mean_hsi = if params.environment.use_geodata && @isdefined(geo_env) &&
                  geo_env.hsi !== nothing
        mean(geo_env.hsi)
    else
        nothing
    end

    properties = ModelProperties(
    current_time = 0.0,
    temperature_field = initial_temp,
    surface_temperature_field = initial_surface_temp,
    depth_field = initial_depth,
    baseline_temperature_field = copy(initial_temp),
    baseline_surface_temperature_field = copy(initial_surface_temp),
    food_availability_field = initial_food,
    habitat_quality_field = initial_habitat,
    monthly_bottom = (params.environment.use_geodata && @isdefined(geo_env)) ?
        geo_env.monthly_bottom : nothing,
    monthly_surface = (params.environment.use_geodata && @isdefined(geo_env)) ?
        geo_env.monthly_surface : nothing,
    mean_bottom = mean_bottom,
    mean_surface = mean_surface,
    mean_hsi = mean_hsi,
    dt = dt,
    params = params,
    species_behavior = behavior,
    day_of_year = 0.0,
    step_callback = get(kwargs, :step_callback, nothing)
)

    model = StandardABM(
        Organism,
        space;
        agent_step! = agent_step!,
        model_step! = model_step!,
        properties = properties,
        rng = rng,
        scheduler = scheduler,
        agents_first = false
    )
    properties[:scheduler] = scheduler
    # `Schedulers.fastest` returns the agent container's own id order, which for a
    # `Dict` container is whatever the hash table happens to hold and is not
    # derived from the RNG. `Randomly` draws its order from the model's RNG, so a
    # fixed seed fixes the activation order by construction. That matters here
    # because organisms interact: mortality, mate search and cannibalism all read
    # neighbours, so the activation order is part of the model's state transition.
    properties[:seeded_activation_order] =
        scheduler !== Agents.Schedulers.fastest
    # Seeded so the accessor below never has to fall back to recomputing on the
    # first step. `model_step!` refreshes it once per step.
    properties[:density_feedback] = benthic_density_feedback(model)

    # Spatial fishing partition: a fraction `no_take_proportion` of the grid's
    # x-axis (leftmost cells) is a no-take zone; fishing occurs only to the right
    # of the partition line. Stored as the first fished cell index (1-based), so
    # cells i <= no_take_line are protected, cells i > no_take_line are fished.
    grid_nx = grid[1]
    no_take_prop = Float64(params.fishery.no_take_proportion)
    if no_take_prop < 0.0 || no_take_prop > 1.0
        throw(ArgumentError(
            "no_take_proportion must be within [0, 1], received: $(no_take_prop)"
        ))
    end
    properties[:no_take_line] = floor(Int, grid_nx * no_take_prop)
    properties[:exclusion_boxes] = ExclusionBox[]

    # Valid marine habitat cells for benthic organisms (strictly non-land: depth >= 20.0 and hsi > 0)
    depth_min_bound = 20.0
    marine_cells = Tuple{Int, Int}[]
    marine_weights = Float64[]
    for j in 1:grid[2], i in 1:grid[1]
        z = initial_depth[i, j]
        h = initial_habitat[i, j]
        if z >= depth_min_bound && h > 0.0
            push!(marine_cells, (i, j))
            push!(marine_weights, h)
        end
    end
    if isempty(marine_cells)
        for j in 1:grid[2], i in 1:grid[1]
            if initial_depth[i, j] >= depth_min_bound
                push!(marine_cells, (i, j))
                push!(marine_weights, 1.0)
            end
        end
    end
    if isempty(marine_cells)
        marine_cells = [(i, j) for i in 1:grid[1], j in 1:grid[2]]
        marine_weights = fill(1.0, length(marine_cells))
    end
    sample_marine_pos() = sample_weighted(marine_cells, marine_weights, rng)

    # --- Initialize Aggregate Populations (stage 0 through juvenile_max_stage - 1) ---
    pop = AggregatePopulations()
    sim_params = params.simulation
    org_params = params.organism
    juvenile_max = org_params.juvenile_max_stage
    if juvenile_max > FIRST_COHORT_STAGE
        cohort_abundance = sim_params.initial_aggregate_cohort
        for stg in FIRST_COHORT_STAGE:(juvenile_max - 1)
            abundance = stg + 1 <= length(cohort_abundance) ? cohort_abundance[stg+1] : 0.0
            abundance > 0.0 || continue
            sz = (stg < Int(params.species.benthic_anchor_stage)) ?
                 stage_size_lower_bound(behavior, Float64(stg), :male) :
                 get_stage_size(behavior, stg, :male; type = :random, rng = rng, params = params)
            wt = calculate_mass(behavior, sz, :male; mat = 0, stochastic = true, rng = rng)
            grp = AggregateGroup(
                id = pop.next_group_id,
                stage = stg,
                abundance = abundance,
                size = sz,
                mass = wt,
                age_days = stg * sim_params.initial_cohort_days_per_stage,
                degree_days = 0.0,
                last_growth_time = 0.0,
                pos = sample_marine_pos()
            )
            pop.next_group_id += 1
            push!(pop.groups, grp)
        end
    end
    properties[:aggregate_populations] = pop

    # --- Populate Initial Spatial Agents (Individuated: benthic stages onwards) ---
    #
    # Two properties the previous seeding did not have.
    #
    # It drew stages from `6:9` only, so stages 10 upwards were never seeded. Since
    # it also set `mat = (stg >= 10)`, that meant *no individual was ever mature at
    # initialization*, and so no legal male either — the run began with an empty
    # spawning and fishable stock and could not produce a brood for a full year.
    # That is visible in a GUI run as `mean_weight_legal_kg == 0` for the first two
    # annual snapshots.
    #
    # It now covers the whole benthic range for each sex, guarantees at least one
    # individual in every (sex, stage) cell so no stage is empty, and sets maturity
    # from the maturity ogive at the individual's own size and trait quantile — the
    # same test `perform_development!` applies during a run — rather than from a
    # stage threshold.
    benthic_cnt = 0
    mat_m = 0
    mat_f = 0
    leg_m = 0

    # First individuated stage. Recruits are individuated *into* `juvenile_max_stage`
    # by the aggregate-to-agent transition, so the benthic range starts there, not
    # one stage above it — otherwise the seeded population can never contain a
    # stage-6 recruit, which is the main inflow into the benthic stock.
    first_benthic = max(juvenile_max, 1)
    max_stage_of(sex) = (sex === female) ? params.organism.max_stage_female :
                        params.organism.max_stage_male

    # Stage-abundance distribution, read from `initial_female_cohort` and
    # `initial_male_cohort`, element `i` being stage `i - 1`.
    #
    # This replaces a geometric stage decay that existed only to spread a *total*
    # over the stage range. The total is gone too: the vectors state the numbers,
    # so there is no separate count to keep consistent with them.
    function abundance_at(vec, stg::Int)
        return (stg + 1 <= length(vec)) ? vec[stg+1] : 0.0
    end

    # What the configuration asks for, and what the caller overrides it with.
    # `n_agents` is the benthic-stage mass of the two sex vectors unless given.
    # The denominator counts only the stages that actually receive individuated
    # agents (`first_benthic` and above, per sex). The pelagic cohort entries
    # state where larvae are, not adults to seed; including them would inflate
    # the denominator and shrink the seeded population below whatever `n_agents`
    # promised.
    seed_sum = 0.0
    for sex in (female, male)
        vec = (sex === female) ? sim_params.initial_female_cohort :
              sim_params.initial_male_cohort
        seed_sum += sum(abundance_at(vec, stg) for stg in first_benthic:max_stage_of(sex))
    end

    function seed_one(stg::Int, sex, position)
        sz = get_stage_size(behavior, stg, sex; type = :random, rng = rng, params = params)
        age_days = (stg - sim_params.initial_age_first_stage) *
                   sim_params.initial_age_days_per_stage +
                   rand(rng) * sim_params.initial_age_jitter_days
        energy_reserve = params.organism.initial_energy
        last_molt_time = -age_days
        degree_days = rand(
            rng,
            Uniform(
                sim_params.initial_degree_days_min,
                sim_params.initial_degree_days_max
            )
        )
        max_stage = max_stage_of(sex)

        new_org = add_agent!(
            position, model, stg, sex, age_days, sz, 0.0, energy_reserve,
            last_molt_time, degree_days, false, 0, 0.0, 0, false;
            behavior = behavior
        )
        sample_individual_traits!(new_org, model, rng)

        # Maturity, by the same test a run applies. An individual at its sex's
        # terminal stage is mature by definition, exactly as the stage ceiling in
        # `perform_development!` forces.
        sex_code = (sex === female) ? 1 : 0
        prob_mat = maturity(
            behavior, sex_code, log(new_org.size);
            temp = params.environment.temp_offset,
            maturity_quantile = new_org.trait_maturity_quantile
        )
        new_org.is_mature = (stg >= max_stage) || (rand(rng) < prob_mat)
        new_org.is_mating_ready = new_org.is_mature
        new_org.mass = calculate_mass(
            behavior, new_org.size, sex;
            mat = (new_org.is_mature ? 1 : 0), stochastic = true, rng = rng
        )
        return new_org
    end

    # Seed individuals from the two sex vectors.
    #
    # `n_agents` is the benthic-stage mass of the vectors when the caller does
    # not state it, and an override when they do. Two cases, because they are
    # different requests:
    #
    #  * The vectors state a distribution. That is the point of them, so their
    #    *shape* is honoured; an override only rescales it across the benthic
    #    stages, so the caller can ask for a different total without restating
    #    the shape.
    #  * The vectors are empty and `n_agents` is given. There is no distribution
    #    to honour, so the count is spread evenly across the stage range of each
    #    sex. Uniform rather than juvenile-skewed: a skew is a shape choice and
    #    shapes now live in the vectors, so inventing one here would reintroduce
    #    exactly the hidden constant the vectors were added to remove.
    seed_target = something(n_agents, seed_sum)
    if seed_target > 0
        # The (stage, sex) cells, so the two cases below share one enumeration.
        cells = [(stg, sex) for sex in (female, male)
                 for stg in first_benthic:max_stage_of(sex)]
        if seed_sum > 0
            # The vectors state a distribution; honour the shape and let `n_agents`
            # only rescale it.
            for (k, (stg, sex)) in enumerate(cells)
                vec = (sex === female) ? sim_params.initial_female_cohort :
                      sim_params.initial_male_cohort
                n_here = round(Int, abundance_at(vec, stg) * (seed_target / seed_sum))
                for _ in 1:n_here
                    seed_one(stg, sex, sample_marine_pos())
                end
            end
        else
            # No distribution stated: cycle the total evenly over the cells.
            for k in 1:seed_target
                isempty(cells) && break
                stg, sex = cells[mod1(k, length(cells))]
                seed_one(stg, sex, sample_marine_pos())
            end
        end
    end

    # Cache initial demographic aggregates.
    # Maturity and legal size are counted independently: `is_legal_male` is a
    # size-based regulation test, so a large male that never matured is still
    # legal. Gating the legal count on maturity would make `n_legal_males`
    # disagree with the `count_is_legal_male` column and the GUI's legal series.
    for a in allagents(model)
        benthic_cnt += 1
        if is_mature_male(a)
            mat_m += 1
        elseif is_mature_female(a)
            mat_f += 1
        end
        if is_legal_male(a, params.fishery.legal_size_male,
                         params.organism.adult_size_threshold)
            leg_m += 1
        end
    end

    properties[:n_benthic_organisms] = benthic_cnt
    properties[:n_mature_males] = mat_m
    properties[:n_mature_females] = mat_f

    # The density feedback multiplies every mortality hazard by
    # `1 + (N / K)^exponent`, so a stock that starts above K is not a slow
    # calibration problem: at K = 300 against the default seed of 4800 the
    # multiplier is 257 and every hazard is a certainty on day one. That looks
    # like an extinction the model never modelled, so it is reported here rather
    # than discovered in the results.
    k_cap = benthic_carrying_capacity(model)
    seeded_stock = empirical_measured_abundance(model)
    if k_cap > 0.0 && seeded_stock > k_cap
        multiplier = 1.0 +
                     (seeded_stock / k_cap)^params.environment.benthic_carrying_capacity_exponent
        @warn "seeded benthic stock (instars >= 8) already exceeds the carrying capacity" stock =
            round(seeded_stock; digits = 1) capacity = k_cap ratio = round(
            seeded_stock / k_cap;
            digits = 2,
        ) mortality_multiplier = round(multiplier; digits = 1) aggregate_cohorts =
            round(sum(sim_params.initial_aggregate_cohort); digits = 1) seeded_individuals =
            benthic_cnt
    end
    properties[:n_legal_males] = leg_m

    return model
end

"""
    sample_individual_traits!(org::Organism, model, rng)

Sample intrinsic empirical life-history traits for an individual `Organism`.

Each trait is an individual's position on its own distribution — a quantile, not a
value — and the four quantiles share one range, `OrganismParams.trait_quantile_min`
and `trait_quantile_max`. They were four separate `Uniform(0.01, 0.99)` draws, so
the range was written down four times and changing it meant finding all four.
"""
function sample_individual_traits!(org::Organism, model, rng)
    op = model.params.organism
    q = Uniform(op.trait_quantile_min, op.trait_quantile_max)
    org.trait_growth_quantile = rand(rng, q)
    org.trait_maturity_quantile = rand(rng, q)
    org.trait_fecundity_quantile = rand(rng, q)
    org.trait_mortality_quantile = rand(rng, q)
    return nothing
end

function sample_weighted(items, weights, rng)
    isempty(items) && return nothing
    tot = sum(weights)
    if tot <= 0.0
        return items[rand(rng, 1:length(items))]
    end
    r = rand(rng) * tot
    cum = 0.0
    for i in eachindex(items)
        cum += weights[i]
        if r <= cum
            return items[i]
        end
    end
    return items[end]
end


# Stepping, crowding, dispersal, and runtime execution
include("simulation_step.jl")

# ==============================================================================
#  assimilation.jl -- the environmental inputs stored with TethysBio
# ==============================================================================
#
#  An IBM needs a world to run in: a sea floor, a bottom temperature, and a seasonal cycle of
#  both. Those come from published products -- ETOPO 2022 bathymetry and a climatological
#  hydrography (WOA23 or GLORYS12V1) -- and they are the only external inputs this package has.
#
#  Until now they were fetched *inside* `build_geodata_environmental_fields`, once per
#  simulation, into a run-local cache directory. That made two things awkward: the 728 MB-class
#  products were re-fetched for every run that configured a different cache directory, and the
#  only record of what a run used was a path inside that run's output.
#
#  The separation this file makes:
#
#      a published product   ETOPO 2022, WOA23 over HTTP
#      TethysBio/data/       the package-local assimilated store
#      a run                 reads the local store and writes local results
#
#  Assimilation is idempotent, and it knows when to stop: a store artefact at least as new as
#  the fetch that produced it is skipped. `force = true` re-fetches.
#
#  The layout is one directory per input rather than one archive per run:
#
#      data/environmental/
#        bathymetry.zarr        the sea floor, from ETOPO 2022 through ERDDAP
#        hydrography/           the 12-month climatological temperature and salinity
#        manifest.toml          what was assimilated, from which product, when
#
#  Nothing is stored that is not read back: `read_assimilated_environment` is the reader, and
#  the same functions `build_geodata_environmental_fields` calls.
# ==============================================================================

"""
    TethysBio_store_root() -> String

Where TethysBio's data lives. Environmental inputs, caches, and results are kept under the
package's own `data` directory.
"""
function TethysBio_store_root()::String
    return tethysbio_data_path()
end

"""
    environmental_store_dir(env_params) -> String

The directory a run reads its environment from. Paths are resolved against the package root and
rejected if they escape it.
"""
function environmental_store_dir(env_params::EnvironmentParams)
    d = something(env_params.geodata_store_dir, "")
    isempty(strip(d)) && (d = env_params.geodata_input_dir)
    isempty(strip(d)) && (d = joinpath("data", "environmental"))
    return tethysbio_project_path(d)
end

"""
    environmental_input_status(env_params) -> NamedTuple

What this configuration will read, where each input's assimilated copy lives, and whether it
is already there. Read-only: nothing is fetched and nothing is written, so a caller can ask
before spending the time.

Present-ness is measured with `isdir` or `isfile`, because an environmental store may be a
directory or a file: a fetch that wrote a store leaves one, and a caller that tested
`isfile` would report directory stores as missing.
"""
function environmental_input_status(env_params::EnvironmentParams)
    store = abspath(environmental_store_dir(env_params))
    lon_r = (Float64(env_params.domain_lon[1]), Float64(env_params.domain_lon[2]))
    lat_r = (Float64(env_params.domain_lat[1]), Float64(env_params.domain_lat[2]))
    bathy = local_bathymetry_path(store)
    bathy_present = bathy !== nothing
    inputs = @NamedTuple{role::Symbol, product::String, where::String, present::Bool,
                         note::String}[
        (role = :bathymetry,
         product = env_params.bathymetry_source,
         where = something(bathy, joinpath(store, "bathymetry.zarr")),
         present = bathy_present,
         note = "sea floor, depth as max(0, -elevation)"),
        (role = :hydrography,
         product = env_params.temperature_source,
         where = something(local_hydrography_path(env_params, store), store),
         present = _hydrography_present(store, env_params),
         note = "bottom and pelagic temperature, 12-month climatology"),
    ]
    return (
        store_dir = store,
        domain = (lon = lon_r, lat = lat_r, time = env_params.time_range),
        inputs = inputs,
        present = [i.role for i in inputs if i.present],
        absent = [i.role for i in inputs if !i.present],
    )
end

"""
    _hydrography_present(store, env_params) -> Bool

Whether the store holds the monthly hydrography this run needs. A single explicitly named month
is enough for a run that uses one; a run with `temperature_month = 0` uses all twelve, so all
twelve must be there.
"""
function _env_with_month(env::EnvironmentParams, month::Int)
    return EnvironmentParams(;
        (f => (f === :temperature_month ? month : getfield(env, f))
         for f in fieldnames(EnvironmentParams))...
    )
end

function _hydrography_present(store::AbstractString, env_params::EnvironmentParams)
    if env_params.temperature_month == 0
        return all(
            m -> local_hydrography_path(_env_with_month(env_params, m), store) !== nothing,
            1:12
        )
    end
    return local_hydrography_path(env_params, store) !== nothing
end



"""
    assimilate_environmental_inputs(env_params; verbose = true, force = false) -> NamedTuple

Fetch the configured environmental products into TethysBio's package-local data directory.

Returns `(store_dir, written, skipped, manifest)`.
"""
function assimilate_environmental_inputs(env_params::EnvironmentParams;
                                        verbose::Bool = true,
                                        force::Bool = false)
    store = abspath(environmental_store_dir(env_params))
    mkpath(store)
    lon_bounds = env_params.domain_lon
    lat_bounds = env_params.domain_lat
    lon_range = (Float64(lon_bounds[1]), Float64(lon_bounds[2]))
    lat_range = (Float64(lat_bounds[1]), Float64(lat_bounds[2]))
    temp_src = Symbol(env_params.temperature_source)

    written = String[]
    skipped = String[]
    before = environmental_input_status(env_params)
    if !force && isempty(before.absent)
        verbose && println("  [assimilate] the store at $(store) is up to date")
    end

    # -- bathymetry ------------------------------------------------------------
    bathy_target = local_bathymetry_path(store)
    if force || bathy_target === nothing
        bathy_target = fetch_local_bathymetry!(
            env_params, store; force = force, verbose = verbose
        )
        push!(written, "bathymetry")
    else
        push!(skipped, "bathymetry")
        verbose && println("  [assimilate] bathymetry: already in the store, skipped")
    end

    # -- hydrography -----------------------------------------------------------
    hydro_present = _hydrography_present(store, env_params)
    hydro_target = local_hydrography_path(env_params, store)
    if force || !hydro_present
        hydro_target = fetch_local_hydrography!(
            env_params, store; force = force, verbose = verbose
        )
        if hydro_target === nothing
            @warn "hydrography could not be assimilated; the store will report it as absent" store = store
        else
            push!(written, "hydrography")
        end
    else
        push!(skipped, "hydrography")
        verbose && println("  [assimilate] hydrography: already in the store, skipped")
    end

    months_recorded = env_params.temperature_month == 0 ?
        collect(1:12) : [env_params.temperature_month]

    manifest = Dict{String, Any}(
        "assimilated_utc" => string(now(Dates.UTC)),
        "store_root" => store,
        "domain" => Dict("lon" => [lon_range[1], lon_range[2]],
                         "lat" => [lat_range[1], lat_range[2]]),
        "inputs" => [
            Dict("role" => "bathymetry", "product" => env_params.bathymetry_source,
                 "where" => bathy_target),
            Dict("role" => "hydrography", "product" => string(temp_src),
                 "where" => something(hydro_target, store), "months" => months_recorded,
                 "domain" => Dict("lon" => [lon_range[1], lon_range[2]],
                                  "lat" => [lat_range[1], lat_range[2]])),

        ],
    )
    open(joinpath(store, "manifest.toml"), "w") do io
        TOML.print(io, manifest)
    end
    verbose && println("  [assimilate] manifest.toml written -> $(store)")
    return (store_dir = store, written = written, skipped = skipped,
            manifest = joinpath(store, "manifest.toml"))
end

"""
    read_assimilated_environment(env_params; grid = (100, 100))

The assimilated store, read back the same way a simulation reads it.

Returns the NamedTuple of `build_geodata_environmental_fields`:
`(depth, temperature, surface_temperature, hsi, monthly_bottom, monthly_surface)`.
`depth` is the bathymetry field on `grid`, `temperature` the bottom and
`surface_temperature` the pelagic field for the configured month,
`monthly_bottom`/`monthly_surface` the twelve-month series, and `hsi` the habitat
suitability derived from them. Calling this after
`assimilate_environmental_inputs` is the reader side of the same contract: one
directory, and no knowledge of where any product was published.
"""
function read_assimilated_environment(
    env_params::EnvironmentParams;
    grid::Tuple{Int, Int} = (100, 100)
)
    # `build_geodata_environmental_fields` already falls back to the providers
    # (`load_dataset`) when an assimilated artefact is absent, so a missing store is not
    # fatal: it is fetched on demand.
    return build_geodata_environmental_fields(env_params, grid)
end

# -----------------------------------------------------------------------------
#  Movement parameterization assimilation from TethysPath store
# -----------------------------------------------------------------------------

"""
    movement_store_dir(; store_dir = nothing) -> String

Resolve the `TethysPath` lakehouse store directory using Tethys lakehouse conventions
(`TETHYS_LAKEHOUSE`, `MOVEMENT_STORE_ROOT`, `GEODATA_LAKEHOUSE`, or `Tethys.lakehouse_dir("TethysPath")`).
"""
function movement_store_dir(; store_dir::Union{Nothing, AbstractString} = nothing)::String
    if !isnothing(store_dir) && !isempty(strip(store_dir))
        return abspath(store_dir)
    end
    override = get(ENV, "TETHYS_LAKEHOUSE",
                   get(ENV, "MOVEMENT_STORE_ROOT", get(ENV, "GEODATA_LAKEHOUSE", "")))
    if !isempty(override)
        return isdir(joinpath(override, "TethysPath")) ?
               abspath(joinpath(override, "TethysPath")) : abspath(override)
    end
    return Tethys.lakehouse_dir("TethysPath")
end

"""
    read_assimilated_movement_stats(;
        store_dir = movement_store_dir(),
        filename = "movement_stats.toml"
    ) -> Union{Dict{String, Any}, Nothing}

Read the movement statistics artifact written by `TethysPath.write_tethysbio_movement_stats`
if it is present in the `TethysPath` store, or return `nothing` when unavailable.
"""
function read_assimilated_movement_stats(;
    store_dir::AbstractString = movement_store_dir(),
    filename::AbstractString = "movement_stats.toml"
)::Union{Dict{String, Any}, Nothing}
    stats_path = joinpath(store_dir, filename)
    isfile(stats_path) || return nothing
    return TOML.parsefile(stats_path)
end

"""
    assimilate_movement_parameters(
        params::IBMParameters;
        store_dir = movement_store_dir(),
        filename = "movement_stats.toml",
        verbose::Bool = true
    ) -> IBMParameters

Assimilate movement parameterization from a `TethysPath` lakehouse store into
`IBMParameters` (`EnvironmentParams.max_move_m_per_year`,
`EnvironmentParams.movement_softmax_temperature`, and `ProcessToggles.use_directed_movement`),
if the store artifact is available.

When the store or `movement_stats.toml` is absent, `params` is returned unchanged.
"""
function assimilate_movement_parameters(
    params::IBMParameters;
    store_dir::AbstractString = movement_store_dir(),
    filename::AbstractString = "movement_stats.toml",
    verbose::Bool = true
)::IBMParameters
    payload = read_assimilated_movement_stats(; store_dir = store_dir, filename = filename)
    if isnothing(payload)
        verbose && @info "No TethysPath movement store found at $(joinpath(store_dir, filename)); using configured movement defaults."
        return params
    end

    tb = get(payload, "tethysbio_parameters", nothing)
    tb isa AbstractDict || throw(ArgumentError(
        "Malformed movement_stats.toml at $(joinpath(store_dir, filename)): missing [tethysbio_parameters] section."
    ))

    env_overrides = Dict{Symbol, Any}()
    if haskey(tb, "max_move_m_per_year")
        v = Float64(tb["max_move_m_per_year"])
        (isfinite(v) && v >= 0.0) || throw(DomainError(
            v, "Assimilated max_move_m_per_year must be finite and non-negative"
        ))
        env_overrides[:max_move_m_per_year] = v
    end
    if haskey(tb, "movement_softmax_temperature")
        tau = Float64(tb["movement_softmax_temperature"])
        (isfinite(tau) && tau > 0.0) || throw(DomainError(
            tau, "Assimilated movement_softmax_temperature must be finite and positive"
        ))
        env_overrides[:movement_softmax_temperature] = tau
    end

    toggle_overrides = Dict{Symbol, Any}()
    if haskey(tb, "use_directed_movement")
        toggle_overrides[:use_directed_movement] = Bool(tb["use_directed_movement"])
    end

    new_env = isempty(env_overrides) ? params.environment :
        EnvironmentParams(;
            (f => get(env_overrides, f, getfield(params.environment, f))
             for f in fieldnames(EnvironmentParams))...
        )
    new_toggles = isempty(toggle_overrides) ? params.toggles :
        ProcessToggles(;
            (f => get(toggle_overrides, f, getfield(params.toggles, f))
             for f in fieldnames(ProcessToggles))...
        )

    verbose && @info "Assimilated TethysPath movement parameters from $(joinpath(store_dir, filename))" max_move_m_per_year=new_env.max_move_m_per_year movement_softmax_temperature=new_env.movement_softmax_temperature use_directed_movement=new_toggles.use_directed_movement

    return IBMParameters(;
        (f => (f === :environment ? new_env :
               (f === :toggles ? new_toggles : getfield(params, f)))
         for f in fieldnames(IBMParameters))...
    )
end

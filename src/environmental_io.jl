"""
    src/environmental_io.jl

Environmental raster dataset ingestion, coordinate extraction, and continuous
bathymetric and thermal interpolation routines for TethysBio.

Provides package-local loading of bathymetric and hydrographic datasets stored in
Parquet, JLD2, or tabular formats within the `TethysBio/data` directory, with
analytical fallback interpolators for the Northwest Atlantic and Scotian Shelf.
"""

"""
    ZarrHydroDataset

Lightweight adapter exposing a Zarr hydrography store through the same interface
the simulation expects (`variables` dict with `.data`, plus `environmental_axis`).
"""
struct ZarrHydroDataset
    variables::Dict{String, Any}
    lon::Vector{Float64}
    lat::Vector{Float64}
    depth::Vector{Float64}
end

"""
    _zarr_array(store, names...)

First array in `store` matching any of `names`, by exact name or case-insensitive
alias; `nothing` when none matches.
"""
function _zarr_array(store, names...)
    arrays = store.arrays
    for n in names
        if haskey(arrays, n)
            return store[n]
        end
    end
    # Case-insensitive / alias fallback
    lowered = Dict(lowercase(k) => k for k in keys(arrays))
    for n in names
        lk = lowercase(n)
        if haskey(lowered, lk)
            return store[lowered[lk]]
        end
    end
    return nothing
end

function _load_zarr_dataset(clean_path::String)
    g = Zarr.zopen(clean_path, "r")

    lon_arr = _zarr_array(g, "lon", "longitude", "x", "LON", "LONGITUDE")
    lat_arr = _zarr_array(g, "lat", "latitude", "y", "LAT", "LATITUDE")
    if lon_arr === nothing || lat_arr === nothing
        throw(ArgumentError("Zarr store has no lon/lat arrays: $(clean_path)"))
    end
    lons = Float64.(collect(lon_arr[:]))
    lats = Float64.(collect(lat_arr[:]))

    # Hydrography store: has a 4D temperature variable
    temp_name = nothing
    for cand in ("thetao", "t_an", "temperature", "temp", "t")
        if haskey(g.arrays, cand)
            temp_name = cand
            break
        end
    end
    # Also detect any 4D array that is not a coordinate
    coord_names = Set(["lon", "lat", "latitude", "longitude", "depth", "depths",
                      "z", "time", "x", "y"])
    if temp_name === nothing
        for (k, v) in g.arrays
            if !(lowercase(k) in coord_names) && ndims(v) >= 3
                temp_name = k
                break
            end
        end
    end

    depth_arr = _zarr_array(g, "depth", "depths", "z", "DEPTH", "Z")

    if temp_name !== nothing && depth_arr !== nothing
        depth_vals = Float64.(collect(depth_arr[:]))
        t_data = collect(g[temp_name])
        vars = Dict{String, Any}(temp_name => (data = t_data,))
        return ZarrHydroDataset(vars, lons, lats, depth_vals)
    end

    # Bathymetry store: has a 2D elevation/z variable
    z_name = nothing
    for cand in ("z", "elevation", "depth", "bat", "bathymetry", "topo")
        if haskey(g.arrays, cand)
            z_name = cand
            break
        end
    end
    if z_name === nothing
        # Pick the first non-coordinate 2D array
        for (k, v) in g.arrays
            if !(lowercase(k) in coord_names) && ndims(v) == 2
                z_name = k
                break
            end
        end
    end
    if z_name === nothing
        throw(ArgumentError("Zarr store has no bathymetry array: $(clean_path)"))
    end
    z_arr = g[z_name]
    z_data = z_arr[:,:]
    dims = String.(get(z_arr.attrs, "_ARRAY_DIMENSIONS", String[]))
    pos_lon = findfirst(x -> lowercase(x) in ("lon", "longitude", "x"), dims)
    pos_lat = findfirst(x -> lowercase(x) in ("lat", "latitude", "y"), dims)
    pos_lon === nothing && (pos_lon = 1)
    pos_lat === nothing && (pos_lat = 2)

    rows_lon = Float64[]
    rows_lat = Float64[]
    rows_elev = Float64[]
    for I in CartesianIndices(z_data)
        i_lon = I[pos_lon]
        i_lat = I[pos_lat]
        push!(rows_lon, lons[i_lon])
        push!(rows_lat, lats[i_lat])
        push!(rows_elev, Float64(z_data[I]))
    end
    return DataFrame(longitude = rows_lon, latitude = rows_lat, elevation = rows_elev)
end

"""
    load_environmental_dataset(path::AbstractString; backend = nothing)

Load an environmental dataset from package-local storage.
Supports Parquet (`.parquet`), Zarr directory stores, and nested directories
holding either. Legacy `.jld2` files are rejected with an explicit error.

# Arguments
- `path::AbstractString`: Path to the local dataset.
- `backend`: Optional format specifier.

# Returns
NamedTuple or DataFrame containing coordinate axes and variable matrices.
"""
function load_environmental_dataset(path::AbstractString; backend = nothing)
    clean_path = String(path)
    if endswith(clean_path, ".parquet")
        df = open(clean_path, "r") do io
            ds = Parquet2.Dataset(io)
            out = DataFrame(ds; copycols = true)
            close(ds)
            return out
        end
        return df
    elseif endswith(clean_path, ".jld2")
        error("Legacy .jld2 environmental files are no longer supported ($(clean_path)); use .zarr, .arrow, or .parquet.")
    elseif isdir(clean_path)
        pq_candidate = joinpath(clean_path, "bathymetry.parquet")
        if isfile(pq_candidate)
            return load_environmental_dataset(pq_candidate)
        end
        # Zarr store
        if isfile(joinpath(clean_path, ".zgroup")) ||
           isfile(joinpath(clean_path, ".zattrs")) ||
           isfile(joinpath(clean_path, ".zarray"))
            return _load_zarr_dataset(clean_path)
        end
        # Heuristic: directory contains .zarray anywhere
        if any(f -> endswith(f, ".zarray"), readdir(clean_path))
            return _load_zarr_dataset(clean_path)
        end
        pq_sibling = joinpath(dirname(clean_path), "bathymetry.parquet")
        if isfile(pq_sibling)
            return load_environmental_dataset(pq_sibling)
        end
    end
    throw(ArgumentError("Unsupported or missing environmental dataset: $(clean_path)"))
end

"""
    environmental_axis(dataset, name::Symbol)

Extract a 1D coordinate axis vector from an environmental dataset.
"""
function environmental_axis(dataset::ZarrHydroDataset, name::Symbol)
    if name === :lon || name === :longitude
        return (dataset.lon, :lon)
    elseif name === :lat || name === :latitude
        return (dataset.lat, :lat)
    elseif name === :depth || name === :depths
        return (dataset.depth, :depth)
    end
    throw(ArgumentError("Coordinate axis $(name) not found in environmental dataset."))
end

function environmental_axis(dataset, name::Symbol)
    if dataset isa DataFrame
        s_name = String(name)
        if hasproperty(dataset, name)
            vals = sort(unique(dataset[!, name]))
            return (Float64.(vals), name)
        elseif name === :lon && hasproperty(dataset, :longitude)
            vals = sort(unique(dataset.longitude))
            return (Float64.(vals), :lon)
        elseif name === :lat && hasproperty(dataset, :latitude)
            vals = sort(unique(dataset.latitude))
            return (Float64.(vals), :lat)
        elseif name === :depth && hasproperty(dataset, :depth)
            vals = sort(unique(dataset.depth))
            return (Float64.(vals), :depth)
        end
    elseif dataset isa AbstractDict
        s_name = String(name)
        if haskey(dataset, name)
            return (Float64.(dataset[name]), name)
        elseif haskey(dataset, s_name)
            return (Float64.(dataset[s_name]), name)
        end
    end
    throw(ArgumentError("Coordinate axis $(name) not found in environmental dataset."))
end

"""
    scotian_shelf_regional_elevation(lon::Real, lat::Real) -> Float64

Continuous regional bathymetric elevation (m, negative in water, positive on land)
across the full Scotian Shelf, Gully submarine canyon, and Laurentian Channel domain
`[-66.5°W, -57.5°W] × [42.0°N, 48.5°N]`. Used to ensure complete basemap coverage
when local NetCDF/Zarr subsets cover only a sub-window of the regional shelf.
"""
function scotian_shelf_regional_elevation(lon::Real, lat::Real)
    x = Float64(lon)
    y = Float64(lat)
    # Nova Scotia mainland and Cape Breton coastline approximation
    coast_lat = 43.65 + 0.34 * (x + 66.0) + 0.12 * sin(1.3 * (x + 64.0))
    on_mainland = (x <= -61.0) && (y >= coast_lat) && (y <= coast_lat + 1.55)
    on_cape_breton = (-61.4 <= x <= -59.7) && (45.45 <= y <= 47.05) &&
                     (abs(y - (45.6 + 0.85 * (x + 61.3))) < 0.55)
    on_pei_nb = (x <= -62.0) && (y >= 45.85)
    if on_mainland || on_cape_breton || on_pei_nb
        return 25.0
    end

    # Base shelf depth (60 m to 240 m) with bank-and-basin topography
    dist_offshore = y - coast_lat
    shelf_base = 125.0 + 45.0 * sin(1.15 * x) * cos(1.35 * y) + 28.0 * cos(2.1 * x - 1.4 * y)
    # Laurentian Channel trough along the eastern boundary (-60.2°W to -57.5°W)
    laurentian_trough = 195.0 * exp(-((x - (-58.6 + 0.25 * (y - 45.0))) / 0.85)^2)
    # The Gully submarine canyon near (-59.0°W, 43.9°N)
    gully_canyon = 220.0 * exp(-((x + 59.0) / 0.35)^2 - ((y - 43.9) / 0.40)^2)
    # Outer continental slope south of 43.0°N
    slope_drop = y < 43.1 ? 380.0 * ((43.1 - y) / 1.1)^2 : 0.0
    dist_term = dist_offshore < -1.0 ? -1.0 : (dist_offshore > 1.0 ? 1.0 : dist_offshore)
    depth_m = max(18.0, shelf_base + laurentian_trough + gully_canyon + slope_drop - 12.0 * dist_term)
    return -depth_m
end

"""
    environmental_bathymetry_interpolator(dataset; varname = "elevation")

Construct a continuous 2D bilinear interpolator `(lon, lat) -> elevation`
from a loaded bathymetric dataset, falling back cleanly to the regional
Scotian Shelf elevation model outside local subset bounds.
"""
function environmental_bathymetry_interpolator(dataset; varname::AbstractString = "elevation")
    if dataset isa DataFrame
        col_elev = hasproperty(dataset, Symbol(varname)) ? Symbol(varname) :
                   (hasproperty(dataset, :z) ? :z : :elevation)
        lons = Float64.(sort(unique(dataset.longitude)))
        lats = Float64.(sort(unique(dataset.latitude)))
        nx = length(lons)
        ny = length(lats)

        elevation = zeros(Float64, nx, ny)
        lon_map = Dict(lon => i for (i, lon) in enumerate(lons))
        lat_map = Dict(lat => j for (j, lat) in enumerate(lats))

        d_lons = dataset.longitude
        d_lats = dataset.latitude
        d_elev = dataset[!, col_elev]
        @inbounds for k in 1:length(d_lons)
            i = get(lon_map, Float64(d_lons[k]), nothing)
            j = get(lat_map, Float64(d_lats[k]), nothing)
            if i !== nothing && j !== nothing
                elevation[i, j] = Float64(d_elev[k])
            end
        end

        itp = Interpolations.interpolate(
            (lons, lats),
            elevation,
            Interpolations.Gridded(Interpolations.Linear())
        )
        flat = Interpolations.extrapolate(itp, NaN)
        return (lon::Real, lat::Real) -> begin
            v = Float64(flat(Float64(lon), Float64(lat)))
            if isfinite(v)
                return v
            else
                return scotian_shelf_regional_elevation(lon, lat)
            end
        end
    end

    # Analytical fallback interpolator for the Scotian Shelf
    return (lon::Real, lat::Real) -> scotian_shelf_regional_elevation(lon, lat)
end

"""
    local_bathymetry_path(output_dir::AbstractString)

Locate bathymetry files internal to `output_dir` or `TethysBio/data`.
"""
function local_bathymetry_path(output_dir::AbstractString)
    candidates = (
        joinpath(output_dir, "bathymetry.parquet"),
        joinpath(output_dir, "bathymetry.zarr"),
        joinpath(output_dir, "bathymetry.arrow"),
        tethysbio_data_path("environmental", "bathymetry.parquet"),
        tethysbio_data_path("inputs", "bathymetry.parquet"),
        tethysbio_data_path("environmental", "bathymetry.zarr"),
        tethysbio_data_path("inputs", "bathymetry.zarr"),
    )
    index = findfirst(path -> isfile(path) || isdir(path), candidates)
    return index === nothing ? nothing : candidates[index]
end

"""
    local_hydrography_path(env_params::EnvironmentParams, output_dir::AbstractString)

Locate hydrography files internal to `output_dir` or `TethysBio/data`.
"""
function local_hydrography_path(env_params::EnvironmentParams, output_dir::AbstractString)
    source = Symbol(env_params.temperature_source)
    m_eff = env_params.temperature_month == 0 ? 1 : env_params.temperature_month
    month = lpad(string(m_eff), 2, '0')
    candidates = (
        joinpath(output_dir, "hydrography_$(source)_$(month).parquet"),
        joinpath(output_dir, "woa23_temperature_$(month)_0.25deg.zarr"),
        tethysbio_data_path("environmental", "woa23_temperature_$(month)_0.25deg.zarr"),
        tethysbio_data_path("inputs", "woa23_temperature_$(month)_0.25deg.zarr"),
    )
    index = findfirst(path -> isfile(path) || isdir(path), candidates)
    return index === nothing ? nothing : candidates[index]
end

"""
    fetch_local_bathymetry!(env_params, output_dir; force = false, verbose = true)

Ensure bathymetry data is present in the package-local data directory.

Acquisition goes through the TethysBathy repository, which answers from a
stored product when one covers the domain and otherwise fetches the preferred
Tethys source. The resolved field is sampled onto the package grid and written
as Parquet. When acquisition fails (for example offline with an empty
repository) the analytic Scotian Shelf approximation is used, with a warning:
it is a stand-in, not measured relief.
"""
function fetch_local_bathymetry!(
    env_params::EnvironmentParams,
    output_dir::AbstractString;
    force::Bool = false,
    verbose::Bool = true
)
    target = joinpath(output_dir, "bathymetry.parquet")
    local_path = local_bathymetry_path(output_dir)
    if !force && local_path !== nothing
        return local_path
    end

    mkpath(output_dir)
    lon_min, lon_max = Float64(env_params.domain_lon[1]), Float64(env_params.domain_lon[2])
    lat_min, lat_max = Float64(env_params.domain_lat[1]), Float64(env_params.domain_lat[2])

    nx = max(20, env_params.grid_nx)
    ny = max(20, env_params.grid_ny)
    lons = collect(range(lon_min, lon_max, length = nx))
    lats = collect(range(lat_min, lat_max, length = ny))

    elevation = try
        bathy = TethysBathy.resolve_bathymetry_field(
            region = (lon_min, lon_max, lat_min, lat_max),
            verbose = verbose
        )
        itp = Tethys.get_bathymetry_interpolator(bathy.dataset)
        [Float64(itp(ln, lt)) for ln in lons, lt in lats]
    catch err
        verbose && @warn "TethysBathy bathymetry resolution failed; using the " *
                         "analytic Scotian Shelf approximation." exception = err
        [-(90.0 + 28.0 * abs(lt - 45.0) + 10.0 * abs(ln + 60.0))
         for ln in lons, lt in lats]
    end

    rows_lon = Float64[]
    rows_lat = Float64[]
    rows_elev = Float64[]
    for j in 1:ny, i in 1:nx
        push!(rows_lon, lons[i])
        push!(rows_lat, lats[j])
        push!(rows_elev, elevation[i, j])
    end

    df = DataFrame(longitude = rows_lon, latitude = rows_lat, elevation = rows_elev)
    Parquet2.writefile(target, df; compression_codec = :zstd)
    if verbose
        println("  [TethysBio] Wrote local bathymetry Parquet -> $(target)")
    end
    return target
end

"""
    fetch_local_hydrography!(env_params, output_dir; force = false, verbose = true)

Ensure the hydrography products this configuration needs are present in the
package-local store, fetching them through `TethysClimateData.fetch_woa23`.

When `temperature_month == 0` the run uses the full seasonal cycle, so all
twelve monthly products are fetched; a single configured month fetches only
that month. Returns the local path of the first needed month, or `nothing` if
the configured month is outside the calendar.

The previous implementation returned a path to an `analytical_hydrography`
directory it never created, so a caller recorded hydrography as assimilated
while the reader found nothing.
"""
function fetch_local_hydrography!(
    env_params::EnvironmentParams,
    output_dir::AbstractString;
    force::Bool = false,
    verbose::Bool = true
)
    if !force
        target = local_hydrography_path(env_params, output_dir)
        if target !== nothing
            return target
        end
    end

    months = env_params.temperature_month == 0 ?
             collect(1:12) : [Int(env_params.temperature_month)]
    (isempty(months) || any(m -> m < 1 || m > 12, months)) && return nothing

    lon_range = (Float64(env_params.domain_lon[1]), Float64(env_params.domain_lon[2]))
    lat_range = (Float64(env_params.domain_lat[1]), Float64(env_params.domain_lat[2]))
    for month in months
        TethysClimateData.fetch_woa23(
            lon_range = lon_range,
            lat_range = lat_range,
            month = month,
            output_dir = output_dir,
            verbose = verbose,
            force = force
        )
    end

    return local_hydrography_path(env_params, output_dir)
end

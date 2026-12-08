"""
    hsi.jl

Bioenergetic habitat suitability evaluation, temporal HSI interpolation,
open/legacy bundle loading, and cross-mesh IDW resharding for `TethysBio`.
"""

using Dates

"""
    evaluate_bioenergetic_scope(
        temp::Real,
        dissolved_o2::Real,
        ph::Real;
        t_opt::Real = 3.0,
        t_max::Real = 10.0,
        k_o2::Real = 60.0,
        ph_ref::Real = 8.1
    )::Float64

Evaluate metabolic scope factor \$\\mu \\in [0, 1]\$ as a joint function of
temperature \$T\$, dissolved oxygen \$[\\mathrm{O}_2]\$, and pH:
```math
\\mu = \\mu_{\\max}(T) \\cdot \\frac{[\\mathrm{O}_2]}{K_{O2} + [\\mathrm{O}_2]} \\cdot f(\\mathrm{pH})
```
where thermal performance follows a symmetric Gaussian curve centered at `t_opt`
with a cold floor below `-1.5 °C` and hard cutoff at `t_max`, oxygen follows
Michaelis-Menten saturation kinetics, and pH modulates physiological acid-base
balance.
"""
function evaluate_bioenergetic_scope(
    temp::Real,
    dissolved_o2::Real,
    ph::Real;
    t_opt::Real = 3.0,
    t_max::Real = 10.0,
    k_o2::Real = 60.0,
    ph_ref::Real = 8.1
)::Float64
    T = Float64(temp)
    o2 = max(0.0, Float64(dissolved_o2))
    val_ph = Float64(ph)

    mu_t = if T >= t_max
        0.0
    elseif T < -1.5
        0.05
    else
        exp(-0.5 * ((T - t_opt) / 2.5)^2)
    end

    mu_o2 = o2 / (k_o2 + o2)
    mu_ph = 1.0 / (1.0 + exp(-8.0 * (val_ph - (ph_ref - 0.4))))

    return mu_t * mu_o2 * mu_ph
end

"""
    build_cube_hsi_evaluator(cube_path::AbstractString) -> Function

Construct a callable `(lon, lat, depth, month) -> Float64` evaluating habitat
suitability from a unified environmental Zarr cube written by
`Tethys.assimilate_regional_cube`.
"""
function build_cube_hsi_evaluator(cube_path::AbstractString)
    Tethys.is_cached(cube_path) || error("Cube not found: $(cube_path)")
    storage = Tethys.open_tethys_storage(cube_path; backend = :zarr, read_only = true)
    try
        lons = vec(Float64.(Tethys.read_storage_variable(storage, "lon")))
        lats = vec(Float64.(Tethys.read_storage_variable(storage, "lat")))
        haskey(storage.handle, "elevation") || error("$(cube_path) has no elevation")
        depths = haskey(storage.handle, "depth") ?
                 vec(Float64.(Tethys.read_storage_variable(storage, "depth"))) :
                 Tethys.standard_ocean_depths()

        for name in ("temperature", "dissolved_oxygen")
            haskey(storage.handle, name) ||
                error("$(cube_path) has no $(name) field, so a habitat index that " *
                      "depends on it cannot be built.")
        end
        temp = Float64.(Tethys.read_storage_variable(storage, "temperature"))
        o2 = Float64.(Tethys.read_storage_variable(storage, "dissolved_oxygen"))
        elev = Float64.(Tethys.read_storage_variable(storage, "elevation"))

        function sample(field, lon, lat, depth, month)
            (lon < lons[1] || lon > lons[end] || lat < lats[1] || lat > lats[end]) &&
                throw(DomainError((lon, lat), "Coordinate ($(lon), $(lat)) is outside cube spatial extent."))
            (month < 1 || month > size(field, 4)) &&
                throw(DomainError(month, "Month $(month) is outside valid range [1, $(size(field, 4))]."))

            i = lon == lons[end] ? length(lons) : searchsortedlast(lons, Float64(lon))
            j = lat == lats[end] ? length(lats) : searchsortedlast(lats, Float64(lat))
            k = length(depths) > 1 ?
                (abs(Float64(depth)) >= depths[end] ? length(depths) :
                 max(1, searchsortedlast(depths, abs(Float64(depth))))) : 1
            return field[i, j, k, Int(month)]
        end

        return function (lon::Real, lat::Real, depth::Real, month::Int = 1)
            z = abs(Float64(depth))
            s_z = if z <= 20.0 || z >= 400.0
                0.0
            else
                g_raw = exp(-0.5 * ((z - 150.0) / 50.0)^2)
                w_z = z < 150.0 ?
                    0.5 * (1.0 - cos(pi * (z - 20.0) / (150.0 - 20.0))) :
                    0.5 * (1.0 + cos(pi * (z - 150.0) / (400.0 - 150.0)))
                g_raw * w_z
            end
            s_z == 0.0 && return 0.0

            (lon < lons[1] || lon > lons[end] || lat < lats[1] || lat > lats[end]) &&
                throw(DomainError((lon, lat), "Coordinate ($(lon), $(lat)) is outside cube spatial extent."))

            i = lon == lons[end] ? length(lons) : searchsortedlast(lons, Float64(lon))
            j = lat == lats[end] ? length(lats) : searchsortedlast(lats, Float64(lat))
            z > -elev[i, j] && return 0.0

            tt = sample(temp, lon, lat, z, month)
            oo = sample(o2, lon, lat, z, month)
            (isfinite(tt) && isfinite(oo)) || return 0.0

            s_tz = calculate_habitat_suitability(tt, z)
            s_tz == 0.0 && return 0.0
            s_o2 = oo < 60.0 ? 0.0 : min(1.0, oo / 300.0)

            return s_tz * s_o2
        end
    finally
        Tethys.close_tethys_storage(storage)
    end
end

"""
    _interpolate_hsi(hsi_2d, years, s_idx, decimal_year; ref_doy=244.0) -> Float64

Linear interpolation of the annual posterior-mean HSI for spatial unit `s_idx`
at continuous time `decimal_year`, anchored at `ref_doy`.
"""
function _interpolate_hsi(
    hsi_2d::AbstractMatrix{Float64},
    years::AbstractVector{<:Integer},
    s_idx::Integer,
    decimal_year::Real;
    ref_doy::Real = 244.0
)::Float64
    length(years) >= 2 || throw(ArgumentError(
        "HSI interpolation requires at least 2 years, got $(length(years))."))
    y_min = first(years)
    y_max = last(years)
    (y_min <= decimal_year < y_max + 1) || throw(DomainError(
        decimal_year,
        "Decimal year $decimal_year is outside HSI range [$y_min, $(y_max + 1))."))
    t_off = (ref_doy - 1.0) / 365.25
    u     = Float64(decimal_year) - t_off
    u <= y_min && return hsi_2d[s_idx, 1]
    u >= y_max && return hsi_2d[s_idx, length(years)]
    y1 = floor(Int, u)
    α  = u - Float64(y1)
    t1 = y1 - y_min + 1
    t2 = t1 + 1
    return (1.0 - α) * hsi_2d[s_idx, t1] + α * hsi_2d[s_idx, t2]
end

"""
    build_monthly_hsi_matrix(
        hsi_mean::AbstractMatrix{Float64},
        years::AbstractVector{<:Integer};
        ref_doy::Real = 244.0
    ) -> Tuple{Matrix{Float64}, Dict{Tuple{Int, Int}, Int}}

Discretize multi-year spatial HSI surfaces onto a regular monthly grid (12
calendar months per survey year) evaluated at mid-month (day 15).
"""
function build_monthly_hsi_matrix(
    hsi_mean::AbstractMatrix{Float64},
    years::AbstractVector{<:Integer};
    ref_doy::Real = 244.0
)::Tuple{Matrix{Float64}, Dict{Tuple{Int, Int}, Int}}
    S, T = size(hsi_mean)
    T == length(years) || error("hsi_mean has $T columns but years has length $(length(years))")
    issorted(years) || error("years must be sorted in ascending order")

    n_months = 12 * T
    mat = Matrix{Float64}(undef, S, n_months)
    lookup = Dict{Tuple{Int, Int}, Int}()
    sizehint!(lookup, n_months)

    col = 0
    for yr in years
        yr_int = Int(yr)
        n_days_yr = Dates.isleapyear(yr_int) ? 366.0 : 365.0
        for m in 1:12
            col += 1
            lookup[(yr_int, m)] = col
            doy = Float64(Dates.dayofyear(Date(yr_int, m, 15)))
            dec_yr = yr_int + (doy - 1.0) / n_days_yr
            for s in 1:S
                mat[s, col] = _interpolate_hsi(hsi_mean, years, s, dec_yr; ref_doy = ref_doy)
            end
        end
    end

    return mat, lookup
end

"""
    load_hsi_bundle(path; hsi_key="hsi", years_key="years",
                    auids_key="auids", ref_doy=244.0) -> NamedTuple

Load an HSI bundle from Hierarchical Zarr (`.zarr`), Apache Arrow (`.arrow`), or
legacy JLD2 (`.jld2`) and compute derived summaries for movement modelling.
"""
function load_hsi_bundle(
    path::AbstractString;
    hsi_key::AbstractString   = "hsi",
    years_key::AbstractString = "years",
    auids_key::AbstractString = "auids",
    ref_doy::Real             = 244.0
)::NamedTuple
    ispath(path) || error("HSI bundle not found: $(path)")
    lower = lowercase(path)
    endswith(lower, ".jld2") && error(
        "Legacy .jld2 HSI bundles are no longer supported ($(path)). " *
        "Convert to .zarr or .arrow with `Tethys.write_data`."
    )
    bundle = Tethys.read_data(path)
    actual_hsi_key = if haskey(bundle, hsi_key)
        hsi_key
    elseif haskey(bundle, "sims")
        "sims"
    elseif haskey(bundle, "predictions")
        "predictions"
    else
        hsi_key
    end
    hsi    = bundle[actual_hsi_key]
    years  = bundle[years_key]
    auids  = haskey(bundle, auids_key) ? bundle[auids_key] : collect(1:size(hsi, 1))

    hsi_mean          = dropdims(mean(hsi, dims = 3), dims = 3)
    hsi_sd            = dropdims(std(hsi, dims = 3), dims = 3)
    hsi_spatial_mean  = vec(mean(hsi_mean, dims = 2))

    monthly_hsi, month_lookup = build_monthly_hsi_matrix(
        Float64.(hsi_mean), years; ref_doy = ref_doy)

    return (
        hsi              = hsi,
        years            = years,
        auids            = auids,
        hsi_mean         = hsi_mean,
        hsi_sd           = hsi_sd,
        hsi_spatial_mean = hsi_spatial_mean,
        monthly_hsi      = monthly_hsi,
        month_lookup     = month_lookup
    )
end

function load_hsi_jld2(
    path::AbstractString;
    hsi_key::AbstractString   = "hsi",
    years_key::AbstractString = "years",
    auids_key::AbstractString = "auids",
    ref_doy::Real             = 244.0
)::NamedTuple
    return load_hsi_bundle(
        path;
        hsi_key   = hsi_key,
        years_key = years_key,
        auids_key = auids_key,
        ref_doy   = ref_doy
    )
end

"""
    reshard_hsi_field(src_vals, src_coords_km, dest_centroids_km; k=6) -> Vector{Float64}

Reshard a scalar field from source centroids to destination centroids using
planar inverse-distance-squared weighting among the `k` nearest source points.
"""
function reshard_hsi_field(
    src_vals::AbstractVector{<:Real},
    src_coords_km::Vector{Tuple{Float64, Float64}},
    dest_centroids_km::Vector{Tuple{Float64, Float64}};
    k::Integer = 6
)::Vector{Float64}
    N_src = length(src_coords_km)
    N_dest = length(dest_centroids_km)
    k_eff = min(Int(k), length(src_vals))

    src_mat = Matrix{Float64}(undef, 2, N_src)
    for i in 1:N_src
        src_mat[1, i] = src_coords_km[i][1]
        src_mat[2, i] = src_coords_km[i][2]
    end

    dest_mat = Matrix{Float64}(undef, 2, N_dest)
    for i in 1:N_dest
        dest_mat[1, i] = dest_centroids_km[i][1]
        dest_mat[2, i] = dest_centroids_km[i][2]
    end

    tree = Tethys.NearestNeighbors.KDTree(src_mat)
    idxs, dists = Tethys.NearestNeighbors.knn(tree, dest_mat, k_eff)

    out = Vector{Float64}(undef, N_dest)
    @inbounds for j in 1:N_dest
        w_sum = 0.0
        val_sum = 0.0
        for i in 1:k_eff
            idx = idxs[j][i]
            d   = dists[j][i]
            w = d < 1e-9 ? 1e18 : 1.0 / (d * d)
            val_sum += w * src_vals[idx]
            w_sum   += w
        end
        out[j] = w_sum > 0.0 ? (val_sum / w_sum) : 0.0
    end

    return out
end

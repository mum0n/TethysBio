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
where thermal performance follows a symmetric Gaussian curve centred at `t_opt`
with a fixed width of 2.5 °C, floored at a minimum scope of 0.05, and a hard
cutoff at `t_max`; oxygen follows Michaelis-Menten saturation kinetics, and pH
modulates physiological acid-base balance.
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

    # Thermal performance: symmetric Gaussian centred at `t_opt`, with a
    # minimum scope of 0.05 in cold water and a hard zero at `t_max`. The floor
    # is a `max`, not a branch: the previous `T < -1.5 ? 0.05` dropped from
    # ~0.20 (the Gaussian at -1.5 °C) to 0.05 in one step.
    gaussian_t = exp(-0.5 * ((T - t_opt) / 2.5)^2)
    mu_t = (T >= t_max) ? 0.0 : max(0.05, gaussian_t)

    mu_o2 = o2 / (k_o2 + o2)
    mu_ph = 1.0 / (1.0 + exp(-8.0 * (val_ph - (ph_ref - 0.4))))

    return mu_t * mu_o2 * mu_ph
end

"""
    build_cube_hsi_evaluator(cube_path::AbstractString) -> Function

Construct a callable `(lon, lat, depth, month) -> Float64` evaluating habitat
suitability from a unified environmental Zarr cube written by
`TethysClimateData.assimilate_regional_cube`.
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
                 TethysClimateData.standard_ocean_depths()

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
    return TethysHabitat.monthly_hsi_matrix(hsi_mean, years; ref_doy = ref_doy)
end

"""
    load_hsi_bundle(path; hsi_key="hsi", years_key="years",
                    auids_key="auids", ref_doy=244.0) -> NamedTuple

Load an HSI bundle from Hierarchical Zarr (`.zarr`), Apache Arrow (`.arrow`), or
legacy JLD2 (`.jld2`) and compute derived summaries for movement modelling.

Reading and validation are `TethysHabitat.read_hsi_bundle`; the monthly
expansion below is a consumption convenience kept for existing callers.
"""
function load_hsi_bundle(
    path::AbstractString;
    hsi_key::AbstractString   = "hsi",
    years_key::AbstractString = "years",
    auids_key::AbstractString = "auids",
    ref_doy::Real             = 244.0
)::NamedTuple
    bundle = TethysHabitat.read_hsi_bundle(
        path; hsi_key = hsi_key, years_key = years_key, auids_key = auids_key)
    hsi    = bundle.hsi
    years  = bundle.years
    auids  = bundle.auids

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

"""
    hsi_repository_path() -> String

Location of the canonical HSI series in the TethysHabitat repository, or the
empty string when none is stored. Consumers prefer this over run-local files.
"""
function hsi_repository_path()::String
    entry = TethysHabitat.hsi_repository_product()
    return entry === nothing ? "" : TethysClimateData.dataset_location(entry)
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

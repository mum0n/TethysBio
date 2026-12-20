"""
    src/dashboard_shared.jl

Shared domain models, analytical routines, and package-local persistence bridges
unifying interactive visualization across WGLMakie/Bonito browser dashboards.

Provides:
- Axis-Aligned Bounding Box (AABB) spatial exclusion geometry and spatial masks.
- 20-stage life-history cohort abundance mappings and conservation checks.
- Area of Interest (AOI) regional hydrography, bathymetry, and HSI calculations.
- Lakehouse data persistence (Parquet for demographic series, Zarr for rasters).
- Scenario configuration serialization to reproducible TOML files.
"""

module DashboardShared

using Dates
using DataFrames
using TOML
using Statistics
using Printf

export ExclusionBox, is_in_exclusion_box, is_in_exclusion_zones
export DEFAULT_STAGE_DISTRIBUTION, map_stage_distribution_to_cohorts
export aoi_bottom_temperature, aoi_habitat_suitability, aoi_domain_bounds
export export_scenario_toml, lakehouse_tethysbio_path

"""
    ExclusionBox

Axis-Aligned Bounding Box (AABB) defining a spatial no-take marine reserve
or fishing exclusion zone on the 2D simulation grid.

# Fields
- `id::Int`: Numeric identifier.
- `name::String`: Descriptive zone label.
- `xmin::Float64`: Minimum grid-x coordinate.
- `xmax::Float64`: Maximum grid-x coordinate.
- `ymin::Float64`: Minimum grid-y coordinate.
- `ymax::Float64`: Maximum grid-y coordinate.
- `active::Bool`: Flag indicating whether spatial protection is active.
"""
Base.@kwdef mutable struct ExclusionBox
    id::Int = 1
    name::String = "MPA-1"
    xmin::Float64 = 0.0
    xmax::Float64 = 0.0
    ymin::Float64 = 0.0
    ymax::Float64 = 0.0
    active::Bool = true
end

"""
    is_in_exclusion_box(x::Real, y::Real, box::ExclusionBox) -> Bool

Evaluate whether coordinate `(x, y)` lies within the bounds of `box` with
an `O(1)` bounds comparison.
"""
@inline function is_in_exclusion_box(x::Real, y::Real, box::ExclusionBox)::Bool
    if !box.active
        return false
    end
    x_min = min(box.xmin, box.xmax)
    x_max = max(box.xmin, box.xmax)
    y_min = min(box.ymin, box.ymax)
    y_max = max(box.ymin, box.ymax)
    return (x_min <= x <= x_max) && (y_min <= y <= y_max)
end

"""
    is_in_exclusion_zones(x::Real, y::Real, boxes::AbstractVector{ExclusionBox}) -> Bool

Evaluate whether coordinate `(x, y)` falls within any active exclusion box.
"""
function is_in_exclusion_zones(
    x::Real,
    y::Real,
    boxes::AbstractVector{ExclusionBox}
)::Bool
    for box in boxes
        if is_in_exclusion_box(x, y, box)
            return true
        end
    end
    return false
end

"""
    DEFAULT_STAGE_DISTRIBUTION

Standard 20-stage baseline abundance distribution indexed by biological stage
(0 through 19):
Stages 0–3: Brooded eggs and pelagic larvae (aggregate cohorts).
Stages 4–11: Benthic juveniles (aggregate cohorts below `juvenile_max_stage`).
Stages 12–19: Individuated benthic and terminal instars.
"""
const DEFAULT_STAGE_DISTRIBUTION = Float64[
    300.0, 150.0, 120.0, 100.0,
    80.0,  70.0,  60.0,  50.0,  45.0,
    40.0,  35.0,  30.0,
    25.0,  20.0,  15.0,  12.0,  10.0,  8.0,  6.0,  4.0
]

"""
    map_stage_distribution_to_cohorts(stg_vals; juvenile_max_stage = 12,
                                      max_stage_female = 16, max_stage_male = 19,
                                      male_split_fraction = 0.5)

Partition a biological-stage abundance vector (0-indexed stages `0:(n-1)`) into
the unindividuated aggregate cohort vector and the sex-specific individuated
cohort vectors.

The input is one abundance per stage, not one per sex, so a shared stage is
split between the sexes rather than copied into both: stages below
`juvenile_max_stage` go to the aggregate vector, stages at or below
`max_stage_female` are divided by `male_split_fraction`, and later stages are
male only. Abundance at a stage above both ceilings is folded into that sex's
terminal stage, so the total is conserved.

Element `s + 1` is stage `s`, matching `SimulationParams`. Element 1 (stage 0,
brooded eggs) is carried for convention only: `initialize_model` seeds cohorts
from `FIRST_COHORT_STAGE = 1` upward.

# Arguments
- `stg_vals::AbstractVector{<:Real}`: Abundance counts ordered by biological stage.
- `juvenile_max_stage::Int`: Stage boundary separating aggregate cohorts from
  individuated agents.
- `max_stage_female::Int`: Terminal biological stage of females.
- `max_stage_male::Int`: Terminal biological stage of males.
- `male_split_fraction::Float64`: Male share of a stage present in both sexes.

# Returns
NamedTuple `(aggregate, male, female)` containing the allocated cohort arrays.
"""
function map_stage_distribution_to_cohorts(
    stg_vals::AbstractVector{<:Real};
    juvenile_max_stage::Int = 12,
    max_stage_female::Int = 16,
    max_stage_male::Int = 19,
    male_split_fraction::Float64 = 0.5
)
    0.0 <= male_split_fraction <= 1.0 || throw(ArgumentError(
        "male_split_fraction must be within [0, 1], received: $(male_split_fraction)"))
    juvenile_max_stage >= 1 || throw(ArgumentError(
        "juvenile_max_stage must be at least 1, received: $(juvenile_max_stage)"))
    max_stage_male >= max_stage_female || throw(ArgumentError(
        "max_stage_male ($(max_stage_male)) must not be below max_stage_female " *
        "($(max_stage_female))"))

    n = length(stg_vals)
    male_cohort = zeros(Float64, n)
    female_cohort = zeros(Float64, n)
    aggregate_cohort = zeros(Float64, min(juvenile_max_stage, n))

    for stg in 0:(n - 1)
        abundance = Float64(stg_vals[stg + 1])
        if stg < juvenile_max_stage
            aggregate_cohort[stg + 1] = abundance
        elseif stg <= max_stage_female
            male_cohort[stg + 1] = male_split_fraction * abundance
            female_cohort[stg + 1] = (1.0 - male_split_fraction) * abundance
        elseif stg <= max_stage_male
            male_cohort[stg + 1] = abundance
        else
            # Past both terminal stages: keep the abundance at the male terminal
            # stage rather than dropping it.
            male_cohort[min(max_stage_male + 1, n)] += abundance
        end
    end

    return (
        aggregate = aggregate_cohort,
        male = male_cohort,
        female = female_cohort
    )
end

"""
    aoi_bottom_temperature(depth::Real, lat::Real) -> Float64

Evaluate the climatological ambient bottom temperature on the Scotian Shelf
as a function of bathymetric depth `depth` (m) and latitude `lat` (degrees N):

```math
T_{\\text{bottom}} = 2.0 + 2.5 \\exp\\left(-\\left(\\frac{z - 150.0}{60.0}\\right)^2\\right) + 0.3 (45.0 - \\phi)
```
"""
function aoi_bottom_temperature(depth::Real, lat::Real)::Float64
    z = Float64(depth)
    phi = Float64(lat)
    t = 2.0 + 2.5 * exp(-((z - 150.0) / 60.0)^2) + 0.3 * (45.0 - phi)
    return t
end

"""
    aoi_habitat_suitability(
        temp::Real,
        depth::Real;
        mult = 1.0,
        offset = 0.0,
        temp_pref_min = -1.5,
        temp_pref_opt = 5.0,
        temp_pref_max = 10.0,
        depth_opt = 200.0,
        depth_sigma = 100.0
    ) -> Float64

Evaluate realized Habitat Suitability Index (HSI) modulated by user steering
multipliers, offsets, thermal envelope bounds, and bathymetric preference.
"""
function aoi_habitat_suitability(
    temp::Real,
    depth::Real;
    mult::Real = 1.0,
    offset::Real = 0.0,
    temp_pref_min::Real = -1.5,
    temp_pref_opt::Real = 5.0,
    temp_pref_max::Real = 10.0,
    depth_opt::Real = 200.0,
    depth_sigma::Real = 100.0
)::Float64
    raw_hsi = parentmodule(@__MODULE__).calculate_habitat_suitability(
        temp,
        depth;
        temp_pref_min = temp_pref_min,
        temp_half = temp_pref_opt,
        temp_zero_threshold = temp_pref_max,
        depth_opt = depth_opt,
        depth_sigma = depth_sigma
    )
    realized = raw_hsi * Float64(mult) + Float64(offset)
    if realized < 0.0
        return 0.0
    elseif realized > 1.0
        return 1.0
    end
    return realized
end

"""
    aoi_domain_bounds(lon::Real, lat::Real; span_meters = 1000.0)

Compute geographic bounding boxes `(lon_range, lat_range)` centered at `(lon, lat)`
for a planar span of `span_meters`. When `span_meters` is a `Tuple{Real, Real}`,
the first element specifies the longitudinal width (meters) and the second element
specifies the latitudinal height (meters), matching box size where each grid unit is 1 meter.
"""
function aoi_domain_bounds(
    lon::Real,
    lat::Real;
    span_meters::Union{Real, Tuple{Real, Real}} = 1000.0
)
    span_x, span_y = isa(span_meters, Tuple) ?
        (Float64(span_meters[1]), Float64(span_meters[2])) :
        (Float64(span_meters), Float64(span_meters))
    half_x = span_x / 2.0
    half_y = span_y / 2.0
    lat_deg_len = 111139.0
    lon_deg_len = max(1000.0, 111139.0 * cos(deg2rad(Float64(lat))))
    dlat = half_y / lat_deg_len
    dlon = half_x / lon_deg_len
    return (
        lon = [Float64(lon) - dlon, Float64(lon) + dlon],
        lat = [Float64(lat) - dlat, Float64(lat) + dlat]
    )
end

"""
    lakehouse_tethysbio_path(subpaths...) -> String

Resolve a path relative to TethysBio's package-local `data` directory.
"""
function lakehouse_tethysbio_path(subpaths...)::String
    root = normpath(joinpath(@__DIR__, "..", "data"))
    return isempty(subpaths) ? root : joinpath(root, subpaths...)
end

function _section_to_dict(section)::Dict{String, Any}
    if section isa AbstractDict
        return Dict{String, Any}(string(k) => v for (k, v) in pairs(section))
    end
    return Dict{String, Any}(
        string(f) => getfield(section, f) for f in fieldnames(typeof(section))
    )
end

"""
    export_scenario_toml(path, cfg; aoi_coords = nothing,
                         exclusion_boxes = ExclusionBox[],
                         stage_distribution = nothing)

Serialize an active in-memory simulation scenario into a TOML file.

Every parameter section present in `cfg` is written, whether it is a dictionary
section or a typed parameter struct. `aoi`, `spatial_exclusion` and
`initial_stage_distribution` are scenario metadata: they record what the
dashboard was showing, and `load_ibm_configuration` does not read them back.
The parameter sections themselves are round-trippable.
"""
function export_scenario_toml(
    path::AbstractString,
    cfg::AbstractDict;
    aoi_coords::Union{Nothing, NamedTuple, AbstractDict} = nothing,
    exclusion_boxes::AbstractVector{ExclusionBox} = ExclusionBox[],
    stage_distribution::Union{Nothing, AbstractVector{<:Real}} = nothing
)
    mkpath(dirname(abspath(path)))
    out = Dict{String, Any}()

    out["scenario"] = Dict{String, Any}(
        "created" => string(Dates.now()),
        "description" => "Exported TethysBio interactive simulation scenario",
        "version" => "1.0"
    )

    # Look a key up under its symbol and its string spelling: the two callers
    # that matter pass `Dict{Symbol,Any}` and `NamedTuple` respectively.
    function get_any(d, key::Symbol, default)
        haskey(d, key) && return d[key]
        string_key = string(key)
        haskey(d, string_key) && return d[string_key]
        return default
    end

    # Ingest every parameter section. The list is the eleven structs of
    # `IBMParameters`; a section that is absent is simply not written.
    for sec in ("toggles", "simulation", "environment", "organism", "species",
                "phenology", "mortality", "fishery", "output", "leslie", "criteria")
        if haskey(cfg, sec)
            out[sec] = _section_to_dict(cfg[sec])
        elseif haskey(cfg, Symbol(sec))
            out[sec] = _section_to_dict(cfg[Symbol(sec)])
        end
    end

    if aoi_coords !== nothing
        out["aoi"] = Dict{String, Any}(
            "lon" => Float64(get_any(aoi_coords, :lon, -59.0)),
            "lat" => Float64(get_any(aoi_coords, :lat, 45.0))
        )
    end

    if !isempty(exclusion_boxes)
        boxes_list = Vector{Dict{String, Any}}()
        for b in exclusion_boxes
            push!(boxes_list, Dict{String, Any}(
                "id" => b.id,
                "name" => b.name,
                "xmin" => b.xmin,
                "xmax" => b.xmax,
                "ymin" => b.ymin,
                "ymax" => b.ymax,
                "active" => b.active
            ))
        end
        out["spatial_exclusion"] = Dict{String, Any}("boxes" => boxes_list)
    end

    if stage_distribution !== nothing
        out["initial_stage_distribution"] = Float64.(stage_distribution)
    end

    open(path, "w") do io
        TOML.print(io, out)
    end
    return path
end

end # module DashboardShared

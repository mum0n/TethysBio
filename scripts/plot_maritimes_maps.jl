"""
    plot_maritimes_maps.jl

Generate three minimalist, publication-quality UTM Zone 20N (WGS84, central
meridian 63°W) maps for the Canadian Maritimes and Scotian Shelf:

  1. `TethysDrift/docs/maritimes_circulation_landmarks.png`:
     Topographically steered regional ocean currents and shelf bank/basin gyres
     with key reference landmarks, bathymetry, and an orthographic globe inset.
  2. `TethysDrift/docs/maritimes_landmarks_areas.png`:
     Full Scotian Shelf and Maritimes landmarks with snow crab management area
     dividing lines (NENS, SENS including CFA 23/24 division, and CFA 4X).
  3. `TethysDrift/docs/maritimes_consolidated_circulation_areas.png`:
     Consolidated regional map combining unnamed ocean currents and shelf gyres,
     full bathymetric landmarks, and snow crab management area boundaries.

Run from the workspace root:
    julia --project=TethysDrift TethysDrift/scripts/plot_maritimes_maps.jl
"""

using CairoMakie
using JSON3
using NCDatasets
using Tethys

# ---------------------------------------------------------------------------
# WGS84 UTM Zone 20N projection (central meridian 63°W, coordinates in km)
# ---------------------------------------------------------------------------

const WGS84_A  = 6378.137              # Semi-major axis (km)
const WGS84_F  = 1.0 / 298.257223563
const WGS84_E2 = 2.0 * WGS84_F - WGS84_F^2
const WGS84_EP2 = WGS84_E2 / (1.0 - WGS84_E2)
const UTM_K0   = 0.9996
const UTM20_L0 = deg2rad(-63.0)

"""
    utm20_xy(lon, lat) -> Tuple{Float64, Float64}

Project WGS84 geographic coordinates `(lon, lat)` in degrees to UTM Zone 20N
`(easting_km, northing_km)` using the standard 4th-order Transverse Mercator
series.
"""
function utm20_xy(lon::Real, lat::Real)
    phi = deg2rad(Float64(lat))
    lam = deg2rad(Float64(lon))
    sphi = sin(phi)
    cphi = cos(phi)
    tphi = tan(phi)

    e2 = WGS84_E2
    ep2 = WGS84_EP2
    N = WGS84_A / sqrt(1.0 - e2 * sphi^2)
    T = tphi^2
    C = ep2 * cphi^2
    A = cphi * (lam - UTM20_L0)

    M = WGS84_A * (
        (1.0 - e2 / 4 - 3 * e2^2 / 64 - 5 * e2^3 / 256) * phi -
        (3 * e2 / 8 + 3 * e2^2 / 32 + 45 * e2^3 / 1024) * sin(2 * phi) +
        (15 * e2^2 / 256 + 45 * e2^3 / 1024) * sin(4 * phi) -
        (35 * e2^3 / 3072) * sin(6 * phi)
    )

    east = 500.0 + UTM_K0 * N * (
        A +
        (1.0 - T + C) * A^3 / 6.0 +
        (5.0 - 18.0 * T + T^2 + 72.0 * C - 58.0 * ep2) * A^5 / 120.0
    )
    north = UTM_K0 * (
        M + N * tphi * (
            A^2 / 2.0 +
            (5.0 - T + 9.0 * C + 4.0 * C^2) * A^4 / 24.0 +
            (61.0 - 58.0 * T + T^2 + 600.0 * C - 330.0 * ep2) * A^6 / 720.0
        )
    )
    return (east, north)
end

"""
    utm20_inv(east_km, north_km) -> Tuple{Float64, Float64}

Invert UTM Zone 20N coordinates `(east_km, north_km)` to WGS84 `(lon, lat)` in
degrees.
"""
function utm20_inv(east_km::Real, north_km::Real)
    x = Float64(east_km) - 500.0
    y = Float64(north_km)
    e2 = WGS84_E2
    ep2 = WGS84_EP2
    e1 = (1.0 - sqrt(1.0 - e2)) / (1.0 + sqrt(1.0 - e2))

    M = y / UTM_K0
    mu = M / (WGS84_A * (1.0 - e2 / 4 - 3 * e2^2 / 64 - 5 * e2^3 / 256))
    phi1 = mu +
           (3 * e1 / 2 - 27 * e1^3 / 32) * sin(2 * mu) +
           (21 * e1^2 / 16 - 55 * e1^4 / 32) * sin(4 * mu) +
           (151 * e1^3 / 96) * sin(6 * mu) +
           (1097 * e1^4 / 512) * sin(8 * mu)

    s1 = sin(phi1)
    c1 = cos(phi1)
    t1 = tan(phi1)
    C1 = ep2 * c1^2
    T1 = t1^2
    N1 = WGS84_A / sqrt(1.0 - e2 * s1^2)
    R1 = WGS84_A * (1.0 - e2) / (1.0 - e2 * s1^2)^1.5
    D = x / (N1 * UTM_K0)

    lat = phi1 - (N1 * t1 / R1) * (
        D^2 / 2.0 -
        (5.0 + 3.0 * T1 + 10.0 * C1 - 4.0 * C1^2 - 9.0 * ep2) * D^4 / 24.0 +
        (61.0 + 90.0 * T1 + 298.0 * C1 + 45.0 * T1^2 - 252.0 * ep2 -
         3.0 * C1^2) * D^6 / 720.0
    )
    lon = UTM20_L0 + (
        D -
        (1.0 + 2.0 * T1 + C1) * D^3 / 6.0 +
        (5.0 - 2.0 * C1 + 28.0 * T1 - 3.0 * C1^2 + 8.0 * ep2 +
         24.0 * T1^2) * D^5 / 120.0
    ) / c1
    return (rad2deg(lon), rad2deg(lat))
end

# ---------------------------------------------------------------------------
# Bathymetry interpolation, UTM20 regridding, and land-clearance audit
# ---------------------------------------------------------------------------

function interp_etopo(
    b_lon::Vector{Float64},
    b_lat::Vector{Float64},
    b_z::Matrix{Float64},
    lo::Float64,
    la::Float64
)
    nlon, nlat = length(b_lon), length(b_lat)
    dlon = (b_lon[end] - b_lon[1]) / (nlon - 1)
    dlat = (b_lat[end] - b_lat[1]) / (nlat - 1)
    fi = (lo - b_lon[1]) / dlon + 1.0
    fj = (la - b_lat[1]) / dlat + 1.0
    (1.0 <= fi < nlon && 1.0 <= fj < nlat) || return NaN
    i0 = floor(Int, fi)
    j0 = floor(Int, fj)
    tx = fi - i0
    ty = fj - j0
    return (1 - tx) * (1 - ty) * b_z[i0, j0] +
           tx * (1 - ty) * b_z[i0 + 1, j0] +
           (1 - tx) * ty * b_z[i0, j0 + 1] +
           tx * ty * b_z[i0 + 1, j0 + 1]
end

function regrid_bathymetry_utm20(
    b_lon::Vector{Float64},
    b_lat::Vector{Float64},
    b_z::Matrix{Float64},
    es::AbstractVector{Float64},
    ns::AbstractVector{Float64}
)
    ne, nn = length(es), length(ns)
    Z = fill(NaN, ne, nn)
    for j in 1:nn
        n_km = ns[j]
        for i in 1:ne
            lo, la = utm20_inv(es[i], n_km)
            Z[i, j] = interp_etopo(b_lon, b_lat, b_z, lo, la)
        end
    end
    return Z
end

function point_in_polygon(
    px::Float64,
    py::Float64,
    xs::Vector{Float64},
    ys::Vector{Float64}
)
    inside = false
    n = length(xs)
    j = n
    for i in 1:n
        yi, yj = ys[i], ys[j]
        if ((yi > py) != (yj > py)) &&
           (px < (xs[j] - xs[i]) * (py - yi) / (yj - yi) + xs[i])
            inside = !inside
        end
        j = i
    end
    return inside
end

function build_land_checker(polys, lon_lims, lat_lims)
    closed_polys = Tuple{
        Vector{Float64}, Vector{Float64}, Float64, Float64, Float64, Float64
    }[]
    for p in polys
        length(p.lons) >= 3 || continue
        lo = Float64.(p.lons)
        la = Float64.(p.lats)
        (maximum(lo) < lon_lims[1] - 2.0 || minimum(lo) > lon_lims[2] + 2.0 ||
         maximum(la) < lat_lims[1] - 2.0 || minimum(la) > lat_lims[2] + 2.0) && continue
        if lo[1] != lo[end] || la[1] != la[end]
            lo = vcat(lo, [-82.0, -82.0, lo[1]])
            la = vcat(la, [la[end], 58.0, la[1]])
        end
        push!(closed_polys, (lo, la, minimum(lo), maximum(lo), minimum(la), maximum(la)))
    end
    return function is_on_land(lon::Float64, lat::Float64)
        for (lo, la, x0, x1, y0, y1) in closed_polys
            (x0 <= lon <= x1 && y0 <= lat <= y1) || continue
            point_in_polygon(lon, lat, lo, la) && return true
        end
        return false
    end
end

# ---------------------------------------------------------------------------
# Smooth splines & audited current arrows (in UTM20 km coordinates)
# ---------------------------------------------------------------------------

function catmull_rom(pts::Vector{Tuple{Float64, Float64}}; n_seg::Int = 28)
    length(pts) < 2 && return ([p[1] for p in pts], [p[2] for p in pts])
    if length(pts) == 2
        ts = range(0.0, 1.0; length = n_seg)
        return (
            [pts[1][1] + t * (pts[2][1] - pts[1][1]) for t in ts],
            [pts[1][2] + t * (pts[2][2] - pts[1][2]) for t in ts]
        )
    end
    p_ext = Tuple{Float64, Float64}[
        (2 * pts[1][1] - pts[2][1], 2 * pts[1][2] - pts[2][2]),
        pts...,
        (2 * pts[end][1] - pts[end - 1][1], 2 * pts[end][2] - pts[end - 1][2])
    ]
    xs, ys = Float64[], Float64[]
    for i in 2:(length(p_ext) - 2)
        p0, p1, p2, p3 = p_ext[i - 1], p_ext[i], p_ext[i + 1], p_ext[i + 2]
        t_range = i == (length(p_ext) - 2) ?
            range(0.0, 1.0; length = n_seg) :
            range(0.0, 1.0; length = n_seg)[1:(end - 1)]
        for t in t_range
            t2 = t * t
            t3 = t2 * t
            x = 0.5 * ((2 * p1[1]) +
                       (-p0[1] + p2[1]) * t +
                       (2 * p0[1] - 5 * p1[1] + 4 * p2[1] - p3[1]) * t2 +
                       (-p0[1] + 3 * p1[1] - 3 * p2[1] + p3[1]) * t3)
            y = 0.5 * ((2 * p1[2]) +
                       (-p0[2] + p2[2]) * t +
                       (2 * p0[2] - 5 * p1[2] + 4 * p2[2] - p3[2]) * t2 +
                       (-p0[2] + 3 * p1[2] - 3 * p2[2] + p3[2]) * t3)
            push!(xs, x)
            push!(ys, y)
        end
    end
    return (xs, ys)
end

struct CurrentArrowSpec
    name::String
    pts::Vector{Tuple{Float64, Float64}}
    color::RGBf
    lw::Float64
    head_len_km::Float64
    head_w_km::Float64
    linestyle::Symbol
end
CurrentArrowSpec(name, pts, color, lw, head_len_km, head_w_km) =
    CurrentArrowSpec(name, pts, color, lw, head_len_km, head_w_km, :solid)

"""
    elliptical_arc_pts(lon_c, lat_c, r_lon, r_lat, deg_start, deg_end; tilt_deg = 0.0, n_pts = 9)

Generate smooth `(lon, lat)` control points along a tilted elliptical arc for
organic bank (clockwise, `deg_end < deg_start`) and basin (counter-clockwise,
`deg_end > deg_start`) topographic gyres.
"""
function elliptical_arc_pts(
    lon_c::Real,
    lat_c::Real,
    r_lon::Real,
    r_lat::Real,
    deg_start::Real,
    deg_end::Real;
    tilt_deg::Real = 0.0,
    n_pts::Int = 9
)
    ct = cosd(Float64(tilt_deg))
    st = sind(Float64(tilt_deg))
    pts = Tuple{Float64, Float64}[]
    for ang in range(Float64(deg_start), Float64(deg_end); length = n_pts)
        u = Float64(r_lon) * cosd(ang)
        v = Float64(r_lat) * sind(ang)
        lo = Float64(lon_c) + u * ct - v * st
        la = Float64(lat_c) + u * st + v * ct
        push!(pts, (lo, la))
    end
    return pts
end

"""
    conformal_ring_pts(lon_c, lat_c, r_lat, deg_start, deg_end; aspect = 1.06, tilt_deg = 12.0, n_pts = 9)

Generate smooth `(lon, lat)` points along a true conformal near-circular eddy
arc (compensating `r_lon = aspect * r_lat / cosd(lat_c)` for meridian
convergence) for realistic Gulf Stream Warm-Core Rings.
"""
function conformal_ring_pts(
    lon_c::Real,
    lat_c::Real,
    r_lat::Real,
    deg_start::Real,
    deg_end::Real;
    aspect::Real = 1.06,
    tilt_deg::Real = 12.0,
    n_pts::Int = 9
)
    r_lon = Float64(aspect) * Float64(r_lat) / cosd(Float64(lat_c))
    return elliptical_arc_pts(
        lon_c, lat_c, r_lon, r_lat, deg_start, deg_end;
        tilt_deg = tilt_deg, n_pts = n_pts
    )
end

function draw_warm_core_tint_utm!(
    ax,
    lon_c::Real,
    lat_c::Real,
    r_lat::Real,
    col_warm::RGBf;
    aspect::Real = 1.06,
    tilt_deg::Real = 12.0
)
    ring_geo = conformal_ring_pts(
        lon_c, lat_c, r_lat, 0, 360;
        aspect = aspect, tilt_deg = tilt_deg, n_pts = 64
    )
    pts = [Point2f(utm20_xy(p[1], p[2])...) for p in ring_geo]
    poly!(ax, pts; color = RGBAf(col_warm.r, col_warm.g, col_warm.b, 0.10), strokewidth = 0)
    return nothing
end

function draw_and_audit_arrow_utm!(
    ax,
    spec::CurrentArrowSpec,
    b_lon::Vector{Float64},
    b_lat::Vector{Float64},
    b_z::Matrix{Float64},
    is_on_land::Function,
    violations::Vector{String}
)
    lons, lats = catmull_rom(spec.pts; n_seg = 28)
    n = length(lons)
    xs = Vector{Float64}(undef, n)
    ys = Vector{Float64}(undef, n)
    for k in 1:n
        xs[k], ys[k] = utm20_xy(lons[k], lats[k])
    end

    for k in 1:n
        lo, la = lons[k], lats[k]
        z = interp_etopo(b_lon, b_lat, b_z, lo, la)
        if is_on_land(lo, la) || (!isnan(z) && z > -15.0)
            push!(
                violations,
                "$(spec.name): shaft hits land/shoal at ($(round(lo; digits=2)), " *
                "$(round(la; digits=2))), z=$(round(z; digits=1)) m"
            )
            break
        end
    end

    x_tip, y_tip = xs[end], ys[end]
    k_ref = max(1, n - 3)
    dx = x_tip - xs[k_ref]
    dy = y_tip - ys[k_ref]
    mag = hypot(dx, dy)
    mag < 1e-9 && return nothing
    ux, uy = dx / mag, dy / mag
    nx, ny = -uy, ux

    trim_dist = 0.65 * spec.head_len_km
    acc = 0.0
    cut_idx = n
    while cut_idx > 2 && acc < trim_dist
        acc += hypot(xs[cut_idx] - xs[cut_idx - 1], ys[cut_idx] - ys[cut_idx - 1])
        cut_idx -= 1
    end
    lines!(
        ax, xs[1:cut_idx], ys[1:cut_idx];
        color = spec.color, linewidth = spec.lw,
        linestyle = spec.linestyle, linecap = :round
    )

    bx = x_tip - spec.head_len_km * ux
    by = y_tip - spec.head_len_km * uy
    mx = x_tip - 0.80 * spec.head_len_km * ux
    my = y_tip - 0.80 * spec.head_len_km * uy
    head_xy = [
        (x_tip, y_tip),
        (bx + spec.head_w_km * nx, by + spec.head_w_km * ny),
        (mx, my),
        (bx - spec.head_w_km * nx, by - spec.head_w_km * ny)
    ]
    for (hx, hy) in head_xy
        hlo, hla = utm20_inv(hx, hy)
        hz = interp_etopo(b_lon, b_lat, b_z, hlo, hla)
        if is_on_land(hlo, hla) || (!isnan(hz) && hz > -10.0)
            push!(
                violations,
                "$(spec.name): arrowhead hits land/shoal at ($(round(hlo; digits=2)), " *
                "$(round(hla; digits=2))), z=$(round(hz; digits=1)) m"
            )
            break
        end
    end

    head_pts = [Point2f(p[1], p[2]) for p in vcat(head_xy, [head_xy[1]])]
    poly!(ax, head_pts; color = spec.color, strokewidth = 0)
    return nothing
end

# ---------------------------------------------------------------------------
# Orthographic globe locator inset (North America & Northwest Atlantic)
# ---------------------------------------------------------------------------

@inline function ortho_xyz(lon::Real, lat::Real, lon_c::Float64, lat_c::Float64)
    phi = deg2rad(Float64(lat))
    lam = deg2rad(Float64(lon))
    pc = deg2rad(lat_c)
    lc = deg2rad(lon_c)
    dl = lam - lc
    x = cos(phi) * sin(dl)
    y = cos(pc) * sin(phi) - sin(pc) * cos(phi) * cos(dl)
    z = sin(pc) * sin(phi) + cos(pc) * cos(phi) * cos(dl)
    return (x, y, z)
end

function clip_ring_front_hemisphere(ring, lon_c::Float64, lat_c::Float64)
    n = length(ring)
    n < 3 && return Tuple{Float64, Float64}[]
    pts3 = [ortho_xyz(ring[k][1], ring[k][2], lon_c, lat_c) for k in 1:n]
    any(p -> p[3] > 0.02, pts3) || return Tuple{Float64, Float64}[]

    out = Tuple{Float64, Float64, Bool}[]
    for k in 1:n
        a = pts3[k]
        b = pts3[k == n ? 1 : k + 1]
        a_in = a[3] >= 0.0
        b_in = b[3] >= 0.0
        if a_in && b_in
            push!(out, (b[1], b[2], false))
        elseif a_in && !b_in
            t = a[3] / (a[3] - b[3])
            ix = a[1] + t * (b[1] - a[1])
            iy = a[2] + t * (b[2] - a[2])
            m = hypot(ix, iy)
            m > 1e-9 && push!(out, (ix / m, iy / m, true))
        elseif !a_in && b_in
            t = a[3] / (a[3] - b[3])
            ix = a[1] + t * (b[1] - a[1])
            iy = a[2] + t * (b[2] - a[2])
            m = hypot(ix, iy)
            m > 1e-9 && push!(out, (ix / m, iy / m, true))
            push!(out, (b[1], b[2], false))
        end
    end
    length(out) < 3 && return Tuple{Float64, Float64}[]

    res = Tuple{Float64, Float64}[]
    m_out = length(out)
    for k in 1:m_out
        p1 = out[k]
        p2 = out[k == m_out ? 1 : k + 1]
        push!(res, (p1[1], p1[2]))
        if p1[3] && p2[3]
            th1 = atan(p1[2], p1[1])
            th2 = atan(p2[2], p2[1])
            dth = mod(th2 - th1 + pi, 2pi) - pi
            n_arc = max(2, ceil(Int, abs(dth) / 0.08))
            for s in 1:(n_arc - 1)
                th = th1 + dth * (s / n_arc)
                push!(res, (cos(th), sin(th)))
            end
        end
    end
    return res
end

"""
    draw_orthographic_globe_inset!(ax, cx, cy, R, e_lims, n_lims; ...)

Draw an orthographic globe inset centered at `(cx, cy)` with radius `R` (UTM20
km), highlighting the exact geographic footprint of the `(e_lims, n_lims)` map.
"""
function draw_orthographic_globe_inset!(
    ax,
    cx::Float64,
    cy::Float64,
    R::Float64,
    e_lims::Tuple{Float64, Float64},
    n_lims::Tuple{Float64, Float64};
    lon_c::Float64 = -63.0,
    lat_c::Float64 = 43.0,
    geojson_path::AbstractString = "TethysDrift/scripts/cache/ne_110m_land.geojson",
    col_globe_ocean = RGBf(0.84, 0.91, 0.96),
    col_globe_land  = RGBf(0.95, 0.935, 0.90),
    col_globe_coast = RGBf(0.42, 0.48, 0.54),
    col_globe_grat  = RGBAf(0.35, 0.46, 0.56, 0.25),
    col_box         = RGBf(0.76, 0.33, 0.27),
    col_rim         = RGBf(0.28, 0.33, 0.39)
)
    thetas = range(0.0, 2pi; length = 160)
    halo_pts = [Point2f(cx + (R + 4.5) * cos(t), cy + (R + 4.5) * sin(t)) for t in thetas]
    poly!(ax, halo_pts; color = RGBAf(1.0, 1.0, 1.0, 0.92), strokewidth = 0)
    disk_pts = [Point2f(cx + R * cos(t), cy + R * sin(t)) for t in thetas]
    poly!(ax, disk_pts; color = col_globe_ocean, strokewidth = 0)

    # Subtle 30° spherical graticules
    for lo in -180.0:30.0:150.0
        xs_g, ys_g = Float64[], Float64[]
        for la in -88.0:2.0:88.0
            x, y, z = ortho_xyz(lo, la, lon_c, lat_c)
            if z >= 0.0
                push!(xs_g, cx + R * x)
                push!(ys_g, cy + R * y)
            elseif !isempty(xs_g)
                lines!(ax, xs_g, ys_g; color = col_globe_grat, linewidth = 0.45)
                empty!(xs_g); empty!(ys_g)
            end
        end
        length(xs_g) >= 2 && lines!(ax, xs_g, ys_g; color = col_globe_grat, linewidth = 0.45)
    end
    for la in -60.0:30.0:60.0
        xs_g, ys_g = Float64[], Float64[]
        for lo in -180.0:2.0:180.0
            x, y, z = ortho_xyz(lo, la, lon_c, lat_c)
            if z >= 0.0
                push!(xs_g, cx + R * x)
                push!(ys_g, cy + R * y)
            elseif !isempty(xs_g)
                lines!(ax, xs_g, ys_g; color = col_globe_grat, linewidth = 0.45)
                empty!(xs_g); empty!(ys_g)
            end
        end
        length(xs_g) >= 2 && lines!(ax, xs_g, ys_g; color = col_globe_grat, linewidth = 0.45)
    end

    # Global continents from Natural Earth 110m GeoJSON
    if isfile(geojson_path)
        fc = JSON3.read(read(geojson_path, String))
        for feat in fc[:features]
            geom = feat[:geometry]
            gtype = String(geom[:type])
            rings = Vector{Any}()
            if gtype == "Polygon"
                push!(rings, geom[:coordinates][1])
            elseif gtype == "MultiPolygon"
                for poly_coords in geom[:coordinates]
                    push!(rings, poly_coords[1])
                end
            end
            for ring in rings
                clipped = clip_ring_front_hemisphere(ring, lon_c, lat_c)
                length(clipped) < 3 && continue
                pts = [Point2f(cx + R * p[1], cy + R * p[2]) for p in clipped]
                push!(pts, pts[1])
                poly!(
                    ax, pts;
                    color = col_globe_land,
                    strokecolor = col_globe_coast,
                    strokewidth = 0.45
                )
            end
        end
    end

    # Exact projected footprint of the UTM20 map frame on the globe
    e0, e1 = e_lims
    n0, n1 = n_lims
    edge_utm = Tuple{Float64, Float64}[]
    for e in range(e0, e1; length = 25); push!(edge_utm, (e, n0)); end
    for n in range(n0, n1; length = 20)[2:end]; push!(edge_utm, (e1, n)); end
    for e in range(e1, e0; length = 25)[2:end]; push!(edge_utm, (e, n1)); end
    for n in range(n1, n0; length = 20)[2:end]; push!(edge_utm, (e0, n)); end

    box_pts = Point2f[]
    for (e, n) in edge_utm
        lo, la = utm20_inv(e, n)
        x, y, z = ortho_xyz(lo, la, lon_c, lat_c)
        z >= 0.0 && push!(box_pts, Point2f(cx + R * x, cy + R * y))
    end
    if length(box_pts) >= 4
        push!(box_pts, box_pts[1])
        poly!(
            ax, box_pts;
            color = RGBAf(col_box.r, col_box.g, col_box.b, 0.28),
            strokecolor = col_box,
            strokewidth = 1.6
        )
    end

    lines!(ax, disk_pts; color = col_rim, linewidth = 1.0)
    return nothing
end

# ---------------------------------------------------------------------------
# Cartographic helpers: edge graticule ticks, scale bar, and North arrow
# ---------------------------------------------------------------------------

function meridian_bottom_e(lon::Real, n_bottom::Float64)
    lo_lat, hi_lat = 39.0, 49.0
    for _ in 1:40
        mid = 0.5 * (lo_lat + hi_lat)
        if utm20_xy(lon, mid)[2] < n_bottom
            lo_lat = mid
        else
            hi_lat = mid
        end
    end
    return utm20_xy(lon, 0.5 * (lo_lat + hi_lat))[1]
end

function parallel_left_n(lat::Real, e_left::Float64)
    lo_lon, hi_lon = -70.0, -56.0
    for _ in 1:40
        mid = 0.5 * (lo_lon + hi_lon)
        if utm20_xy(mid, lat)[1] < e_left
            lo_lon = mid
        else
            hi_lon = mid
        end
    end
    return utm20_xy(0.5 * (lo_lon + hi_lon), lat)[2]
end

function draw_scale_bar!(ax, e_left::Float64, n_bot::Float64; col = RGBf(0.18, 0.22, 0.27))
    bar_h = 8.0
    segs = [0.0, 25.0, 50.0, 100.0]
    fills = [col, :white, col]
    # Subtle translucent backing card for crisp legibility
    card = Point2f[
        Point2f(e_left - 16, n_bot - 26), Point2f(e_left + 138, n_bot - 26),
        Point2f(e_left + 138, n_bot + 16), Point2f(e_left - 16, n_bot + 16),
        Point2f(e_left - 16, n_bot - 26)
    ]
    poly!(ax, card; color = RGBAf(1.0, 1.0, 1.0, 0.78), strokewidth = 0)
    for k in 1:3
        x0, x1 = e_left + segs[k], e_left + segs[k + 1]
        rect = Point2f[
            Point2f(x0, n_bot), Point2f(x1, n_bot),
            Point2f(x1, n_bot + bar_h), Point2f(x0, n_bot + bar_h),
            Point2f(x0, n_bot)
        ]
        poly!(ax, rect; color = fills[k], strokecolor = col, strokewidth = 1.0)
    end
    for (dx, lbl) in [(0.0, "0"), (50.0, "50"), (100.0, "100 km")]
        text!(
            ax, e_left + dx, n_bot - 4.0;
            text = lbl, fontsize = 16.0, color = col, align = (:center, :top)
        )
    end
    return nothing
end

function draw_north_arrow!(ax, cx::Float64, cy::Float64; col = RGBf(0.18, 0.22, 0.27))
    # Compute true geographic north unit vector at (cx, cy) in UTM20
    lo, la = utm20_inv(cx, cy)
    x2, y2 = utm20_xy(lo, la + 0.1)
    dx, dy = x2 - cx, y2 - cy
    m = hypot(dx, dy)
    ux, uy = dx / m, dy / m
    nx, ny = -uy, ux

    h = 34.0
    w = 11.5
    notch = 8.5
    tip = (cx + h * ux, cy + h * uy)
    mid = (cx + notch * ux, cy + notch * uy)
    left_pt = (cx - w * nx, cy - w * ny)
    right_pt = (cx + w * nx, cy + w * ny)

    # Filled right half, white left half (classic cartographic north arrow)
    poly!(
        ax,
        Point2f[Point2f(tip...), Point2f(right_pt...), Point2f(mid...), Point2f(tip...)];
        color = col, strokecolor = col, strokewidth = 0.9
    )
    poly!(
        ax,
        Point2f[Point2f(tip...), Point2f(mid...), Point2f(left_pt...), Point2f(tip...)];
        color = :white, strokecolor = col, strokewidth = 0.9
    )
    text!(
        ax, cx + (h + 6.0) * ux, cy + (h + 6.0) * uy;
        text = "N", fontsize = 21.0, font = :bold, color = col, align = (:center, :bottom)
    )
    return nothing
end

# ---------------------------------------------------------------------------
# Shared Maritimes UTM20 basemap data & renderer
# ---------------------------------------------------------------------------

struct MaritimesMapData
    e_lims::Tuple{Float64, Float64}
    n_lims::Tuple{Float64, Float64}
    b_lon::Vector{Float64}
    b_lat::Vector{Float64}
    b_z::Matrix{Float64}
    es_grid::Vector{Float64}
    ns_grid::Vector{Float64}
    Z_utm::Matrix{Float64}
    polys::Vector
    is_on_land::Function
end

function load_maritimes_data(
    e_lims::Tuple{Float64, Float64} = (105.0, 960.0),
    n_lims::Tuple{Float64, Float64} = (4585.0, 5265.0)
)
    etopo_path = "TethysDrift/scripts/cache/maritimes_etopo_1min.nc"
    isfile(etopo_path) || error("Missing 1-arcmin Maritimes ETOPO cache at $(etopo_path)")
    ds = NCDataset(etopo_path)
    b_lon = Float64.(Array(ds["longitude"]))
    b_lat = Float64.(Array(ds["latitude"]))
    b_z   = Float64.(Array(ds["altitude"]))
    close(ds)

    es_grid = collect(range(e_lims[1] - 10.0, e_lims[2] + 10.0; length = 760))
    ns_grid = collect(range(n_lims[1] - 10.0, n_lims[2] + 10.0; length = 580))
    Z_utm = regrid_bathymetry_utm20(b_lon, b_lat, b_z, es_grid, ns_grid)

    coast_path = "lakehouse/TethysFlow/scotian_shelf/inputs/coastline.parquet"
    polys = Tethys.load_coastline_polygons(coast_path)
    is_on_land = build_land_checker(polys, (-70.0, -55.0), (40.5, 48.5))
    return MaritimesMapData(
        e_lims, n_lims, b_lon, b_lat, b_z, es_grid, ns_grid, Z_utm, polys, is_on_land
    )
end

const PALETTE = (
    ocean     = RGBf(0.935, 0.968, 0.986),
    land      = RGBf(0.96, 0.95, 0.925),
    coast     = RGBf(0.42, 0.47, 0.53),
    grat      = RGBAf(0.36, 0.46, 0.56, 0.25),
    iso       = RGBAf(0.42, 0.54, 0.66, 0.22),
    subpolar  = RGBf(0.17, 0.31, 0.50),
    coastal   = RGBf(0.34, 0.57, 0.77),
    warm      = RGBf(0.76, 0.33, 0.27),
    divline   = RGBf(0.32, 0.37, 0.43),
    border    = RGBf(0.48, 0.27, 0.25),
    landmark  = RGBf(0.32, 0.36, 0.41),
    text      = RGBf(0.16, 0.20, 0.25),
    subtext   = RGBf(0.36, 0.41, 0.47)
)

"""
    create_maritimes_basemap(data; title, subtitle, fig_size = (1280, 960))

Build the Figure and UTM Zone 20N Axis populated with 1-arc-minute bathymetric
shading, uniform subtle isobaths, 2° graticules, Natural Earth 10m coastlines,
top-left orthographic globe inset, north arrow, and metric scale bar.
"""
function create_maritimes_basemap(
    data::MaritimesMapData;
    title::AbstractString,
    subtitle::AbstractString,
    fig_size::Tuple{Int, Int} = (1280, 960)
)
    e0, e1 = data.e_lims
    n0, n1 = data.n_lims

    # Exact geographic ticks along UTM20 bottom and left edges
    xtick_pos, xtick_lbl = Float64[], String[]
    for lo in -66.0:2.0:-58.0
        tx = meridian_bottom_e(lo, n0)
        if e0 + 18.0 <= tx <= e1 - 18.0
            push!(xtick_pos, tx)
            push!(xtick_lbl, "$(abs(Int(lo)))°W")
        end
    end
    ytick_pos, ytick_lbl = Float64[], String[]
    for la in 42.0:2.0:46.0
        ty = parallel_left_n(la, e0)
        if n0 + 18.0 <= ty <= n1 - 18.0
            push!(ytick_pos, ty)
            push!(ytick_lbl, "$(Int(la))°N")
        end
    end

    fig = Figure(size = fig_size, backgroundcolor = :white, fontsize = 16, figure_padding = 14)
    Label(
        fig[1, 1], title;
        fontsize = 26, font = :bold, color = PALETTE.text,
        padding = (0, 0, 2, 2), tellwidth = false
    )
    Label(
        fig[2, 1], subtitle;
        fontsize = 16.0, color = PALETTE.subtext,
        padding = (0, 0, 4, 0), tellwidth = false
    )

    ax = Axis(
        fig[3, 1];
        backgroundcolor = PALETTE.ocean,
        aspect = DataAspect(),
        limits = (e0, e1, n0, n1),
        xautolimitmargin = (0.0, 0.0),
        yautolimitmargin = (0.0, 0.0),
        xticks = (xtick_pos, xtick_lbl),
        yticks = (ytick_pos, ytick_lbl),
        xticklabelsize = 17.5,
        yticklabelsize = 17.5,
        xgridvisible = false,
        ygridvisible = false,
        topspinecolor = PALETTE.coast,
        bottomspinecolor = PALETTE.coast,
        leftspinecolor = PALETTE.coast,
        rightspinecolor = PALETTE.coast
    )

    # 1. Stepped pale bathymetric fill + uniform delicate isolines
    bathy_levels = [-4500.0, -3000.0, -2000.0, -1000.0, -500.0, -200.0, -150.0, -100.0, -50.0, 0.0]
    bathy_colors = [
        RGBf(0.80, 0.88, 0.945),  # < -3000 m
        RGBf(0.825, 0.90, 0.955), # -3000 to -2000 m
        RGBf(0.85, 0.915, 0.962), # -2000 to -1000 m
        RGBf(0.875, 0.932, 0.97), # -1000 to -500 m
        RGBf(0.90, 0.948, 0.978), # -500 to -200 m (shelf basins & channels)
        RGBf(0.92, 0.96, 0.985),  # -200 to -150 m
        RGBf(0.938, 0.972, 0.99), # -150 to -100 m
        RGBf(0.955, 0.982, 0.995),# -100 to -50 m (shallow banks)
        RGBf(0.97, 0.99, 0.998)   # -50 to 0 m (bank crests / Sable Island)
    ]
    contourf!(
        ax, data.es_grid, data.ns_grid, data.Z_utm;
        levels = bathy_levels,
        colormap = bathy_colors,
        extendlow = bathy_colors[1],
        extendhigh = :transparent
    )
    contour!(
        ax, data.es_grid, data.ns_grid, data.Z_utm;
        levels = [-3000.0, -2000.0, -1000.0, -500.0, -200.0, -100.0],
        color = PALETTE.iso,
        linewidth = 0.48
    )

    # 2. Subtle 2° geographic graticules
    for lo in -68.0:2.0:-56.0
        lats_g = range(41.0, 48.0; length = 60)
        pts_g = [utm20_xy(lo, la) for la in lats_g]
        lines!(ax, first.(pts_g), last.(pts_g); color = PALETTE.grat, linewidth = 0.5)
    end
    for la in 42.0:2.0:48.0
        lons_g = range(-69.0, -55.0; length = 80)
        pts_g = [utm20_xy(lo, la) for lo in lons_g]
        lines!(ax, first.(pts_g), last.(pts_g); color = PALETTE.grat, linewidth = 0.5)
    end

    # 3. Natural Earth 10m coastlines in UTM20
    for p in data.polys
        length(p.lons) >= 3 || continue
        lo = Float64.(p.lons)
        la = Float64.(p.lats)
        (maximum(lo) < -71.0 || minimum(lo) > -55.0 ||
         maximum(la) < 40.5 || minimum(la) > 49.0) && continue
        is_closed = (lo[1] == lo[end] && la[1] == la[end])
        if is_closed
            pts = [Point2f(utm20_xy(lo[k], la[k])...) for k in eachindex(lo)]
            poly!(ax, pts; color = PALETTE.land, strokecolor = PALETTE.coast, strokewidth = 0.78)
        else
            lo_c = vcat(lo, [-76.0, -76.0, lo[1]])
            la_c = vcat(la, [la[end], 54.0, la[1]])
            pts_c = [Point2f(utm20_xy(lo_c[k], la_c[k])...) for k in eachindex(lo_c)]
            poly!(ax, pts_c; color = PALETTE.land, strokewidth = 0)
            pts_l = [Point2f(utm20_xy(lo[k], la[k])...) for k in eachindex(lo)]
            lines!(ax, pts_l; color = PALETTE.coast, linewidth = 0.78)
        end
    end

    return (fig, ax)
end

function add_inset_and_decorations!(ax, data::MaritimesMapData)
    e0, e1 = data.e_lims
    n0, n1 = data.n_lims

    # Top-left orthographic globe inset over New Brunswick / Maine land corner
    draw_orthographic_globe_inset!(
        ax, e0 + 92.0, n1 - 90.0, 68.0, data.e_lims, data.n_lims;
        lon_c = -63.0, lat_c = 43.0,
        col_box = PALETTE.warm,
        col_rim = PALETTE.divline
    )

    # Minimalist North arrow (top right) & metric scale bar (bottom right)
    draw_north_arrow!(ax, e1 - 42.0, n1 - 74.0; col = PALETTE.text)
    draw_scale_bar!(ax, e1 - 154.0, n0 + 36.0; col = PALETTE.text)
    return nothing
end

# ---------------------------------------------------------------------------
# Shared layer builders: audited currents, management boundaries, landmarks
# ---------------------------------------------------------------------------

function build_maritimes_arrows()
    return CurrentArrowSpec[
        # === Cold, saltier subpolar & shelf-break flow ===
        # Deep Laurentian Channel inflow centered & parallel down 450 m trough
        CurrentArrowSpec(
            "Laurentian Channel inflow SE",
            [(-56.65, 45.08), (-57.18, 45.50), (-57.68, 45.90)],
            PALETTE.subpolar, 3.6, 17.5, 8.5
        ),
        CurrentArrowSpec(
            "Laurentian Channel inflow NW",
            [(-58.32, 46.38), (-58.92, 46.82)],
            PALETTE.subpolar, 3.2, 16.5, 8.0
        ),
        # Scotian Shelf Break current strictly along 500–1000 m slope (4 short segments)
        CurrentArrowSpec(
            "Scotian Shelf Break 1 (Banquereau)",
            [(-57.35, 44.20), (-58.35, 43.95)],
            PALETTE.subpolar, 3.7, 17.5, 8.5
        ),
        CurrentArrowSpec(
            "Scotian Shelf Break 2 (Gully to Sable)",
            [(-59.10, 43.72), (-60.10, 43.44)],
            PALETTE.subpolar, 3.7, 17.5, 8.5
        ),
        CurrentArrowSpec(
            "Scotian Shelf Break 3 (Western to Emerald)",
            [(-60.95, 43.22), (-62.05, 42.94)],
            PALETTE.subpolar, 3.6, 17.5, 8.5
        ),
        CurrentArrowSpec(
            "Scotian Shelf Break 4 (LaHave slope)",
            [(-62.95, 42.75), (-64.05, 42.65)],
            PALETTE.subpolar, 3.5, 17.0, 8.2
        ),
        CurrentArrowSpec(
            "Northeast Channel inflow",
            [(-64.85, 42.50), (-65.65, 42.25), (-66.25, 42.42)],
            PALETTE.subpolar, 3.4, 16.5, 8.0
        ),
        # Georges Bank southern slope & northern flank clockwise gyre
        CurrentArrowSpec(
            "Georges Bank slope SW",
            [(-65.30, 42.08), (-65.85, 41.68), (-66.25, 41.48)],
            PALETTE.subpolar, 3.2, 16.0, 7.8
        ),
        CurrentArrowSpec(
            "Georges Bank northern flank jet",
            [(-67.55, 41.94), (-66.80, 41.94)],
            PALETTE.subpolar, 2.9, 15.0, 7.2
        ),
        # Gulf of Maine interior cyclonic return branch
        CurrentArrowSpec(
            "Gulf of Maine cyclonic gyre",
            [(-67.45, 42.72), (-67.08, 43.35)],
            PALETTE.subpolar, 2.7, 14.5, 7.0
        ),

        # === Cold, fresher coastal & buoyancy-driven flow ===
        # Gulf of St. Lawrence / Magdalen Shallows outflow toward Cabot Strait
        CurrentArrowSpec(
            "Gulf of St. Lawrence outflow W",
            [(-62.75, 46.90), (-61.95, 46.98)],
            PALETTE.coastal, 2.8, 14.5, 7.0
        ),
        CurrentArrowSpec(
            "Gulf of St. Lawrence outflow E",
            [(-61.35, 46.62), (-60.65, 47.05)],
            PALETTE.coastal, 2.9, 15.0, 7.2
        ),
        # Cabot Strait outflow hugging eastern Sydney Bight (clear of Sydney Bight label)
        CurrentArrowSpec(
            "Cabot Strait & Sydney Bight outflow",
            [(-59.58, 46.92), (-59.30, 46.36), (-59.38, 45.88)],
            PALETTE.coastal, 3.4, 16.5, 8.0
        ),
        # Nova Scotia Current — 4 short tight inner-shelf coastal segments
        CurrentArrowSpec(
            "Nova Scotia Current 1 (Canso to Guysborough)",
            [(-60.38, 45.28), (-61.30, 44.98)],
            PALETTE.coastal, 3.4, 16.5, 8.0
        ),
        CurrentArrowSpec(
            "Nova Scotia Current 2 (Sheet Harbour to Halifax)",
            [(-61.95, 44.80), (-62.90, 44.50)],
            PALETTE.coastal, 3.4, 16.5, 8.0
        ),
        CurrentArrowSpec(
            "Nova Scotia Current 3 (Halifax to Liverpool)",
            [(-63.55, 44.24), (-64.35, 43.84)],
            PALETTE.coastal, 3.3, 16.0, 7.8
        ),
        CurrentArrowSpec(
            "Nova Scotia Current 4 (Shelburne to Cape Sable wrap)",
            [(-64.88, 43.56), (-65.45, 43.28), (-66.05, 43.35), (-66.35, 43.68)],
            PALETTE.coastal, 3.1, 15.5, 7.5
        ),
        # Bay of Fundy counter-clockwise circulation (short arrows in deep troughs)
        CurrentArrowSpec(
            "Bay of Fundy NS inflow",
            [(-66.58, 44.18), (-66.18, 44.60), (-65.72, 44.88)],
            PALETTE.coastal, 2.6, 13.5, 6.5
        ),
        CurrentArrowSpec(
            "Bay of Fundy NB outflow",
            [(-65.90, 45.00), (-66.32, 44.74), (-66.62, 44.48)],
            PALETTE.coastal, 2.6, 13.5, 6.5
        ),
        # Eastern Maine Coastal Current
        CurrentArrowSpec(
            "Eastern Maine Coastal Current",
            [(-67.15, 44.22), (-67.62, 43.96)],
            PALETTE.coastal, 2.8, 14.5, 7.0
        ),

        # === Topographic bank (clockwise) & basin (counter-clockwise) gyres ===
        # Smooth, short elliptical arcs (Hannah et al. 2001; Loder et al. 1998)
        CurrentArrowSpec(
            "Browns Bank gyre N (CW)",
            elliptical_arc_pts(-65.65, 42.68, 0.45, 0.24, 150, 35; tilt_deg = 12),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Browns Bank gyre S (CW)",
            elliptical_arc_pts(-65.65, 42.68, 0.45, 0.24, -30, -145; tilt_deg = 12),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Sable-Western Bank gyre NW (CW)",
            elliptical_arc_pts(-60.52, 43.82, 0.96, 0.34, 165, 100; tilt_deg = 12),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Sable-Western Bank gyre NE (CW)",
            elliptical_arc_pts(-60.52, 43.82, 0.96, 0.34, 72, 8; tilt_deg = 12),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Sable-Western Bank gyre S (CW)",
            elliptical_arc_pts(-60.52, 43.82, 0.96, 0.34, -35, -115; tilt_deg = 12),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Banquereau Bank gyre N (CW)",
            elliptical_arc_pts(-58.32, 44.58, 0.64, 0.29, 145, 65; tilt_deg = 8),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Banquereau Bank gyre E (CW)",
            elliptical_arc_pts(-58.32, 44.58, 0.64, 0.29, 38, -28; tilt_deg = 8),
            PALETTE.coastal, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Scotian Gulf inflow",
            [(-63.16, 43.02), (-63.22, 43.40)],
            PALETTE.subpolar, 2.0, 9.8, 4.8
        ),
        CurrentArrowSpec(
            "Emerald Basin gyre E-N (CCW)",
            elliptical_arc_pts(-62.78, 43.95, 0.48, 0.31, -25, 85; tilt_deg = 14),
            PALETTE.subpolar, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "Emerald Basin gyre W-S (CCW)",
            elliptical_arc_pts(-62.78, 43.95, 0.48, 0.31, 155, 265; tilt_deg = 14),
            PALETTE.subpolar, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "LaHave Basin gyre N-W (CCW)",
            elliptical_arc_pts(-63.88, 43.58, 0.42, 0.28, 60, 170; tilt_deg = 10),
            PALETTE.subpolar, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "LaHave Basin gyre S-E (CCW)",
            elliptical_arc_pts(-63.88, 43.58, 0.42, 0.28, 240, 350; tilt_deg = 10),
            PALETTE.subpolar, 1.9, 9.5, 4.6
        ),
        CurrentArrowSpec(
            "The Gully canyon inflow",
            [(-58.88, 43.70), (-59.04, 44.00)],
            PALETTE.subpolar, 1.9, 9.5, 4.6
        ),

        # === Episodic Gulf Stream Warm-Core Rings (CW) & Warm Slope Intrusions ===
        # True conformal near-circular clockwise mesoscale eddies (~90-110 km) in
        # the deep Slope Sea (> 2000 m), driving warm slope-water intrusions up
        # the Scotian Gulf, The Gully, and Northeast Channel.
        CurrentArrowSpec(
            "Warm-Core Ring W arc 1 (CW)",
            conformal_ring_pts(-62.45, 42.18, 0.34, 155, 55; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring W arc 2 (CW)",
            conformal_ring_pts(-62.45, 42.18, 0.34, 30, -70; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring W arc 3 (CW)",
            conformal_ring_pts(-62.45, 42.18, 0.34, -95, -195; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        # Episodic warm intrusion peeling tangentially up the Scotian Gulf -> Emerald/LaHave
        CurrentArrowSpec(
            "Scotian Gulf warm intrusion",
            [(-62.88, 42.48), (-62.98, 42.96), (-62.98, 43.36)],
            PALETTE.warm, 2.0, 10.0, 4.8, :dash
        ),
        # Warm-Core Ring E off Sable/Gully deep slope (~58.45°W, 43.20°N)
        CurrentArrowSpec(
            "Warm-Core Ring E arc 1 (CW)",
            conformal_ring_pts(-58.45, 43.20, 0.34, 155, 55; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring E arc 2 (CW)",
            conformal_ring_pts(-58.45, 43.20, 0.34, 30, -70; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring E arc 3 (CW)",
            conformal_ring_pts(-58.45, 43.20, 0.34, -95, -195; aspect = 1.06, tilt_deg = 12),
            PALETTE.warm, 1.9, 9.5, 4.6, :dash
        ),
        # Episodic warm slope intrusion peeling tangentially up The Gully
        CurrentArrowSpec(
            "The Gully warm intrusion",
            [(-58.72, 43.52), (-58.88, 43.92)],
            PALETTE.warm, 2.0, 10.0, 4.8, :dash
        ),
        # Episodic warm slope intrusion into Northeast Channel / Gulf of Maine
        CurrentArrowSpec(
            "Northeast Channel warm intrusion",
            [(-65.40, 41.70), (-65.75, 42.04), (-66.18, 42.26)],
            PALETTE.warm, 2.0, 10.0, 4.8, :dash
        )
    ]
end

function draw_maritimes_currents!(ax, data::MaritimesMapData; label::AbstractString = "")
    # Subtle translucent warm-core eddy center tints beneath ring arrows
    draw_warm_core_tint_utm!(ax, -62.45, 42.18, 0.34, PALETTE.warm; aspect = 1.06, tilt_deg = 12)
    draw_warm_core_tint_utm!(ax, -58.45, 43.20, 0.34, PALETTE.warm; aspect = 1.06, tilt_deg = 12)

    arrows = build_maritimes_arrows()
    violations = String[]
    for spec in arrows
        draw_and_audit_arrow_utm!(
            ax, spec, data.b_lon, data.b_lat, data.b_z, data.is_on_land, violations
        )
    end
    if !isempty(violations)
        error(
            "Land/shoal collision detected in $(length(violations)) arrow(s):\n  - " *
            join(violations, "\n  - ")
        )
    end
    isempty(label) || println("$(label) audit passed: all $(length(arrows)) arrows strictly offshore.")
    return nothing
end

"""
    draw_jurisdictional_borders!(ax)

Draw the two primary regional boundaries on every Maritimes map:
  1. DFO Maritimes / Gulf Region marine boundary across Cabot Strait
     (Cape North -> St. Paul Island -> 47°50'N, 60°00'W; NAFO 4T/4Vn).
  2. International US–Canada border: Natural Earth 50m Maine–New Brunswick land
     border joined seamlessly to the 1984 ICJ Hague Line (Points A–D) across
     Grand Manan Channel, the Gulf of Maine, and Georges Bank.
"""
function draw_jurisdictional_borders!(
    ax;
    admin_geojson::AbstractString = "TethysDrift/scripts/cache/ne_50m_admin_0_boundaries.geojson"
)
    # 1. Maritimes / Gulf Region marine boundary (cfanorth.dat / NAFO 4T–4Vn)
    gulf_line = [
        (-60.415849, 47.037901),
        (-60.349730, 47.166390),
        (-60.294440, 47.273610),
        (-60.266667, 47.358333),
        (-60.000000, 47.833330)
    ]
    pts_gulf = [utm20_xy(p[1], p[2]) for p in gulf_line]
    lines!(
        ax, first.(pts_gulf), last.(pts_gulf);
        color = PALETTE.divline, linewidth = 2.1, linestyle = :dash
    )

    # 2a. US–Canada land border (Maine–New Brunswick) from Natural Earth 50m
    if isfile(admin_geojson)
        fc = JSON3.read(read(admin_geojson, String))
        for feat in fc[:features]
            geom = feat[:geometry]
            gtype = String(geom[:type])
            segs = gtype == "LineString" ? [geom[:coordinates]] :
                   gtype == "MultiLineString" ? geom[:coordinates] : Any[]
            for seg in segs
                length(seg) < 2 && continue
                lons = [Float64(pt[1]) for pt in seg]
                lats = [Float64(pt[2]) for pt in seg]
                (maximum(lons) < -70.0 || minimum(lons) > -65.0 ||
                 maximum(lats) < 44.0 || minimum(lats) > 49.0) && continue
                pts = [utm20_xy(lons[k], lats[k]) for k in eachindex(lons)]
                lines!(
                    ax, first.(pts), last.(pts);
                    color = PALETTE.border, linewidth = 1.9, linestyle = :dashdot
                )
            end
        end
    end

    # 2b. US–Canada maritime boundary: Passamaquoddy Bay -> 1984 ICJ Hague Line (Points A–D)
    hague_line = [
        (-67.1012, 45.1088),   # St. Croix River mouth
        (-67.1012, 44.9102),   # Passamaquoddy Bay
        (-66.9784, 44.8402),   # Campobello / Eastport
        (-66.9432, 44.7494),   # Grand Manan Channel
        (-67.2794, 44.1867),   # ICJ Point A (44°11'12"N, 67°16'46"W)
        (-67.7431, 42.8872),   # ICJ Point B (42°53'14"N, 67°44'35"W)
        (-67.4681, 42.5189),   # ICJ Point C (42°31'08"N, 67°28'05"W)
        (-65.6997, 40.4514)    # ICJ Point D (40°27'05"N, 65°41'59"W)
    ]
    pts_hague = [utm20_xy(p[1], p[2]) for p in hague_line]
    lines!(
        ax, first.(pts_hague), last.(pts_hague);
        color = PALETTE.border, linewidth = 1.9, linestyle = :dashdot
    )
    return nothing
end

function draw_maritimes_area_boundaries!(ax; consolidated::Bool = false)
    # 1. NENS / SENS boundary along 46°00'N from Scatarie Island to Laurentian Channel
    line_nens_sens = [(-59.85, 46.0), (-57.79873, 46.0)]
    pts_ns = [utm20_xy(p[1], p[2]) for p in line_nens_sens]
    lines!(
        ax, first.(pts_ns), last.(pts_ns);
        color = PALETTE.divline, linewidth = 2.0, linestyle = :dash
    )

    # 2. SENS / CFA 4X boundary (Pennant Point -> 44.3329°N, 63.33333°W -> south along 63°20'W)
    line_sens_4x = [
        (-63.56, 44.56), (-63.33333, 44.3329), (-63.33333, 43.60917),
        (-63.33333, 42.15)
    ]
    pts_4x = [utm20_xy(p[1], p[2]) for p in line_sens_4x]
    lines!(
        ax, first.(pts_4x), last.(pts_4x);
        color = PALETTE.divline, linewidth = 2.0, linestyle = :dash
    )

    # 3. Internal SENS (CFA 23 / CFA 24) dividing line (Fourchu Head SSE across Canso & Sable)
    line_cfa23_24 = [(-60.27, 45.72), (-59.45, 43.32)]
    pts_2324 = [utm20_xy(p[1], p[2]) for p in line_cfa23_24]
    lines!(
        ax, first.(pts_2324), last.(pts_2324);
        color = RGBAf(0.32, 0.37, 0.43, 0.85), linewidth = 1.4, linestyle = :dot
    )

    # Prominent management area designations
    lbl(lo, la) = utm20_xy(lo, la)
    nens_pos = consolidated ? (-58.42, 47.08) : (-58.45, 46.76)
    sens_pos = consolidated ? (-59.25, 42.98) : (-59.35, 43.05)
    text!(ax, lbl(nens_pos...)...; text = "NENS", fontsize = 24.0, font = :bold, color = PALETTE.text, align = (:center, :center))
    text!(ax, lbl(sens_pos...)...; text = "SENS", fontsize = 24.0, font = :bold, color = PALETTE.text, align = (:center, :center))
    text!(ax, lbl(-64.20, 42.22)...; text = "CFA 4X", fontsize = 23.5, font = :bold, color = PALETTE.text, align = (:center, :center))
    return nothing
end

"""
    draw_maritimes_landmarks!(ax; full = false, with_currents = false)

Render dark-grey landmarks at 80% typography scale, positioned strictly offshore
(except `Nova Scotia` when `full = true`) with zero coastline or arrow overlap.
"""
function draw_maritimes_landmarks!(
    ax;
    full::Bool = false,
    with_currents::Bool = false
)
    lbl(lo, la) = utm20_xy(lo, la)
    col_l = PALETTE.landmark

    # Core regional & marine water-body labels (80% size, dark grey, strictly off land)
    text!(ax, lbl(-62.95, 47.25)...; text = "Gulf of\nSt. Lawrence", fontsize = 16.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-59.35, 47.30)...; text = "Cabot\nStrait", fontsize = 15.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-59.72, 46.52)...; text = "Sydney\nBight", fontsize = 14.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-57.95, 46.20)...; text = "Laurentian\nChannel", fontsize = 14.4, color = col_l, align = (:center, :center))
    fundy_pos = with_currents ? (-65.44, 45.16) : (-65.50, 45.08)
    text!(ax, lbl(fundy_pos...)...; text = "Bay of\nFundy", fontsize = 15.2, color = col_l, align = (:center, :center))
    text!(ax, lbl(-59.25, 42.38)...; text = "Atlantic Ocean", fontsize = 18.8, font = :italic, color = col_l, align = (:center, :center))

    # Core shelf banks, basins, and channels
    text!(ax, lbl(-58.32, 44.58)...; text = "Banquereau\nBank", fontsize = 14.2, color = col_l, align = (:center, :center))
    gully_pos = with_currents ? (-59.06, 44.24) : (-58.98, 43.90)
    text!(ax, lbl(gully_pos...)...; text = with_currents ? "The Gully" : "The\nGully", fontsize = 13.2, color = col_l, align = (:center, :center))
    sable_pos = with_currents ? (-60.58, 43.80) : (-60.35, 43.68)
    text!(ax, lbl(sable_pos...)...; text = "Sable Island\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-62.78, 43.95)...; text = "Emerald\nBasin", fontsize = 14.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-63.88, 43.58)...; text = "LaHave\nBasin", fontsize = 14.0, color = col_l, align = (:center, :center))
    text!(ax, lbl(-65.65, 42.68)...; text = "Browns\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
    ne_pos = with_currents ? (-65.02, 41.68) : (-65.95, 42.02)
    ne_align = with_currents ? (:left, :center) : (:center, :center)
    text!(ax, lbl(ne_pos...)...; text = "Northeast\nChannel", fontsize = 13.6, color = col_l, align = ne_align)
    text!(ax, lbl(-67.20, 41.60)...; text = "Georges\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))

    if full
        text!(ax, lbl(-63.15, 45.18)...; text = "Nova\nScotia", fontsize = 16.8, color = col_l, align = (:center, :center))
        canso_pos = with_currents ? (-60.62, 44.92) : (-60.62, 45.06)
        text!(ax, lbl(canso_pos...)...; text = "Canso\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
        text!(ax, lbl(-58.95, 45.45)...; text = "Misaine\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
        west_pos = with_currents ? (-61.62, 43.42) : (-61.55, 43.45)
        text!(ax, lbl(west_pos...)...; text = "Western\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
        em_bank_pos = with_currents ? (-62.42, 43.18) : (-62.45, 43.05)
        text!(ax, lbl(em_bank_pos...)...; text = "Emerald\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
        lh_bank_pos = with_currents ? (-64.08, 42.94) : (-64.02, 42.90)
        text!(ax, lbl(lh_bank_pos...)...; text = "LaHave\nBank", fontsize = 14.0, color = col_l, align = (:center, :center))
        text!(ax, lbl(-64.95, 43.16)...; text = "Roseway\nBasin", fontsize = 14.0, color = col_l, align = (:center, :center))
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Figure 1: Regional Currents + Key Reference Landmarks
# ---------------------------------------------------------------------------

function render_maritimes_currents_figure(
    data::MaritimesMapData,
    out_png::AbstractString = "TethysDrift/docs/maritimes_circulation_landmarks.png"
)
    fig, ax = create_maritimes_basemap(
        data;
        title = "Ocean Circulation of the Scotian Shelf and Maritimes",
        subtitle = "UTM Zone 20N (WGS84, 63°W)  •  Isobaths: 100, 200, 500, 1000, 2000, 3000 m",
        fig_size = (1280, 990)
    )

    draw_jurisdictional_borders!(ax)
    draw_maritimes_currents!(ax, data; label = "Maritimes Fig 1")
    draw_maritimes_landmarks!(ax; full = false, with_currents = true)

    # Colored current name annotations
    lbl(lo, la) = utm20_xy(lo, la)
    text!(ax, lbl(-61.18, 44.62)...; text = "Nova Scotia Current", fontsize = 16.5, font = :bold_italic, color = PALETTE.coastal, rotation = 0.34, align = (:center, :center))
    text!(ax, lbl(-61.12, 42.74)...; text = "Shelf-Break Current", fontsize = 17.0, font = :bold_italic, color = PALETTE.subpolar, rotation = 0.28, align = (:center, :center))

    add_inset_and_decorations!(ax, data)

    leg_entries = [
        LineElement(color = PALETTE.subpolar, linewidth = 4.4),
        LineElement(color = PALETTE.coastal, linewidth = 3.6),
        LineElement(color = PALETTE.warm, linewidth = 2.4, linestyle = :dash),
        LineElement(color = PALETTE.divline, linewidth = 2.1, linestyle = :dash),
        LineElement(color = PALETTE.border, linewidth = 2.0, linestyle = :dashdot)
    ]
    leg_labels = [
        "Cold, saltier subpolar & shelf-break flow",
        "Cold, fresher coastal & bank-gyre flow",
        "Episodic Gulf Stream rings & warm intrusions",
        "Maritimes / Gulf Region boundary (Cabot Strait)",
        "US–Canada border (Hague Line)"
    ]
    Legend(
        fig[4, 1], leg_entries, leg_labels;
        orientation = :horizontal,
        nbanks = 2,
        tellwidth = false,
        framecolor = RGBAf(0.40, 0.45, 0.51, 0.40),
        backgroundcolor = RGBf(0.985, 0.99, 0.995),
        labelsize = 13.8,
        patchsize = (28, 11),
        padding = (12, 12, 6, 6),
        colgap = 18,
        rowgap = 5
    )
    rowgap!(fig.layout, 4)

    mkpath(dirname(out_png))
    save(out_png, fig; px_per_unit = 2.0)
    println("Saved Maritimes circulation figure -> $(out_png)")
    return out_png
end

# ---------------------------------------------------------------------------
# Figure 2: Full Scotian Shelf Landmarks + CFA Management Dividing Lines
# ---------------------------------------------------------------------------

function render_maritimes_areas_figure(
    data::MaritimesMapData,
    out_png::AbstractString = "TethysDrift/docs/maritimes_landmarks_areas.png"
)
    fig, ax = create_maritimes_basemap(
        data;
        title = "Scotian Shelf Bathymetric Features and Management Areas",
        subtitle = "UTM Zone 20N (WGS84, 63°W)  •  Isobaths: 100, 200, 500, 1000, 2000, 3000 m",
        fig_size = (1280, 960)
    )

    draw_jurisdictional_borders!(ax)
    draw_maritimes_area_boundaries!(ax; consolidated = false)
    draw_maritimes_landmarks!(ax; full = true, with_currents = false)
    add_inset_and_decorations!(ax, data)

    leg_entries = [
        LineElement(color = PALETTE.divline, linewidth = 2.2, linestyle = :dash),
        LineElement(color = RGBAf(0.32, 0.37, 0.43, 0.85), linewidth = 1.8, linestyle = :dot),
        LineElement(color = PALETTE.border, linewidth = 2.0, linestyle = :dashdot)
    ]
    leg_labels = [
        "Regional / CFA boundary (Gulf / NENS / SENS / 4X)",
        "Internal SENS boundary (CFA 23 / CFA 24)",
        "US–Canada border (Hague Line)"
    ]
    Legend(
        fig[4, 1], leg_entries, leg_labels;
        orientation = :horizontal,
        nbanks = 1,
        tellwidth = false,
        framecolor = RGBAf(0.40, 0.45, 0.51, 0.40),
        backgroundcolor = RGBf(0.985, 0.99, 0.995),
        labelsize = 14.0,
        patchsize = (28, 11),
        padding = (12, 12, 6, 6),
        colgap = 18
    )
    rowgap!(fig.layout, 4)

    mkpath(dirname(out_png))
    save(out_png, fig; px_per_unit = 2.0)
    println("Saved Maritimes landmarks & areas figure -> $(out_png)")
    return out_png
end

# ---------------------------------------------------------------------------
# Figure 3: Consolidated Regional Circulation, Landmarks & Management Areas
# ---------------------------------------------------------------------------

function render_maritimes_consolidated_figure(
    data::MaritimesMapData,
    out_png::AbstractString = "TethysDrift/docs/maritimes_consolidated_circulation_areas.png"
)
    fig, ax = create_maritimes_basemap(
        data;
        title = "Scotian Shelf Circulation, Bathymetric Features, and Management Areas",
        subtitle = "UTM Zone 20N (WGS84, 63°W)  •  Isobaths: 100, 200, 500, 1000, 2000, 3000 m",
        fig_size = (1280, 1010)
    )

    draw_jurisdictional_borders!(ax)
    draw_maritimes_area_boundaries!(ax; consolidated = true)
    draw_maritimes_currents!(ax, data; label = "Maritimes Fig 3")
    draw_maritimes_landmarks!(ax; full = true, with_currents = true)
    add_inset_and_decorations!(ax, data)

    leg_entries = [
        LineElement(color = PALETTE.subpolar, linewidth = 4.4),
        LineElement(color = PALETTE.coastal, linewidth = 3.6),
        LineElement(color = PALETTE.warm, linewidth = 2.4, linestyle = :dash),
        LineElement(color = PALETTE.divline, linewidth = 2.1, linestyle = :dash),
        LineElement(color = RGBAf(0.32, 0.37, 0.43, 0.85), linewidth = 1.8, linestyle = :dot),
        LineElement(color = PALETTE.border, linewidth = 2.0, linestyle = :dashdot)
    ]
    leg_labels = [
        "Cold, saltier subpolar & shelf-break flow",
        "Cold, fresher coastal & bank-gyre flow",
        "Episodic Gulf Stream rings & warm intrusions",
        "Regional / CFA boundary (Gulf / NENS / SENS / 4X)",
        "Internal SENS boundary (CFA 23 / CFA 24)",
        "US–Canada border (Hague Line)"
    ]
    Legend(
        fig[4, 1], leg_entries, leg_labels;
        orientation = :horizontal,
        nbanks = 2,
        tellwidth = false,
        framecolor = RGBAf(0.40, 0.45, 0.51, 0.40),
        backgroundcolor = RGBf(0.985, 0.99, 0.995),
        labelsize = 13.4,
        patchsize = (26, 11),
        padding = (10, 10, 6, 6),
        colgap = 16,
        rowgap = 5
    )
    rowgap!(fig.layout, 4)

    mkpath(dirname(out_png))
    save(out_png, fig; px_per_unit = 2.0)
    println("Saved Maritimes consolidated figure -> $(out_png)")
    return out_png
end

# ---------------------------------------------------------------------------
# Entrypoint
# ---------------------------------------------------------------------------

function main()
    data = load_maritimes_data()
    render_maritimes_currents_figure(data)
    render_maritimes_areas_figure(data)
    render_maritimes_consolidated_figure(data)
    return nothing
end

main()

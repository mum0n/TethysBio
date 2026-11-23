"""
    plot_nw_atlantic_currents.jl

Render a minimalist, publication-quality Northwest Atlantic and Maritimes ocean
circulation map (37°N–53°N, 71°W–43°W) in a true curved-neatline Lambert
Conformal Conic projection using Natural Earth 10m coastlines and ETOPO
bathymetry. Every current path is topographically steered along controlling
bathymetric isobaths and programmatically audited against both bathymetry and
coastline polygons to ensure zero land crossings.

Run from the workspace root:
    julia --project=TethysDrift TethysDrift/scripts/plot_nw_atlantic_currents.jl
"""

using CairoMakie
using JSON3
using NCDatasets
using Tethys

# ---------------------------------------------------------------------------
# Lambert Conformal Conic (LCC) projection — standard parallels 41°N & 49°N
# ---------------------------------------------------------------------------

struct LCCProjection
    phi1::Float64
    phi2::Float64
    phi0::Float64
    lam0::Float64
    n::Float64
    F::Float64
    rho0::Float64
    scale::Float64
end

"""
    LCCProjection(; lat1 = 41.0, lat2 = 49.0, lat0 = 45.0, lon0 = -57.0)

Construct a spherical Lambert Conformal Conic projection scaled to conformal
degrees (`180 / π` per radian) centered on the Northwest Atlantic and Maritimes.
"""
function LCCProjection(;
    lat1::Real = 41.0,
    lat2::Real = 49.0,
    lat0::Real = 45.0,
    lon0::Real = -57.0
)
    p1 = deg2rad(Float64(lat1))
    p2 = deg2rad(Float64(lat2))
    p0 = deg2rad(Float64(lat0))
    l0 = deg2rad(Float64(lon0))
    n = log(cos(p1) / cos(p2)) /
        log(tan(pi / 4 + p2 / 2) / tan(pi / 4 + p1 / 2))
    F = cos(p1) * (tan(pi / 4 + p1 / 2))^n / n
    rho0 = F / (tan(pi / 4 + p0 / 2))^n
    return LCCProjection(p1, p2, p0, l0, n, F, rho0, 180.0 / pi)
end

const PROJ = LCCProjection()

@inline function proj_xy(lon::Real, lat::Real, p::LCCProjection = PROJ)
    phi = deg2rad(Float64(lat))
    lam = deg2rad(Float64(lon))
    rho = p.F / (tan(pi / 4 + phi / 2))^p.n
    theta = p.n * (lam - p.lam0)
    x = p.scale * rho * sin(theta)
    y = p.scale * (p.rho0 - rho * cos(theta))
    return (x, y)
end

@inline function inv_xy(x::Real, y::Real, p::LCCProjection = PROJ)
    xr = Float64(x) / p.scale
    yr = p.rho0 - Float64(y) / p.scale
    rho = sign(p.n) * hypot(xr, yr)
    theta = atan(xr, yr)
    lam = p.lam0 + theta / p.n
    phi = 2.0 * atan((p.F / rho)^(1.0 / p.n)) - pi / 2
    return (rad2deg(lam), rad2deg(phi))
end

# ---------------------------------------------------------------------------
# Bathymetry interpolation, LCC regridding, and land-collision audit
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

"""
    regrid_bathymetry_lcc(b_lon, b_lat, b_z, xs, ys, lon_lims, lat_lims) -> Matrix{Float64}

Evaluate regular `(lon, lat)` bathymetry onto a uniform LCC grid, masking cells
outside the geographic sector `(lon_lims, lat_lims)` to `NaN`.
"""
function regrid_bathymetry_lcc(
    b_lon::Vector{Float64},
    b_lat::Vector{Float64},
    b_z::Matrix{Float64},
    xs::AbstractVector{Float64},
    ys::AbstractVector{Float64},
    lon_lims::Tuple{Float64, Float64},
    lat_lims::Tuple{Float64, Float64}
)
    nx, ny = length(xs), length(ys)
    Z = fill(NaN, nx, ny)
    for j in 1:ny
        y = ys[j]
        for i in 1:nx
            lo, la = inv_xy(xs[i], y)
            if lon_lims[1] <= lo <= lon_lims[2] && lat_lims[1] <= la <= lat_lims[2]
                Z[i, j] = interp_etopo(b_lon, b_lat, b_z, lo, la)
            end
        end
    end
    return Z
end

"""
    point_in_polygon(px, py, xs, ys) -> Bool

Ray-casting point-in-polygon test in `(lon, lat)` coordinates.
"""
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
    closed_polys = Tuple{Vector{Float64}, Vector{Float64}, Float64, Float64, Float64, Float64}[]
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
# Smooth spline & curved-arrow helpers with mandatory land/bathymetry audit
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
    xs = Float64[]
    ys = Float64[]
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
    head_len::Float64
    head_w::Float64
    draw_head::Bool
    linestyle::Symbol
end
CurrentArrowSpec(name, pts, color, lw, head_len, head_w, draw_head) =
    CurrentArrowSpec(name, pts, color, lw, head_len, head_w, draw_head, :solid)

"""
    conformal_ring_pts(lon_c, lat_c, r_lat, deg_start, deg_end; aspect = 1.08, tilt_deg = 12.0, n_pts = 9)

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
    aspect::Real = 1.08,
    tilt_deg::Real = 12.0,
    n_pts::Int = 9
)
    r_lon = Float64(aspect) * Float64(r_lat) / cosd(Float64(lat_c))
    return elliptical_arc_pts(
        lon_c, lat_c, r_lon, r_lat, deg_start, deg_end;
        tilt_deg = tilt_deg, n_pts = n_pts
    )
end

function draw_warm_core_tint!(
    ax,
    lon_c::Real,
    lat_c::Real,
    r_lat::Real,
    col_warm::RGBf;
    aspect::Real = 1.08,
    tilt_deg::Real = 12.0
)
    ring_geo = conformal_ring_pts(
        lon_c, lat_c, r_lat, 0, 360;
        aspect = aspect, tilt_deg = tilt_deg, n_pts = 64
    )
    pts = [Point2f(proj_xy(p[1], p[2])...) for p in ring_geo]
    poly!(ax, pts; color = RGBAf(col_warm.r, col_warm.g, col_warm.b, 0.10), strokewidth = 0)
    return nothing
end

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

function draw_and_audit_arrow!(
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
        xs[k], ys[k] = proj_xy(lons[k], lats[k])
    end

    # Audit every shaft sample against land polygons and ETOPO depth (< -15 m)
    min_z = Inf
    max_z = -Inf
    for k in 1:n
        lo, la = lons[k], lats[k]
        z = interp_etopo(b_lon, b_lat, b_z, lo, la)
        isnan(z) || (min_z = min(min_z, z); max_z = max(max_z, z))
        if is_on_land(lo, la) || (!isnan(z) && z > -15.0)
            push!(
                violations,
                "$(spec.name): shaft hits land/shoal at ($(round(lo; digits=2)), $(round(la; digits=2))), z=$(round(z; digits=1)) m"
            )
            break
        end
    end

    if !spec.draw_head
        lines!(
            ax, xs, ys;
            color = spec.color, linewidth = spec.lw,
            linestyle = spec.linestyle, linecap = :round
        )
        return (min_z, max_z)
    end

    x_tip, y_tip = xs[end], ys[end]
    k_ref = max(1, n - 3)
    dx = x_tip - xs[k_ref]
    dy = y_tip - ys[k_ref]
    mag = hypot(dx, dy)
    mag < 1e-9 && return (min_z, max_z)
    ux, uy = dx / mag, dy / mag
    nx, ny = -uy, ux

    trim_dist = 0.65 * spec.head_len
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

    bx = x_tip - spec.head_len * ux
    by = y_tip - spec.head_len * uy
    mx = x_tip - 0.80 * spec.head_len * ux
    my = y_tip - 0.80 * spec.head_len * uy
    head_xy = [
        (x_tip, y_tip),
        (bx + spec.head_w * nx, by + spec.head_w * ny),
        (mx, my),
        (bx - spec.head_w * nx, by - spec.head_w * ny)
    ]
    for (hx, hy) in head_xy
        hlo, hla = inv_xy(hx, hy)
        hz = interp_etopo(b_lon, b_lat, b_z, hlo, hla)
        if is_on_land(hlo, hla) || (!isnan(hz) && hz > -10.0)
            push!(
                violations,
                "$(spec.name): arrowhead hits land/shoal at ($(round(hlo; digits=2)), $(round(hla; digits=2))), z=$(round(hz; digits=1)) m"
            )
            break
        end
    end

    head_pts = [Point2f(p[1], p[2]) for p in vcat(head_xy, [head_xy[1]])]
    poly!(ax, head_pts; color = spec.color, strokewidth = 0)
    return (min_z, max_z)
end

# ---------------------------------------------------------------------------
# Curved conic neatline & outer clipping mask helpers
# ---------------------------------------------------------------------------

function build_conic_sector_boundary(
    lon_lims::Tuple{Float64, Float64},
    lat_lims::Tuple{Float64, Float64};
    n_arc::Int = 140,
    n_mer::Int = 80
)
    lo0, lo1 = lon_lims
    la0, la1 = lat_lims
    pts = Tuple{Float64, Float64}[]
    # Bottom arc (lat = la0, lon: lo0 -> lo1)
    for lo in range(lo0, lo1; length = n_arc)
        push!(pts, proj_xy(lo, la0))
    end
    # Right meridian (lon = lo1, lat: la0 -> la1)
    for la in range(la0, la1; length = n_mer)[2:end]
        push!(pts, proj_xy(lo1, la))
    end
    # Top arc (lat = la1, lon: lo1 -> lo0)
    for lo in range(lo1, lo0; length = n_arc)[2:end]
        push!(pts, proj_xy(lo, la1))
    end
    # Left meridian (lon = lo0, lat: la1 -> la0)
    for la in range(la1, la0; length = n_mer)[2:end]
        push!(pts, proj_xy(lo0, la))
    end
    return pts
end

"""
    draw_outer_white_mask!(ax, sector_pts, pad_box)

Draw an opaque white polygon covering `pad_box` with a crisp hole matching
`sector_pts`, masking coastlines, contours, and graticules outside the curved
Lambert Conformal Conic map neatline.
"""
function draw_outer_white_mask!(ax, sector_pts, pad_box)
    x0, x1, y0, y1 = pad_box
    outer = Point2f[
        Point2f(x0, y0), Point2f(x1, y0), Point2f(x1, y1),
        Point2f(x0, y1), Point2f(x0, y0)
    ]
    # Reverse sector winding for polygon hole
    inner = [Point2f(p[1], p[2]) for p in reverse(sector_pts)]
    poly!(ax, Makie.Polygon(outer, [inner]); color = :white, strokewidth = 0)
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

"""
    clip_ring_front_hemisphere(ring, lon_c, lat_c) -> Vector{Tuple{Float64, Float64}}

Clip a geographic `(lon, lat)` polygon ring to the visible front hemisphere
(`z >= 0`) of an orthographic globe centered at `(lon_c, lat_c)`, connecting
horizon exit/entry crossings smoothly along the circular limb.
"""
function clip_ring_front_hemisphere(ring, lon_c::Float64, lat_c::Float64)
    n = length(ring)
    n < 3 && return Tuple{Float64, Float64}[]
    pts3 = [ortho_xyz(ring[k][1], ring[k][2], lon_c, lat_c) for k in 1:n]
    any(p -> p[3] > 0.02, pts3) || return Tuple{Float64, Float64}[]

    # Sutherland-Hodgman clip against z >= 0 with limb normalization
    out = Tuple{Float64, Float64, Bool}[]  # (x, y, is_limb)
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
            if m > 1e-9
                push!(out, (ix / m, iy / m, true))
            end
            push!(out, (b[1], b[2], false))
        end
    end
    length(out) < 3 && return Tuple{Float64, Float64}[]

    # Densify limb-to-limb jumps along the shorter circular horizon arc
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
    draw_orthographic_globe_inset!(ax, cx, cy, R, lon_lims, lat_lims; ...)

Render a minimalist orthographic globe locator inset centered at `(cx, cy)` with
radius `R` in LCC map coordinates, showing North America and the North Atlantic
with the curved study-domain boundary highlighted.
"""
function draw_orthographic_globe_inset!(
    ax,
    cx::Float64,
    cy::Float64,
    R::Float64,
    lon_lims::Tuple{Float64, Float64},
    lat_lims::Tuple{Float64, Float64};
    lon_c::Float64 = -62.0,
    lat_c::Float64 = 42.0,
    geojson_path::AbstractString = "TethysDrift/scripts/cache/ne_110m_land.geojson",
    col_globe_ocean = RGBf(0.84, 0.91, 0.96),
    col_globe_land  = RGBf(0.95, 0.935, 0.90),
    col_globe_coast = RGBf(0.42, 0.48, 0.54),
    col_globe_grat  = RGBAf(0.35, 0.46, 0.56, 0.25),
    col_box         = RGBf(0.76, 0.33, 0.27),
    col_rim         = RGBf(0.28, 0.33, 0.39)
)
    # Subtle white halo ring + circular ocean sphere
    thetas = range(0.0, 2pi; length = 160)
    halo_pts = [Point2f(cx + (R + 0.08) * cos(t), cy + (R + 0.08) * sin(t)) for t in thetas]
    poly!(ax, halo_pts; color = RGBAf(1.0, 1.0, 1.0, 0.92), strokewidth = 0)
    disk_pts = [Point2f(cx + R * cos(t), cy + R * sin(t)) for t in thetas]
    poly!(ax, disk_pts; color = col_globe_ocean, strokewidth = 0)

    # Subtle 30° spherical graticules on front hemisphere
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

    # Highlight exact study-domain map boundary (lon_lims x lat_lims) on the globe
    lo0, lo1 = lon_lims
    la0, la1 = lat_lims
    box_geo = Tuple{Float64, Float64}[]
    for lo in range(lo0, lo1; length = 40); push!(box_geo, (lo, la0)); end
    for la in range(la0, la1; length = 30)[2:end]; push!(box_geo, (lo1, la)); end
    for lo in range(lo1, lo0; length = 40)[2:end]; push!(box_geo, (lo, la1)); end
    for la in range(la1, la0; length = 30)[2:end]; push!(box_geo, (lo0, la)); end
    box_pts = Point2f[]
    for (lo, la) in box_geo
        x, y, z = ortho_xyz(lo, la, lon_c, lat_c)
        z >= 0.0 && push!(box_pts, Point2f(cx + R * x, cy + R * y))
    end
    if length(box_pts) >= 4
        push!(box_pts, box_pts[1])
        poly!(
            ax, box_pts;
            color = RGBAf(col_box.r, col_box.g, col_box.b, 0.24),
            strokecolor = col_box,
            strokewidth = 1.6
        )
    end

    # Crisp circular outer rim
    lines!(ax, disk_pts; color = col_rim, linewidth = 1.0)
    return nothing
end

# ---------------------------------------------------------------------------
# Main render
# ---------------------------------------------------------------------------

function render_nw_atlantic_map(
    out_png::AbstractString = "TethysDrift/docs/nw_atlantic_maritimes_circulation.png"
)
    lon_lims = (-71.0, -43.0)
    lat_lims = (37.0, 53.0)

    sector_pts = build_conic_sector_boundary(lon_lims, lat_lims)
    sx_min, sx_max = extrema(first.(sector_pts))
    sy_min, sy_max = extrema(last.(sector_pts))

    # Harmonious, restrained palette (temperature/salinity water-mass coding)
    col_ocean     = RGBf(0.93, 0.965, 0.985)
    col_land      = RGBf(0.96, 0.95, 0.925)
    col_coast     = RGBf(0.40, 0.45, 0.51)
    col_neatline  = RGBf(0.28, 0.33, 0.39)
    col_grat      = RGBAf(0.36, 0.46, 0.56, 0.28)
    col_iso       = RGBAf(0.42, 0.54, 0.66, 0.20)
    col_warm      = RGBf(0.76, 0.33, 0.27)   # Warm, high-salinity (Gulf Stream)
    col_subpolar  = RGBf(0.17, 0.31, 0.50)   # Cold, saltier subpolar / shelf-break (Labrador)
    col_coastal   = RGBf(0.34, 0.57, 0.77)   # Cold, fresher coastal / buoyancy-driven outflow
    col_landmark  = RGBf(0.30, 0.34, 0.40)   # Refined dark grey for marine landmarks
    col_text      = RGBf(0.16, 0.20, 0.25)

    fig = Figure(size = (1320, 1000), backgroundcolor = :white, fontsize = 16, figure_padding = 14)

    # Title + subtitle in clean top header row
    Label(
        fig[1, 1],
        "Major Ocean Currents of the Northwest Atlantic and Maritimes";
        fontsize = 26, font = :bold, color = col_text, padding = (0, 0, 2, 2),
        tellwidth = false
    )
    Label(
        fig[2, 1],
        "Lambert Conformal Conic projection (41°N, 49°N; central meridian 57°W)  •  Isobaths: 100, 200, 500, 1000, 2000, 3000, 4000 m";
        fontsize = 15.0, color = RGBf(0.36, 0.41, 0.47), padding = (0, 0, 4, 0),
        tellwidth = false
    )

    ax_limits = (sx_min - 1.35, sx_max + 1.35, sy_min - 1.05, sy_max + 0.90)
    ax = Axis(
        fig[3, 1];
        backgroundcolor = :white,
        aspect = DataAspect(),
        limits = ax_limits,
        xautolimitmargin = (0.0, 0.0),
        yautolimitmargin = (0.0, 0.0)
    )
    hidedecorations!(ax)
    hidespines!(ax)

    # Ocean base fill strictly inside the curved conic sector
    poly!(
        ax,
        [Point2f(p[1], p[2]) for p in sector_pts];
        color = col_ocean,
        strokewidth = 0
    )

    # 1. Full-domain ETOPO bathymetry regridded onto LCC & masked to conic sector
    etopo_path = "TethysDrift/scripts/cache/nwa_etopo.nc"
    isfile(etopo_path) || error("Missing regional ETOPO cache at $(etopo_path)")
    ds = NCDataset(etopo_path)
    b_lon = Float64.(Array(ds["longitude"]))
    b_lat = Float64.(Array(ds["latitude"]))
    b_z   = Float64.(Array(ds["altitude"]))
    close(ds)

    xs_grid = collect(range(sx_min - 0.3, sx_max + 0.3; length = 660))
    ys_grid = collect(range(sy_min - 0.3, sy_max + 0.3; length = 500))
    Z_lcc = regrid_bathymetry_lcc(b_lon, b_lat, b_z, xs_grid, ys_grid, lon_lims, lat_lims)

    # Subtle stepped bathymetric shading (pale, high-legibility ocean blues)
    bathy_levels = [-6000.0, -4000.0, -3000.0, -2000.0, -1000.0, -500.0, -200.0, -100.0, 0.0]
    bathy_colors = [
        RGBf(0.80, 0.88, 0.945),  # < -4000 m
        RGBf(0.825, 0.90, 0.955), # -4000 to -3000 m
        RGBf(0.85, 0.915, 0.96),  # -3000 to -2000 m
        RGBf(0.87, 0.93, 0.97),   # -2000 to -1000 m
        RGBf(0.895, 0.945, 0.975),# -1000 to -500 m
        RGBf(0.915, 0.958, 0.982),# -500 to -200 m
        RGBf(0.938, 0.972, 0.99), # -200 to -100 m
        RGBf(0.958, 0.984, 0.996) # -100 to 0 m
    ]
    contourf!(
        ax, xs_grid, ys_grid, Z_lcc;
        levels = bathy_levels,
        colormap = bathy_colors,
        extendlow = bathy_colors[1],
        extendhigh = :transparent
    )

    # Subtle, uniform bathymetric isolines (100, 200, 500, 1000, 2000, 3000, 4000 m)
    contour!(
        ax, xs_grid, ys_grid, Z_lcc;
        levels = [-4000.0, -3000.0, -2000.0, -1000.0, -500.0, -200.0, -100.0],
        color = col_iso,
        linewidth = 0.45
    )

    # 2. Subtle curved LCC graticules (meridians & parallels every 5°)
    for lo in -70.0:5.0:-45.0
        lats_g = range(lat_lims[1], lat_lims[2]; length = 100)
        pts_g = [proj_xy(lo, la) for la in lats_g]
        lines!(ax, first.(pts_g), last.(pts_g); color = col_grat, linewidth = 0.55)
    end
    for la in 40.0:5.0:50.0
        lons_g = range(lon_lims[1], lon_lims[2]; length = 140)
        pts_g = [proj_xy(lo, la) for lo in lons_g]
        lines!(ax, first.(pts_g), last.(pts_g); color = col_grat, linewidth = 0.55)
    end

    # 3. High-resolution Natural Earth 10m coastlines projected into LCC
    coast_path = "lakehouse/TethysFlow/scotian_shelf/inputs/coastline.parquet"
    polys = Tethys.load_coastline_polygons(coast_path)
    is_on_land = build_land_checker(polys, lon_lims, lat_lims)
    for p in polys
        length(p.lons) >= 3 || continue
        lo = Float64.(p.lons)
        la = Float64.(p.lats)
        (maximum(lo) < lon_lims[1] - 3.0 || minimum(lo) > lon_lims[2] + 3.0 ||
         maximum(la) < lat_lims[1] - 3.0 || minimum(la) > lat_lims[2] + 3.0) && continue
        is_closed = (lo[1] == lo[end] && la[1] == la[end])
        if is_closed
            pts = [Point2f(proj_xy(lo[k], la[k])...) for k in eachindex(lo)]
            poly!(ax, pts; color = col_land, strokecolor = col_coast, strokewidth = 0.75)
        else
            lo_c = vcat(lo, [-82.0, -82.0, lo[1]])
            la_c = vcat(la, [la[end], 58.0, la[1]])
            pts_c = [Point2f(proj_xy(lo_c[k], la_c[k])...) for k in eachindex(lo_c)]
            poly!(ax, pts_c; color = col_land, strokewidth = 0)
            pts_l = [Point2f(proj_xy(lo[k], la[k])...) for k in eachindex(lo)]
            lines!(ax, pts_l; color = col_coast, linewidth = 0.75)
        end
    end

    # -----------------------------------------------------------------------
    # 4. Topographically Steered Currents (Isobath-Following & Land-Audited)
    # -----------------------------------------------------------------------
    arrows = CurrentArrowSpec[
        # === A. Warm, high-salinity subtropical flow (Gulf Stream & NAC) ===
        # Hugs the lower continental slope / upper rise (3500–4500 m isobaths)
        CurrentArrowSpec(
            "Gulf Stream trunk",
            [(-70.9, 38.0), (-67.5, 38.95), (-64.0, 40.2), (-60.0, 41.25),
             (-56.0, 41.8), (-52.5, 41.45), (-49.5, 41.15)],
            col_warm, 6.4, 0.0, 0.0, false
        ),
        # North Atlantic Current following the 3500–4500 m slope east of Grand Banks & Flemish Cap
        CurrentArrowSpec(
            "North Atlantic Current",
            [(-49.5, 41.15), (-47.7, 41.5), (-46.0, 42.85), (-44.45, 44.65),
             (-43.55, 46.35)],
            col_warm, 5.8, 0.56, 0.29, true
        ),
        # Azores / southern branch departing seamlessly SE from exact fork point
        CurrentArrowSpec(
            "Gulf Stream southern branch",
            [(-49.5, 41.15), (-47.8, 40.95), (-46.0, 40.3), (-44.2, 39.3)],
            col_warm, 4.9, 0.52, 0.26, true
        ),

        # === B. Cold, saltier subpolar & shelf-break flow (Labrador Current) ===
        # Offshore Labrador Current trunk following 1000–2000 m Labrador / NE Nfld slope
        CurrentArrowSpec(
            "Labrador Current offshore trunk",
            [(-52.2, 52.8), (-50.8, 51.0), (-49.6, 48.9)],
            col_subpolar, 5.6, 0.52, 0.26, true
        ),
        # Inshore Labrador Current following 150–300 m NE Nfld shelf & Avalon Channel
        CurrentArrowSpec(
            "Labrador Current inshore N",
            [(-54.2, 51.8), (-52.8, 49.8), (-52.3, 47.9)],
            col_subpolar, 2.8, 0.32, 0.15, true
        ),
        CurrentArrowSpec(
            "Labrador Current Avalon Channel",
            [(-52.35, 47.45), (-52.45, 46.55), (-53.6, 46.25), (-55.1, 46.4),
             (-56.6, 46.8)],
            col_subpolar, 2.8, 0.32, 0.15, true
        ),
        # Inner Grand Banks branch along 100–200 m western flank
        CurrentArrowSpec(
            "Grand Banks inner branch",
            [(-51.3, 48.2), (-51.3, 46.8), (-52.0, 45.5)],
            col_subpolar, 2.8, 0.32, 0.15, true
        ),
        # Offshore branch curving east around northern 1000 m slope of Flemish Cap
        CurrentArrowSpec(
            "Flemish Cap northern branch",
            [(-49.5, 48.65), (-47.4, 48.45), (-45.3, 48.50), (-43.9, 48.10)],
            col_subpolar, 3.3, 0.35, 0.17, true
        ),
        # Flemish Pass & East Grand Banks slope jet strictly along 1000 m isobath
        CurrentArrowSpec(
            "Flemish Pass & East Grand Banks slope",
            [(-49.3, 48.3), (-47.5, 47.3), (-47.0, 46.4), (-48.1, 45.3),
             (-49.0, 44.1)],
            col_subpolar, 4.6, 0.44, 0.22, true
        ),
        # Tail of Grand Banks retroflection (E) along 1000–2000 m slope
        CurrentArrowSpec(
            "Tail of Grand Banks retroflection",
            [(-49.4, 43.4), (-49.6, 42.6), (-48.9, 42.2), (-47.6, 42.45)],
            col_subpolar, 3.8, 0.38, 0.18, true
        ),
        # SW Grand Banks slope current strictly along 500–1000 m isobath
        CurrentArrowSpec(
            "SW Grand Banks slope current",
            [(-49.6, 43.3), (-50.8, 42.9), (-52.4, 43.6), (-54.4, 44.55)],
            col_subpolar, 3.8, 0.38, 0.18, true
        ),
        # Laurentian Channel deep inflow (2 shortened centered segments down 450 m trough)
        CurrentArrowSpec(
            "Laurentian Channel inflow SE",
            [(-55.7, 44.55), (-56.45, 44.95), (-57.15, 45.48)],
            col_subpolar, 3.0, 0.27, 0.13, true
        ),
        CurrentArrowSpec(
            "Laurentian Channel inflow NW",
            [(-57.65, 45.90), (-58.45, 46.60)],
            col_subpolar, 2.7, 0.25, 0.12, true
        ),
        # Scotian Shelf Break current (2 shortened segments strictly along 500–1000 m slope)
        CurrentArrowSpec(
            "Scotian Shelf Break E",
            [(-55.7, 44.55), (-57.4, 44.15), (-59.0, 43.75)],
            col_subpolar, 3.2, 0.29, 0.14, true
        ),
        CurrentArrowSpec(
            "Scotian Shelf Break W",
            [(-59.8, 43.52), (-61.5, 43.05), (-63.1, 42.75)],
            col_subpolar, 3.1, 0.28, 0.13, true
        ),
        # Western Scotian Slope -> Northeast Channel deep inflow (220–300 m trough)
        CurrentArrowSpec(
            "Northeast Channel inflow",
            [(-63.9, 42.65), (-65.4, 42.25), (-66.4, 42.45)],
            col_subpolar, 2.8, 0.26, 0.12, true
        ),
        # Georges Bank southern slope & New England shelf-break outflow
        CurrentArrowSpec(
            "Georges Bank slope SW",
            [(-65.2, 42.15), (-66.2, 41.30), (-67.4, 40.68)],
            col_subpolar, 2.8, 0.26, 0.12, true
        ),
        CurrentArrowSpec(
            "Southern New England shelf break",
            [(-68.6, 40.45), (-70.3, 40.02)],
            col_subpolar, 2.7, 0.25, 0.12, true
        ),

        # === C. Cold, fresher coastal & buoyancy-driven flow (shortened crisp arrows) ===
        # Strait of Belle Isle inflow strictly inside the narrow strait
        CurrentArrowSpec(
            "Strait of Belle Isle inflow",
            [(-55.7, 51.92), (-56.45, 51.52), (-57.15, 51.14), (-57.65, 50.82)],
            col_coastal, 2.2, 0.20, 0.09, true
        ),
        # West Newfoundland northward coastal return (shortened)
        CurrentArrowSpec(
            "West Newfoundland coastal flow",
            [(-59.2, 48.85), (-58.6, 49.55), (-58.0, 50.15)],
            col_coastal, 2.2, 0.20, 0.09, true
        ),
        # Quebec North Shore westward flow (shortened)
        CurrentArrowSpec(
            "Quebec North Shore flow",
            [(-59.9, 49.95), (-61.5, 49.85)],
            col_coastal, 2.2, 0.20, 0.09, true
        ),
        # Gaspé Current strictly in water along 100–250 m Gaspé slope (2 short segments)
        CurrentArrowSpec(
            "Gaspe Current W",
            [(-67.1, 49.25), (-66.15, 49.42), (-65.35, 49.40)],
            col_coastal, 2.6, 0.22, 0.10, true
        ),
        CurrentArrowSpec(
            "Gaspe Current E",
            [(-64.55, 49.28), (-63.88, 48.85), (-63.55, 48.20)],
            col_coastal, 2.5, 0.22, 0.10, true
        ),
        # Magdalen Shallows & Central Gulf of St. Lawrence (short clean segments)
        CurrentArrowSpec(
            "Magdalen Shallows W",
            [(-64.45, 47.65), (-64.40, 47.00)],
            col_coastal, 2.0, 0.18, 0.085, true
        ),
        CurrentArrowSpec(
            "Magdalen Shallows central",
            [(-62.55, 46.95), (-61.65, 47.08)],
            col_coastal, 2.0, 0.18, 0.085, true
        ),
        CurrentArrowSpec(
            "Magdalen Shallows SE",
            [(-61.75, 46.40), (-61.15, 46.85)],
            col_coastal, 2.0, 0.18, 0.085, true
        ),
        CurrentArrowSpec(
            "Laurentian Channel surface outflow",
            [(-62.35, 48.40), (-61.10, 47.82)],
            col_coastal, 2.3, 0.21, 0.095, true
        ),
        # Cabot Strait & Cape Breton East Coast (short coastal segment)
        CurrentArrowSpec(
            "Cabot Strait & Cape Breton coastal",
            [(-59.65, 47.05), (-59.32, 46.40), (-59.42, 45.80)],
            col_coastal, 2.7, 0.23, 0.105, true
        ),
        # Nova Scotia Current — 3 short coastal segments tightly hugging 60–100 m shelf
        CurrentArrowSpec(
            "Nova Scotia Current E",
            [(-60.45, 45.28), (-61.45, 44.95)],
            col_coastal, 2.7, 0.23, 0.105, true
        ),
        CurrentArrowSpec(
            "Nova Scotia Current Mid",
            [(-62.10, 44.75), (-63.15, 44.40)],
            col_coastal, 2.7, 0.23, 0.105, true
        ),
        CurrentArrowSpec(
            "Nova Scotia Current W",
            [(-63.75, 44.12), (-64.75, 43.65)],
            col_coastal, 2.6, 0.22, 0.10, true
        ),
        # Cape Sable wrap into Eastern Gulf of Maine (short tight curve)
        CurrentArrowSpec(
            "Cape Sable coastal wrap",
            [(-65.30, 43.34), (-66.05, 43.32), (-66.45, 43.78)],
            col_coastal, 2.4, 0.21, 0.095, true
        ),
        # Bay of Fundy counter-clockwise circulation (short arrows in deep trough)
        CurrentArrowSpec(
            "Bay of Fundy NS inflow",
            [(-66.58, 44.18), (-66.18, 44.60), (-65.72, 44.88)],
            col_coastal, 1.8, 0.16, 0.072, true
        ),
        CurrentArrowSpec(
            "Bay of Fundy NB outflow",
            [(-65.90, 45.00), (-66.32, 44.74), (-66.62, 44.48)],
            col_coastal, 1.8, 0.16, 0.072, true
        ),
        # Eastern & Western Maine Coastal Current (short segments)
        CurrentArrowSpec(
            "Eastern Maine Coastal Current",
            [(-67.35, 44.15), (-68.45, 43.72)],
            col_coastal, 2.4, 0.21, 0.095, true
        ),
        CurrentArrowSpec(
            "Western Maine Coastal Current",
            [(-69.25, 43.35), (-69.92, 42.78), (-70.05, 42.18)],
            col_coastal, 2.4, 0.21, 0.095, true
        ),

        # === D. Regional Topographic Bank (CW) & Basin (CCW) Gyres ===
        # Flemish Cap anticyclonic (clockwise) gyre (~200 km circular bank centered at
        # 47.28°N, 45.05°W along the 400–500 m isobaths; Colbourne & Foote 2000)
        CurrentArrowSpec(
            "Flemish Cap gyre arc 1 (CW)",
            conformal_ring_pts(-45.05, 47.28, 0.78, 160, 60; aspect = 1.02, tilt_deg = 0),
            col_subpolar, 1.8, 0.17, 0.078, true
        ),
        CurrentArrowSpec(
            "Flemish Cap gyre arc 2 (CW)",
            conformal_ring_pts(-45.05, 47.28, 0.78, 35, -65; aspect = 1.02, tilt_deg = 0),
            col_subpolar, 1.8, 0.17, 0.078, true
        ),
        CurrentArrowSpec(
            "Flemish Cap gyre arc 3 (CW)",
            conformal_ring_pts(-45.05, 47.28, 0.78, -90, -190; aspect = 1.02, tilt_deg = 0),
            col_subpolar, 1.8, 0.17, 0.078, true
        ),
        # Anticosti Gyre — quasi-permanent cyclonic (CCW) gyre in NW Gulf of St. Lawrence
        CurrentArrowSpec(
            "Anticosti Gyre N-W (CCW)",
            elliptical_arc_pts(-65.25, 49.76, 0.65, 0.24, 30, 165; tilt_deg = -6),
            col_coastal, 1.7, 0.15, 0.070, true
        ),
        CurrentArrowSpec(
            "Anticosti Gyre S-E (CCW)",
            elliptical_arc_pts(-65.25, 49.76, 0.65, 0.24, 210, 345; tilt_deg = -6),
            col_coastal, 1.7, 0.15, 0.070, true
        ),
        # Central Gulf of St. Lawrence / Laurentian Channel cyclonic (CCW) recirculation
        CurrentArrowSpec(
            "Central Gulf gyre E (CCW)",
            elliptical_arc_pts(-60.65, 48.38, 0.60, 0.34, -25, 90; tilt_deg = -20),
            col_subpolar, 1.6, 0.15, 0.068, true
        ),
        # Scotian Shelf bank (CW) & basin (CCW) gyres (Hannah et al. 2001)
        CurrentArrowSpec(
            "Banquereau Bank gyre (CW)",
            elliptical_arc_pts(-58.32, 44.58, 0.60, 0.28, 145, 25; tilt_deg = 8),
            col_coastal, 1.6, 0.15, 0.068, true
        ),
        CurrentArrowSpec(
            "Sable-Western Bank gyre N (CW)",
            elliptical_arc_pts(-60.52, 43.82, 0.85, 0.30, 155, 40; tilt_deg = 12),
            col_coastal, 1.6, 0.15, 0.068, true
        ),
        CurrentArrowSpec(
            "Sable-Western Bank gyre S (CW)",
            elliptical_arc_pts(-60.52, 43.82, 0.85, 0.30, -25, -130; tilt_deg = 12),
            col_coastal, 1.6, 0.15, 0.068, true
        ),
        CurrentArrowSpec(
            "Emerald Basin gyre E (CCW)",
            elliptical_arc_pts(-62.78, 43.95, 0.42, 0.27, -25, 95; tilt_deg = 14),
            col_subpolar, 1.6, 0.14, 0.065, true
        ),
        CurrentArrowSpec(
            "Emerald Basin gyre W (CCW)",
            elliptical_arc_pts(-62.78, 43.95, 0.42, 0.27, 155, 275; tilt_deg = 14),
            col_subpolar, 1.6, 0.14, 0.065, true
        ),
        CurrentArrowSpec(
            "LaHave Basin gyre (CCW)",
            elliptical_arc_pts(-63.88, 43.55, 0.36, 0.24, 65, 225; tilt_deg = 10),
            col_subpolar, 1.6, 0.14, 0.065, true
        ),
        CurrentArrowSpec(
            "Browns Bank gyre N (CW)",
            elliptical_arc_pts(-65.65, 42.68, 0.42, 0.22, 150, 35; tilt_deg = 12),
            col_coastal, 1.6, 0.14, 0.065, true
        ),
        CurrentArrowSpec(
            "Browns Bank gyre S (CW)",
            elliptical_arc_pts(-65.65, 42.68, 0.42, 0.22, -30, -145; tilt_deg = 12),
            col_coastal, 1.6, 0.14, 0.065, true
        ),
        # Gulf of Maine cyclonic (CCW) basin gyres (Jordan & Wilkinson Basins)
        CurrentArrowSpec(
            "Jordan Basin gyre E (CCW)",
            elliptical_arc_pts(-67.42, 43.32, 0.44, 0.28, -30, 85; tilt_deg = 10),
            col_subpolar, 1.7, 0.15, 0.070, true
        ),
        CurrentArrowSpec(
            "Jordan Basin gyre W (CCW)",
            elliptical_arc_pts(-67.42, 43.32, 0.44, 0.28, 150, 265; tilt_deg = 10),
            col_subpolar, 1.7, 0.15, 0.070, true
        ),
        CurrentArrowSpec(
            "Wilkinson Basin gyre (CCW)",
            elliptical_arc_pts(-69.35, 42.50, 0.50, 0.30, 165, 325; tilt_deg = -10),
            col_subpolar, 1.7, 0.15, 0.070, true
        ),
        # Georges Bank anticyclonic (clockwise) tidal-rectified retention gyre
        CurrentArrowSpec(
            "Georges Bank gyre N (CW)",
            elliptical_arc_pts(-67.75, 41.40, 1.05, 0.44, 155, 35; tilt_deg = 12),
            col_subpolar, 1.9, 0.17, 0.080, true
        ),
        CurrentArrowSpec(
            "Georges Bank gyre S (CW)",
            elliptical_arc_pts(-67.75, 41.40, 1.05, 0.44, -25, -145; tilt_deg = 12),
            col_subpolar, 1.9, 0.17, 0.080, true
        ),

        # === E. Episodic Gulf Stream Warm-Core Rings (CW) & Warm Slope Intrusions ===
        # True conformal near-circular clockwise mesoscale eddies (~110-130 km) in
        # the deep Slope Sea (> 2000 m), driving warm slope-water intrusions through
        # deep shelf-break conduits (Northeast Channel, Scotian Gulf, Laurentian Channel).

        # WCR 1: South of Central Scotian Slope (~61.2°W, 42.1°N) — 3 smooth clockwise arcs
        CurrentArrowSpec(
            "Gulf Stream peel-off W",
            [(-61.8, 40.95), (-61.95, 41.45), (-61.85, 41.88)],
            col_warm, 1.9, 0.16, 0.075, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring W arc 1 (CW)",
            conformal_ring_pts(-61.25, 42.12, 0.44, 155, 55; aspect = 1.06, tilt_deg = 12),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring W arc 2 (CW)",
            conformal_ring_pts(-61.25, 42.12, 0.44, 30, -70; aspect = 1.06, tilt_deg = 12),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring W arc 3 (CW)",
            conformal_ring_pts(-61.25, 42.12, 0.44, -95, -195; aspect = 1.06, tilt_deg = 12),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        # Warm slope-water intrusion onto Scotian Shelf (Scotian Gulf -> Emerald/LaHave)
        CurrentArrowSpec(
            "Scotian Shelf warm intrusion",
            [(-62.05, 42.42), (-62.85, 42.85), (-63.22, 43.38)],
            col_warm, 2.0, 0.17, 0.080, true, :dash
        ),

        # Western Slope Warm-Core Ring & Northeast Channel intrusion into Gulf of Maine
        CurrentArrowSpec(
            "Gulf Stream peel-off SW",
            [(-66.0, 39.65), (-65.75, 40.25), (-65.60, 40.75)],
            col_warm, 1.9, 0.16, 0.075, true, :dash
        ),
        CurrentArrowSpec(
            "Northeast Channel warm intrusion",
            [(-65.52, 41.05), (-65.72, 41.68), (-66.22, 42.25)],
            col_warm, 2.0, 0.17, 0.080, true, :dash
        ),

        # WCR 2: South of Laurentian Fan (~54.6°W, 42.95°N) — 3 smooth clockwise arcs
        CurrentArrowSpec(
            "Gulf Stream peel-off E",
            [(-55.2, 41.72), (-55.35, 42.25), (-55.25, 42.70)],
            col_warm, 1.9, 0.16, 0.075, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring E arc 1 (CW)",
            conformal_ring_pts(-54.60, 42.95, 0.45, 155, 55; aspect = 1.06, tilt_deg = -8),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring E arc 2 (CW)",
            conformal_ring_pts(-54.60, 42.95, 0.45, 30, -70; aspect = 1.06, tilt_deg = -8),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        CurrentArrowSpec(
            "Warm-Core Ring E arc 3 (CW)",
            conformal_ring_pts(-54.60, 42.95, 0.45, -95, -195; aspect = 1.06, tilt_deg = -8),
            col_warm, 1.9, 0.15, 0.072, true, :dash
        ),
        # Deep warm slope intrusion up the Laurentian Channel trough
        CurrentArrowSpec(
            "Laurentian Channel warm intrusion",
            [(-55.15, 43.45), (-55.90, 44.12), (-56.60, 44.82)],
            col_warm, 2.0, 0.17, 0.080, true, :dash
        )
    ]

    # Subtle translucent warm-core eddy center tints beneath ring arrows
    draw_warm_core_tint!(ax, -61.25, 42.12, 0.44, col_warm; aspect = 1.06, tilt_deg = 12)
    draw_warm_core_tint!(ax, -54.60, 42.95, 0.45, col_warm; aspect = 1.06, tilt_deg = -8)

    violations = String[]
    for spec in arrows
        draw_and_audit_arrow!(ax, spec, b_lon, b_lat, b_z, is_on_land, violations)
    end
    if !isempty(violations)
        msg = "Land/shoal collision detected in $(length(violations)) arrow(s):\n  - " *
              join(violations, "\n  - ")
        error(msg)
    end
    println("Land & bathymetry audit passed: all $(length(arrows)) arrows strictly offshore.")

    # -----------------------------------------------------------------------
    # 5. Outer White Clipping Mask + Crisp Curved Conic Neatline & Edge Ticks
    # -----------------------------------------------------------------------
    pad = 1.8
    draw_outer_white_mask!(
        ax, sector_pts, (sx_min - pad, sx_max + pad, sy_min - pad, sy_max + pad)
    )
    lines!(
        ax,
        first.(sector_pts),
        last.(sector_pts);
        color = col_neatline,
        linewidth = 1.25
    )

    # Bottom curved parallel (37°N) ticks & longitude labels
    tick_len = 0.28
    for lo in -70.0:5.0:-45.0
        p0 = proj_xy(lo, lat_lims[1])
        p_in = proj_xy(lo, lat_lims[1] + 0.5)
        dx, dy = p0[1] - p_in[1], p0[2] - p_in[2]
        m = hypot(dx, dy)
        ux, uy = dx / m, dy / m
        p1 = (p0[1] + tick_len * ux, p0[2] + tick_len * uy)
        lines!(ax, [p0[1], p1[1]], [p0[2], p1[2]]; color = col_neatline, linewidth = 1.0)
        text!(
            ax, p0[1] + 0.58 * ux, p0[2] + 0.58 * uy;
            text = "$(abs(Int(lo)))°W",
            fontsize = 15.0, color = col_text, align = (:center, :top)
        )
    end

    # Top curved parallel (53°N) subtle outward ticks (reinforces conic convergence)
    for lo in -70.0:5.0:-45.0
        p0 = proj_xy(lo, lat_lims[2])
        p_in = proj_xy(lo, lat_lims[2] - 0.5)
        dx, dy = p0[1] - p_in[1], p0[2] - p_in[2]
        m = hypot(dx, dy)
        ux, uy = dx / m, dy / m
        p1 = (p0[1] + 0.22 * ux, p0[2] + 0.22 * uy)
        lines!(ax, [p0[1], p1[1]], [p0[2], p1[2]]; color = col_neatline, linewidth = 0.9)
        text!(
            ax, p0[1] + 0.45 * ux, p0[2] + 0.45 * uy;
            text = "$(abs(Int(lo)))°W",
            fontsize = 13.5, color = RGBf(0.38, 0.43, 0.49), align = (:center, :bottom)
        )
    end

    # Left tilted meridian (71°W) ticks & latitude labels
    for la in 40.0:5.0:50.0
        p0 = proj_xy(lon_lims[1], la)
        p_in = proj_xy(lon_lims[1] + 0.5, la)
        dx, dy = p0[1] - p_in[1], p0[2] - p_in[2]
        m = hypot(dx, dy)
        ux, uy = dx / m, dy / m
        p1 = (p0[1] + tick_len * ux, p0[2] + tick_len * uy)
        lines!(ax, [p0[1], p1[1]], [p0[2], p1[2]]; color = col_neatline, linewidth = 1.0)
        text!(
            ax, p0[1] + 0.52 * ux, p0[2] + 0.52 * uy;
            text = "$(Int(la))°N",
            fontsize = 15.0, color = col_text, align = (:right, :center)
        )
    end

    # Right tilted meridian (43°W) ticks & latitude labels
    for la in 40.0:5.0:50.0
        p0 = proj_xy(lon_lims[2], la)
        p_in = proj_xy(lon_lims[2] - 0.5, la)
        dx, dy = p0[1] - p_in[1], p0[2] - p_in[2]
        m = hypot(dx, dy)
        ux, uy = dx / m, dy / m
        p1 = (p0[1] + 0.22 * ux, p0[2] + 0.22 * uy)
        lines!(ax, [p0[1], p1[1]], [p0[2], p1[2]]; color = col_neatline, linewidth = 0.9)
        text!(
            ax, p0[1] + 0.45 * ux, p0[2] + 0.45 * uy;
            text = "$(Int(la))°N",
            fontsize = 13.5, color = RGBf(0.38, 0.43, 0.49), align = (:left, :center)
        )
    end

    # -----------------------------------------------------------------------
    # 6. Geographic & Current Labels (enlarged, dark-grey marine landmarks)
    # -----------------------------------------------------------------------
    label_xy(lo, la) = proj_xy(lo, la)

    text!(ax, label_xy(-57.4, 51.95)...; text = "Strait of\nBelle Isle", fontsize = 13.5, color = col_landmark, align = (:right, :center))
    text!(ax, label_xy(-61.7, 48.78)...; text = "Gulf of\nSt. Lawrence", fontsize = 14.5, color = col_landmark, align = (:center, :center))
    text!(ax, label_xy(-58.7, 47.08)...; text = "Laurentian Channel", fontsize = 13.8, color = col_landmark, rotation = -0.72, align = (:center, :center))
    text!(ax, label_xy(-50.6, 45.15)...; text = "Grand\nBanks", fontsize = 16.0, color = col_landmark, align = (:center, :center))
    text!(ax, label_xy(-45.05, 47.28)...; text = "Flemish\nCap", fontsize = 13.5, color = col_landmark, align = (:center, :center))
    text!(ax, label_xy(-58.75, 45.25)...; text = "Scotian\nShelf", fontsize = 14.0, color = col_landmark, align = (:center, :center))
    text!(ax, label_xy(-64.5, 41.78)...; text = "Northeast\nChannel", fontsize = 13.2, color = col_landmark, align = (:left, :top))
    text!(ax, label_xy(-68.68, 43.18)...; text = "Gulf of\nMaine", fontsize = 13.2, color = col_landmark, align = (:center, :center))
    text!(ax, label_xy(-67.75, 41.38)...; text = "Georges\nBank", fontsize = 13.2, color = col_landmark, align = (:center, :center))

    # Current name annotations
    text!(ax, label_xy(-49.2, 51.4)...; text = "Labrador Current", fontsize = 17.5, font = :bold_italic, color = col_subpolar, align = (:left, :center))
    text!(ax, label_xy(-61.18, 44.52)...; text = "Nova Scotia Current", fontsize = 12.2, font = :bold_italic, color = col_coastal, rotation = 0.36, align = (:center, :center))
    text!(ax, label_xy(-58.5, 40.35)...; text = "Gulf Stream", fontsize = 19.5, font = :bold_italic, color = col_warm, align = (:center, :center))

    # -----------------------------------------------------------------------
    # 7. Orthographic Globe Locator Inset in Top-Left Land Area
    # -----------------------------------------------------------------------
    draw_orthographic_globe_inset!(
        ax, -7.08, 7.0, 1.18, lon_lims, lat_lims;
        lon_c = -62.0, lat_c = 42.0,
        col_box = col_warm,
        col_rim = col_neatline
    )

    # -----------------------------------------------------------------------
    # 8. Clean Horizontal Legend Below the Curved Conic Map
    # -----------------------------------------------------------------------
    leg_entries = [
        LineElement(color = col_warm, linewidth = 5.5),
        LineElement(color = col_warm, linewidth = 2.4, linestyle = :dash),
        LineElement(color = col_subpolar, linewidth = 4.2),
        LineElement(color = col_coastal, linewidth = 3.2)
    ]
    leg_labels = [
        "Warm, high-salinity (Gulf Stream)",
        "Episodic warm-core rings & slope intrusions",
        "Cold, saltier subpolar & slope (Labrador)",
        "Cold, fresher coastal & bank gyres (St. Lawrence / NSC)"
    ]
    Legend(
        fig[4, 1], leg_entries, leg_labels;
        orientation = :horizontal,
        nbanks = 2,
        tellwidth = false,
        framecolor = RGBAf(0.40, 0.45, 0.51, 0.40),
        backgroundcolor = RGBf(0.985, 0.99, 0.995),
        labelsize = 14.2,
        patchsize = (28, 11),
        padding = (12, 12, 6, 6),
        colgap = 22,
        rowgap = 5
    )

    rowgap!(fig.layout, 4)
    limits!(ax, ax_limits...)
    Makie.update_state_before_display!(fig)

    mkpath(dirname(out_png))
    save(out_png, fig; px_per_unit = 2.0)
    println("Saved curved-neatline LCC circulation map -> $(out_png)")
    return out_png
end

render_nw_atlantic_map()

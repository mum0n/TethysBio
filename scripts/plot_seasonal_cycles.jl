"""
    plot_seasonal_cycles.jl

Render a minimalist, publication-quality circular calendar diagram of the
Scotian Shelf snow crab (*Chionoecetes opilio*) annual biological phenology,
fishery seasons (CFA 4X, S-ENS, N-ENS), bottom trawl survey, and assessment
cycle.

Run from the workspace root:
    julia --project=TethysDrift TethysDrift/scripts/plot_seasonal_cycles.jl
"""

using CairoMakie

# ---------------------------------------------------------------------------
# Circular calendar geometry helpers (clockwise from 12 o'clock = Jan 1)
# ---------------------------------------------------------------------------

"""
    month_angle(m) -> Float64

Convert a continuous 1-based month coordinate (`1.0` = Jan 1, `1.5` = mid-Jan,
..., `13.0` = Dec 31) into standard mathematical radians moving clockwise from
12 o'clock (`π / 2`).
"""
@inline month_angle(m::Real) = pi / 2 - (Float64(m) - 1.0) * (2pi / 12.0)

"""
    draw_arc!(ax, r, m_start, m_end; color, lw, linestyle = :solid, n = 120)

Draw a smooth circular arc at radius `r` spanning clockwise from month
`m_start` to `m_end` (wrapping cleanly across Dec -> Jan when `m_end < m_start`).
"""
function draw_arc!(
    ax,
    r::Real,
    m_start::Real,
    m_end::Real;
    color,
    lw::Real = 4.0,
    linestyle = :solid,
    n::Int = 120
)
    ms = Float64(m_start)
    me = Float64(m_end)
    me < ms && (me += 12.0)
    ms_seq = range(ms, me; length = n)
    angs = month_angle.(ms_seq)
    xs = Float64(r) .* cos.(angs)
    ys = Float64(r) .* sin.(angs)
    lines!(
        ax, xs, ys;
        color = color, linewidth = lw, linestyle = linestyle, linecap = :round
    )
    return nothing
end

"""
    draw_annular_wedge!(ax, r_in, r_out, m_start, m_end; color, strokecolor = :transparent, strokewidth = 0)

Draw a filled circular sector band between radii `r_in` and `r_out` spanning
clockwise from month `m_start` to `m_end`.
"""
function draw_annular_wedge!(
    ax,
    r_in::Real,
    r_out::Real,
    m_start::Real,
    m_end::Real;
    color,
    strokecolor = :transparent,
    strokewidth::Real = 0.0,
    n::Int = 80
)
    ms = Float64(m_start)
    me = Float64(m_end)
    me < ms && (me += 12.0)
    angs_out = month_angle.(range(ms, me; length = n))
    angs_in  = reverse(angs_out)
    pts = Point2f[
        (Point2f(r_out * cos(a), r_out * sin(a)) for a in angs_out)...,
        (Point2f(r_in * cos(a), r_in * sin(a)) for a in angs_in)...,
        Point2f(r_out * cos(angs_out[1]), r_out * sin(angs_out[1]))
    ]
    poly!(
        ax, pts;
        color = color, strokecolor = strokecolor, strokewidth = strokewidth
    )
    return nothing
end

"""
    draw_radial_arrow!(ax, r_from, r_to, m; color, lw = 2.8, head_len = 0.085, head_w = 0.042)

Draw a crisp radial pointer arrow at month coordinate `m` pointing from radius
`r_from` to `r_to`.
"""
function draw_radial_arrow!(
    ax,
    r_from::Real,
    r_to::Real,
    m::Real;
    color,
    lw::Real = 2.8,
    head_len::Real = 0.085,
    head_w::Real = 0.042
)
    a = month_angle(m)
    ca, sa = cos(a), sin(a)
    x0, y0 = r_from * ca, r_from * sa
    x1, y1 = r_to * ca, r_to * sa
    dx, dy = x1 - x0, y1 - y0
    mag = hypot(dx, dy)
    ux, uy = dx / mag, dy / mag
    nx, ny = -uy, ux

    # Shorten shaft into chevron base
    xs_end = x1 - 0.72 * head_len * ux
    ys_end = y1 - 0.72 * head_len * uy
    lines!(ax, [x0, xs_end], [y0, ys_end]; color = color, linewidth = lw, linecap = :round)

    bx, by = x1 - head_len * ux, y1 - head_len * uy
    mx, my = x1 - 0.80 * head_len * ux, y1 - 0.80 * head_len * uy
    head_pts = Point2f[
        Point2f(x1, y1),
        Point2f(bx + head_w * nx, by + head_w * ny),
        Point2f(mx, my),
        Point2f(bx - head_w * nx, by - head_w * ny),
        Point2f(x1, y1)
    ]
    poly!(ax, head_pts; color = color, strokewidth = 0)
    return nothing
end

# ---------------------------------------------------------------------------
# Main render
# ---------------------------------------------------------------------------

function render_seasonal_cycles(
    out_png::AbstractString = "TethysDrift/docs/snowcrab_seasonal_cycles.png"
)
    # Cohesive, colorblind-safe scientific palette
    col_ink        = RGBf(0.15, 0.19, 0.24)
    col_muted      = RGBf(0.38, 0.43, 0.49)
    col_dial       = RGBf(0.24, 0.36, 0.46)
    col_bio_molt    = RGBf(0.20, 0.38, 0.58)
    col_bio_repro   = RGBf(0.14, 0.56, 0.60)  # Egg release / hatching
    col_bio_larval  = RGBf(0.26, 0.58, 0.80)  # Pelagic zoeae & megalopae
    col_bio_soft    = RGBf(0.62, 0.48, 0.26)  # Post-molt soft-shell period
    col_mating_primi = RGBf(0.82, 0.36, 0.38) # Primiparous mating (warm coral-rose)
    col_mating_multi = RGBf(0.58, 0.24, 0.44) # Multiparous mating (deep burgundy-plum)
    col_4x         = RGBf(0.80, 0.38, 0.22)   # CFA 4X winter fishery
    col_sens       = RGBf(0.29, 0.60, 0.36)   # S-ENS spring-summer fishery
    col_nens       = RGBf(0.72, 0.36, 0.62)   # N-ENS summer fishery
    col_survey     = RGBf(0.42, 0.30, 0.58)   # Fall trawl survey
    col_milestone  = RGBf(0.18, 0.40, 0.56)   # Assessment / seasonal markers

    fig = Figure(size = (1180, 960), backgroundcolor = :white, fontsize = 15, figure_padding = 16)

    Label(
        fig[1, 1],
        "Annual Biological, Survey, and Fishery Cycles of Scotian Shelf Snow Crab";
        fontsize = 22, font = :bold, color = col_ink, padding = (0, 0, 2, 2), tellwidth = false
    )
    Label(
        fig[2, 1],
        "Clockwise 12-month calendar  •  Inner rings: life-history phenology  •  Outer arcs: fisheries, bottom trawl survey, and assessment";
        fontsize = 13.0, color = col_muted, padding = (0, 0, 6, 0), tellwidth = false
    )

    ax = Axis(
        fig[3, 1];
        backgroundcolor = :white,
        aspect = DataAspect(),
        limits = (-1.96, 1.90, -1.56, 1.56),
        xautolimitmargin = (0.0, 0.0),
        yautolimitmargin = (0.0, 0.0)
    )
    hidedecorations!(ax)
    hidespines!(ax)

    # 1. Subtle 4-season background quadrants inside the calendar ring (r = 0.25..1.00)
    r_center = 0.255
    r_dial   = 1.00
    draw_annular_wedge!(ax, r_center, r_dial, 12.0, 3.0;  color = RGBAf(0.88, 0.93, 0.97, 0.42)) # Winter (Dec-Feb)
    draw_annular_wedge!(ax, r_center, r_dial, 3.0,  6.0;  color = RGBAf(0.90, 0.96, 0.92, 0.42)) # Spring (Mar-May)
    draw_annular_wedge!(ax, r_center, r_dial, 6.0,  9.0;  color = RGBAf(0.98, 0.95, 0.88, 0.42)) # Summer (Jun-Aug)
    draw_annular_wedge!(ax, r_center, r_dial, 9.0,  12.0; color = RGBAf(0.95, 0.91, 0.94, 0.42)) # Fall (Sep-Nov)

    # Subtle monthly radial spokes (very faint) & crisp boundary ticks
    for m in 1:12
        a = month_angle(m)
        is_quarter = (m in (1, 4, 7, 10))
        lines!(
            ax,
            [r_center * cos(a), r_dial * cos(a)],
            [r_center * sin(a), r_dial * sin(a)];
            color = RGBAf(0.35, 0.42, 0.48, is_quarter ? 0.22 : 0.10),
            linewidth = is_quarter ? 1.0 : 0.65
        )
        r_tick_in = is_quarter ? 0.925 : 0.945
        lines!(
            ax,
            [r_tick_in * cos(a), r_dial * cos(a)],
            [r_tick_in * sin(a), r_dial * sin(a)];
            color = col_dial,
            linewidth = is_quarter ? 2.4 : 1.5,
            linecap = :round
        )
    end

    # Main calendar ring & center hub
    draw_arc!(ax, r_dial, 1.0, 13.0; color = col_dial, lw = 3.2, n = 240)
    thetas = range(0.0, 2pi; length = 120)
    poly!(
        ax,
        [Point2f(r_center * cos(t), r_center * sin(t)) for t in thetas];
        color = :white, strokecolor = RGBAf(0.24, 0.36, 0.46, 0.45), strokewidth = 1.2
    )
    text!(
        ax, 0.0, 0.0;
        text = "Snow Crab\nAnnual Cycle",
        fontsize = 14.0, font = :bold, color = col_ink, align = (:center, :center)
    )

    # 2. All 12 month labels neatly positioned inside the outer rim of the dial
    months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
              "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    r_month = 0.902
    for (idx, m_lbl) in enumerate(months)
        a = month_angle(idx + 0.5)
        is_major = isodd(idx)
        text!(
            ax, r_month * cos(a), r_month * sin(a);
            text = m_lbl,
            fontsize = is_major ? 15.0 : 12.8,
            font = is_major ? :bold : :regular,
            color = is_major ? col_ink : col_muted,
            align = (:center, :center)
        )
    end

    # 3. Inner biological phenology arcs aligned with TethysBio, TethysDrift & survey observations
    # Track 1 (r = 0.800 / 0.735): Molting & Post-molt Soft-Shell cycle (observed through Sep)
    draw_arc!(ax, 0.800, 1.15, 3.30; color = RGBAf(col_bio_molt.r, col_bio_molt.g, col_bio_molt.b, 0.80), lw = 7.0)
    draw_arc!(ax, 0.800, 3.45, 9.45; color = RGBAf(col_bio_soft.r, col_bio_soft.g, col_bio_soft.b, 0.76), lw = 7.0)
    draw_arc!(ax, 0.735, 8.40, 10.65; color = RGBAf(col_bio_molt.r, col_bio_molt.g, col_bio_molt.b, 0.74), lw = 6.8)

    # Track 2 (r = 0.600): Unified Mating track (Primiparous & Multiparous on same radius)
    draw_arc!(ax, 0.600, 3.15, 4.90; color = RGBAf(col_mating_primi.r, col_mating_primi.g, col_mating_primi.b, 0.88), lw = 7.0)
    draw_arc!(ax, 0.600, 5.20, 7.35; color = RGBAf(col_mating_multi.r, col_mating_multi.g, col_mating_multi.b, 0.86), lw = 7.0)

    # Track 3 (r = 0.500 -> 0.355 -> 0.425): Hatching -> Pelagic Zoeae -> Megalopae & Settlement
    draw_arc!(ax, 0.500, 1.05, 4.95; color = RGBAf(col_bio_repro.r, col_bio_repro.g, col_bio_repro.b, 0.36), lw = 6.0)
    draw_arc!(ax, 0.500, 2.25, 3.85; color = RGBAf(col_bio_repro.r, col_bio_repro.g, col_bio_repro.b, 0.90), lw = 8.0)
    draw_arc!(ax, 0.355, 1.55, 8.20; color = RGBAf(col_bio_larval.r, col_bio_larval.g, col_bio_larval.b, 0.58), lw = 6.2)
    draw_arc!(ax, 0.425, 5.65, 11.65; color = RGBAf(col_bio_larval.r, col_bio_larval.g, col_bio_larval.b, 0.90), lw = 7.5)

    # Biological labels placed cleanly in open corridors beside their arcs
    bio_xy(r, m) = (r * cos(month_angle(m)), r * sin(month_angle(m)))

    text!(ax, bio_xy(0.700, 1.65)...; text = "Adult &\nadolescent molt", fontsize = 10.6, font = :bold, color = col_bio_molt, align = (:center, :center))
    text!(ax, bio_xy(0.625, 2.55)...; text = "Egg release\n(Jan–Apr)", fontsize = 10.6, font = :bold, color = col_bio_repro, align = (:center, :center))
    text!(ax, bio_xy(0.705, 4.65)...; text = "Primiparous\nmating", fontsize = 9.8, font = :bold, color = col_mating_primi, align = (:center, :center))
    text!(ax, bio_xy(0.695, 6.85)...; text = "Soft-shell\nperiod", fontsize = 11.2, font = :bold, color = col_bio_soft, align = (:center, :center))
    text!(ax, bio_xy(0.515, 6.35)...; text = "Multiparous\nmating", fontsize = 10.6, font = :bold, color = col_mating_multi, align = (:center, :center))
    text!(ax, bio_xy(0.585, 9.75)...; text = "Juvenile molt\n(Instars II, IV)", fontsize = 11.0, font = :bold, color = col_bio_molt, align = (:center, :center))
    text!(ax, bio_xy(0.555, 11.72)...; text = "Megalopae &\nsettlement", fontsize = 11.4, font = :bold, color = col_bio_larval, align = (:center, :center))
    text!(ax, bio_xy(0.435, 4.95)...; text = "Pelagic\nzoeae", fontsize = 10.0, font = :italic, color = col_bio_larval, align = (:center, :center))

    # 4. Outer concentric arcs: Fisheries (r = 1.11, 1.22) & Trawl Survey (larger r = 1.33)
    draw_arc!(ax, 1.11, 11.0, 3.85; color = col_4x,   lw = 5.4, linestyle = :dash)
    draw_arc!(ax, 1.11, 4.10, 8.90; color = col_sens, lw = 5.4, linestyle = :dash)

    draw_arc!(ax, 1.22, 5.05, 8.95; color = col_nens,   lw = 5.4, linestyle = :dash)
    draw_arc!(ax, 1.33, 8.85, 12.85; color = col_survey, lw = 5.6, linestyle = :dash)

    # Outer fishery & survey arc labels (snug to their respective arcs)
    text!(ax, bio_xy(1.22, 1.65)...; text = "CFA 4X\nFishery", fontsize = 15.0, font = :bold, color = col_4x, align = (:center, :bottom))
    text!(ax, bio_xy(1.27, 4.82)...; text = "S-ENS\nFishery", fontsize = 15.0, font = :bold, color = col_sens, align = (:left, :center))
    text!(ax, bio_xy(1.31, 6.20)...; text = "N-ENS\nFishery", fontsize = 15.0, font = :bold, color = col_nens, align = (:left, :top))
    text!(ax, bio_xy(1.44, 10.30)...; text = "Bottom\nTrawl\nSurvey", fontsize = 15.0, font = :bold, color = col_survey, align = (:right, :center))

    # 5. Seasonal / Management Milestone Callouts (crisp radial pointers)
    # Assessment (~Feb / mid-winter)
    draw_radial_arrow!(ax, 1.44, 1.19, 2.55; color = col_milestone, lw = 3.0)
    text!(
        ax, bio_xy(1.48, 2.55)...;
        text = "Stock Assessment",
        fontsize = 15.0, font = :bold, color = col_milestone, align = (:left, :bottom)
    )

    # "Spring" (pre-fishery, ~Apr 1 / 3 o'clock)
    draw_radial_arrow!(ax, 1.38, 1.17, 4.0; color = col_milestone, lw = 3.0)
    text!(
        ax, 1.43, 0.03;
        text = "\"Spring\"",
        fontsize = 16.5, font = :bold, color = col_milestone, align = (:left, :bottom)
    )
    text!(
        ax, 1.43, -0.02;
        text = "(pre-fishery)",
        fontsize = 13.0, font = :italic, color = col_muted, align = (:left, :top)
    )

    # "Fall" (post-fishery, ~Sep 1 / 8 o'clock — cleared outside larger survey arc r = 1.33)
    draw_radial_arrow!(ax, 1.61, 1.39, 8.85; color = col_milestone, lw = 3.0)
    fx, fy = bio_xy(1.65, 8.85)
    text!(
        ax, fx, fy + 0.02;
        text = "\"Fall\"",
        fontsize = 16.5, font = :bold, color = col_milestone, align = (:right, :bottom)
    )
    text!(
        ax, fx, fy - 0.03;
        text = "(post-fishery)",
        fontsize = 13.0, font = :italic, color = col_muted, align = (:right, :top)
    )

    # 6. Clean horizontal legend at bottom summarizing outer rings
    leg_entries = [
        LineElement(color = col_4x,     linewidth = 4.6, linestyle = :dash),
        LineElement(color = col_sens,   linewidth = 4.6, linestyle = :dash),
        LineElement(color = col_nens,   linewidth = 4.6, linestyle = :dash),
        LineElement(color = col_survey, linewidth = 4.6, linestyle = :dash)
    ]
    leg_labels = [
        "CFA 4X Fishery (Nov–Mar)",
        "S-ENS Fishery (Apr–Aug)",
        "N-ENS Fishery (May–Aug)",
        "Trawl Survey (Sep–Dec)"
    ]
    Legend(
        fig[4, 1], leg_entries, leg_labels;
        orientation = :horizontal,
        nbanks = 1,
        tellwidth = false,
        framecolor = RGBAf(0.40, 0.45, 0.51, 0.38),
        backgroundcolor = RGBf(0.985, 0.99, 0.995),
        labelsize = 13.2,
        patchsize = (26, 10),
        padding = (12, 12, 6, 6),
        colgap = 18
    )
    rowgap!(fig.layout, 4)

    mkpath(dirname(out_png))
    save(out_png, fig; px_per_unit = 2.0)
    println("Saved seasonal cycles diagram -> $(out_png)")
    return out_png
end

render_seasonal_cycles()

"""
    src/dashboard_widgets.jl

Modular HTML/JS widget builders and CairoMakie panel rendering functions for
the standalone HTML dashboard (`web_dashboard.jl`).

Provides:
- Standardized HTML/JS widget builders:
  - `aoi_coords_widget`: Leaflet domain locator and coordinate picker for the Scotian Shelf.
  - `parameter_steering_sliders_widget`: Two-column simulation controls and biological toggles.
  - `simulation_transport_widget`: Execution transport bar (Start, Step, Pause, Stop, Rewind, interval, duration).
  - `steering_controls_widget`: Combined transport and parameter control panel.
  - `estimate_aoi_bathymetry`: Area bathymetry lookup and bilinear interpolation within ±500 m.
- Reusable, standalone CairoMakie dashboard plotting functions:
  - `plot_dashboard_spatial`: Bottom temperature thermal field with agent particles and explicit grid bounds.
  - `plot_dashboard_abundance`: Dynamic log10 population trajectories with day/year timestamps.
  - `plot_dashboard_stages`: Instar stage abundance lollipop forest glyphs (`stem!`).
  - `plot_dashboard_size_density`: Gaussian kernel density spectra by sex & maturity.
  - `plot_dashboard_ogive`: Realized and theoretical maturity and fishery selectivity.
  - `plot_dashboard_macro`: Annual legal biomass, catch, and fitted macro-ecological models.
  - `plot_dashboard_stock_recruitment`: Realized spawner-recruit pairs with Ricker & Beverton-Holt fits.
"""

using Printf
using CairoMakie
using DataFrames
using Agents
using Statistics
using Interpolations


"""
    extract_ctrl_val(ctrl, key::Symbol, default)

Extract a setting value from `ctrl` whether it is a `Dict{String, Any}`,
`Dict{Symbol, Any}`, `NamedTuple`, or struct. Returns `default` if `ctrl` is
missing, `nothing`, or does not contain `key`.
"""
function extract_ctrl_val(ctrl, key::Symbol, default)
    if ctrl === nothing || ismissing(ctrl)
        return default
    elseif ctrl isa AbstractDict
        skey = string(key)
        haskey(ctrl, skey) && return ctrl[skey]
        haskey(ctrl, key) && return ctrl[key]
        return default
    elseif hasproperty(ctrl, key)
        return getproperty(ctrl, key)
    end
    return default
end

# ------------------------------------------------------------------------------
# 1. Interactive HTML Widget Builders
# ------------------------------------------------------------------------------

"""
    aoi_coords_widget(; default_lon = -59.0, default_lat = 45.0,
                      default_span_km = 50.0, standalone = false) -> String

Construct the HTML and embedded JavaScript string for the interactive area of
interest (AOI) coordinate and bounding box selector on the Scotian Shelf & Gulf domain.
"""
function aoi_coords_widget(;
    default_lon::Float64 = -59.0,
    default_lat::Float64 = 45.0,
    default_span_km::Float64 = 50.0,
    standalone::Bool = false
)
    lon_s = @sprintf("%.2f", default_lon)
    lat_s = @sprintf("%.2f", default_lat)
    lon_abs_s = @sprintf("%.2f", abs(default_lon))
    lat_abs_s = @sprintf("%.2f", abs(default_lat))
    span_s = @sprintf("%.0f", default_span_km)
    lon_hemi = default_lon >= 0.0 ? "E" : "W"
    lat_hemi = default_lat >= 0.0 ? "N" : "S"
    return """
<div style="font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; width: 100%; margin: 0 0 12px 0; background: #ffffff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 12px; box-shadow: 0 1px 3px rgba(0,0,0,0.05); box-sizing: border-box;">
  <div style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px;">
    <span style="font-size: 13px; font-weight: 700; color: #1e293b;">
      Scotian Shelf & Gulf Domain Coordinate Selection (Area of Interest)
    </span>
    <span id="coord_display" style="font-size: 12px; font-family: monospace; color: #0f172a; background: #e2e8f0; padding: 2px 6px; border-radius: 4px; font-weight: 600;">
      Selected: $(lat_abs_s)°$(lat_hemi), $(lon_abs_s)°$(lon_hemi)
    </span>
  </div>

  <div style="position: relative; background: #0f172a; border-radius: 6px; border: 1px solid #334155; overflow: hidden; width: 100%; aspect-ratio: 5 / 4;">
    <div id="aoi_map" style="width: 100%; height: 100%;"></div>
    <div style="position: absolute; bottom: 4px; left: 8px; z-index: 1000; font-size: 10px; color: #cbd5e1; background: rgba(15,23,42,0.85); padding: 3px 8px; border-radius: 4px; pointer-events: none;">
      Click map or drag marker to adjust Area of Interest (AOI)
    </div>
  </div>

  <div style="margin-top: 10px; display: flex; flex-direction: column; gap: 8px;">
    <div style="background: #ffffff; border: 1px solid #cbd5e1; border-radius: 6px; padding: 8px 10px; display: flex; justify-content: space-between; align-items: center; gap: 8px; flex-wrap: wrap;">
      <div style="display: flex; align-items: center; gap: 6px;">
        <span style="font-size: 11px; font-weight: 600; color: #334155;">Longitude (°W):</span>
        <input type="number" id="slider_lon" min="-66.5" max="-56.5" step="0.05" value="$(lon_s)" style="width: 95px; padding: 4px 6px; border: 1px solid #94a3b8; border-radius: 4px; font-family: monospace; font-size: 12px; font-weight: 600; text-align: right; background: #f8fafc;">
      </div>

      <div style="display: flex; align-items: center; gap: 6px;">
        <span style="font-size: 11px; font-weight: 600; color: #334155;">Latitude (°N):</span>
        <input type="number" id="slider_lat" min="42.0" max="48.5" step="0.05" value="$(lat_s)" style="width: 95px; padding: 4px 6px; border: 1px solid #94a3b8; border-radius: 4px; font-family: monospace; font-size: 12px; font-weight: 600; text-align: right; background: #f8fafc;">
      </div>
    </div>

    <div style="display: flex; flex-wrap: wrap; gap: 5px; align-items: center;">
      <span style="font-size: 10px; color: #64748b; font-weight: 600;">Presets:</span>
      <button type="button" class="aoi-preset-btn" data-lon="-59.0" data-lat="45.0" style="font-size: 11px; padding: 3px 8px; border: 1px solid #cbd5e1; border-radius: 4px; background: #f8fafc; cursor: pointer; color: #1e293b; font-weight: 500;">Laurentian</button>
      <button type="button" class="aoi-preset-btn" data-lon="-60.0" data-lat="43.9" style="font-size: 11px; padding: 3px 8px; border: 1px solid #cbd5e1; border-radius: 4px; background: #f8fafc; cursor: pointer; color: #1e293b; font-weight: 500;">Sable Bank</button>
      <button type="button" class="aoi-preset-btn" data-lon="-58.5" data-lat="44.5" style="font-size: 11px; padding: 3px 8px; border: 1px solid #cbd5e1; border-radius: 4px; background: #f8fafc; cursor: pointer; color: #1e293b; font-weight: 500;">Banquereau</button>
      <button type="button" class="aoi-preset-btn" data-lon="-62.8" data-lat="44.0" style="font-size: 11px; padding: 3px 8px; border: 1px solid #cbd5e1; border-radius: 4px; background: #f8fafc; cursor: pointer; color: #1e293b; font-weight: 500;">Emerald</button>
    </div>

    <div style="font-size: 10px; color: #64748b; line-height: 1.3; background: #f8fafc; padding: 4px 8px; border-radius: 4px; border: 1px solid #e2e8f0;">
      Basemap: Esri World Ocean (GEBCO / NOAA). Drag marker or click map to select AOI.
    </div>
  </div>

<script>
(() => {
const container = document.currentScript.parentElement;
const s_lon = container.querySelector('#slider_lon');
const s_lat = container.querySelector('#slider_lat');
const c_disp = container.querySelector('#coord_display');
const mapDiv = container.querySelector('#aoi_map');

// The span is fixed by the widget's configuration, and the bounding box is
// derived from it. The previous literal +/-0.25 degrees ignored the span and
// described a different area on each axis.
let currentSpanKm = $(span_s);

function aoiValue(lon, lat, spanKm) {
  const halfM = spanKm * 1000.0 / 2.0;
  const dlat = halfM / 111139.0;
  const dlon = halfM / Math.max(1000.0, 111139.0 * Math.cos(lat * Math.PI / 180.0));
  const bounds = {
    min_lon: lon - dlon,
    max_lon: lon + dlon,
    min_lat: lat - dlat,
    max_lat: lat + dlat
  };
  return {
    lon: lon, lat: lat, span_km: spanKm,
    min_lon: bounds.min_lon, max_lon: bounds.max_lon,
    min_lat: bounds.min_lat, max_lat: bounds.max_lat,
    bounds: bounds
  };
}

let currentVal = aoiValue($(lon_s), $(lat_s), currentSpanKm);
container.value = currentVal;
if ($(standalone) && window.parent !== window) {
  window.parent.postMessage({ type: 'aoi', value: currentVal }, '*');
}

function updateCoordinates(lon, lat, dispatch = true, updateMarker = true) {
  lon = Math.min(-56.5, Math.max(-66.5, Math.round(lon * 100) / 100));
  lat = Math.min(48.5, Math.max(42.0, Math.round(lat * 100) / 100));

  currentVal = aoiValue(lon, lat, currentSpanKm);

  s_lon.value = lon;
  s_lat.value = lat;
  const lonHemi = lon >= 0 ? "E" : "W";
  const latHemi = lat >= 0 ? "N" : "S";
  c_disp.innerText = `Selected: \${Math.abs(lat).toFixed(2)}°\${latHemi}, \${Math.abs(lon).toFixed(2)}°\${lonHemi}`;

  if (updateMarker && window.aoi_marker) {
    window.aoi_marker.setLatLng([lat, lon]);
  }

  // When location changes, immediately pause the running simulation
  if (dispatch && window._TethysBio_state) {
    let gs = window._TethysBio_state;
    if (typeof gs.pauseSimulation === 'function') {
      gs.pauseSimulation();
    } else {
      gs.simState = "paused";
      if (gs.timer !== null) {
        clearInterval(gs.timer);
        gs.timer = null;
      }
    }
  }

  container.value = currentVal;
  if (dispatch) {
    if ($(standalone) && window.parent !== window) {
      window.parent.postMessage({ type: 'aoi', value: currentVal }, '*');
    }
    container.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
    if (window._TethysBio_state) {
      let gs = window._TethysBio_state;
      if (gs.slidersContainer) {
        gs.slidersContainer.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
      }
      if (gs.transportContainer) {
        gs.transportContainer.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
      }
    }
  }
}

s_lon.addEventListener('input', () => {
  updateCoordinates(parseFloat(s_lon.value), parseFloat(s_lat.value), true, true);
});

s_lon.addEventListener('change', () => {
  updateCoordinates(parseFloat(s_lon.value), parseFloat(s_lat.value), true, true);
});

s_lat.addEventListener('input', () => {
  updateCoordinates(parseFloat(s_lon.value), parseFloat(s_lat.value), true, true);
});

s_lat.addEventListener('change', () => {
  updateCoordinates(parseFloat(s_lon.value), parseFloat(s_lat.value), true, true);
});

container.querySelectorAll('.aoi-preset-btn').forEach(btn => {
  btn.addEventListener('click', (e) => {
    e.preventDefault();
    const pLon = parseFloat(btn.dataset.lon);
    const pLat = parseFloat(btn.dataset.lat);
    updateCoordinates(pLon, pLat, true, true);
  });
});

function initMap() {
  if (typeof L === 'undefined') {
    if (!document.getElementById('leaflet_css')) {
      const link = document.createElement('link');
      link.id = 'leaflet_css';
      link.rel = 'stylesheet';
      link.href = 'https://unpkg.com/leaflet@1.9.4/dist/leaflet.css';
      document.head.appendChild(link);
    }
    const script = document.createElement('script');
    script.src = 'https://unpkg.com/leaflet@1.9.4/dist/leaflet.js';
    script.onload = () => setupLeafletMap();
    document.head.appendChild(script);
  } else {
    setupLeafletMap();
  }
}

function setupLeafletMap() {
  if (mapDiv._leaflet_id) {
    return;
  }

  const domainBounds = [[42.0, -66.5], [48.5, -56.5]];
  const map = L.map(mapDiv, {
    zoomControl: true,
    attributionControl: false
  }).fitBounds(domainBounds, { padding: [6, 6] });

  // 1. Esri World Ocean Base
  const esriOcean = L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/Ocean/World_Ocean_Base/MapServer/tile/{z}/{y}/{x}', {
    maxZoom: 12,
    opacity: 1.0,
    attribution: '&copy; Esri, GEBCO, NOAA'
  });

  // 2. GEBCO Global Bathymetry (WMS)
  const gebcoBathymetry = L.tileLayer.wms('https://wms.gebco.net/mapserv?', {
    layers: 'GEBCO_LATEST',
    format: 'image/png',
    transparent: true,
    version: '1.3.0',
    attribution: '&copy; GEBCO / IHO / IOC-UNESCO'
  });

  // 3. NOAA / Esri National Geographic Topographic & Bathymetric Relief
  const natGeoWorld = L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/NatGeo_World_Map/MapServer/tile/{z}/{y}/{x}', {
    maxZoom: 12,
    attribution: '&copy; National Geographic, Esri'
  });

  // 4. OpenStreetMap Standard
  const osm = L.tileLayer('https://tile.openstreetmap.org/{z}/{x}/{y}.png', {
    maxZoom: 12,
    attribution: '&copy; OpenStreetMap contributors'
  });

  esriOcean.addTo(map);

  const baseMaps = {
    "Esri Ocean Bathymetry": esriOcean,
    "GEBCO Bathymetry (WMS)": gebcoBathymetry,
    "NatGeo Topo / Bathy": natGeoWorld,
    "OpenStreetMap": osm
  };
  L.control.layers(baseMaps, null, { position: 'topright' }).addTo(map);

  // Draggable Crosshair / Target Marker at AOI Center
  const customIcon = L.divIcon({
    className: 'aoi-marker',
    html: `<div style="width: 16px; height: 16px; border-radius: 50%; background: rgba(220, 38, 38, 0.9); border: 2px solid #ffffff; box-shadow: 0 0 6px rgba(0,0,0,0.45); transform: translate(-50%, -50%); cursor: grab;"></div>`,
    iconSize: [0, 0]
  });

  const marker = L.marker([$(lat_s), $(lon_s)], {
    draggable: true,
    icon: customIcon
  }).addTo(map);
  window.aoi_marker = marker;
  window.aoi_map = map;

  // Marker drag handlers
  marker.on('drag', function(e) {
    const latlng = e.target.getLatLng();
    updateCoordinates(latlng.lng, latlng.lat, false, false);
  });

  marker.on('dragend', function(e) {
    const latlng = e.target.getLatLng();
    updateCoordinates(latlng.lng, latlng.lat, true, false);
  });

  // Click on map selects new AOI position
  map.on('click', function(e) {
    updateCoordinates(e.latlng.lng, e.latlng.lat, true, true);
  });

  if (typeof ResizeObserver !== 'undefined') {
    const ro = new ResizeObserver(() => {
      map.invalidateSize();
    });
    ro.observe(mapDiv);
  }
  [80, 250, 600, 1200].forEach(ms => setTimeout(() => {
    map.invalidateSize();
    map.fitBounds(domainBounds, { padding: [6, 6] });
  }, ms));
}

initMap();
updateCoordinates($(lon_s), $(lat_s), false, false);
})();
</script>
</div>
"""
end

"""
    estimate_aoi_bathymetry(lon::Real, lat::Real;
                            span_meters::Real = 1000.0,
                            n_points::Int = 25) -> (; depths, mean_depth, min_depth, max_depth, lons, lats)

Estimate seabed depths over a geographic area centred at `(lon, lat)` spanning
`± span_meters / 2` in both longitude and latitude directions.
At latitude `lat`, 1 degree of latitude corresponds to ~111,139 m, and 1 degree of
longitude corresponds to ~111,139 * cos(lat * π / 180) m.

Searches TethysBio's local data directory and uses continuous interpolation. If data is
missing, defaults to the
regional shelf analytical bathymetry evaluated over the sampled grid offsets.

# Arguments
- `lon::Real`: Center longitude in decimal degrees.
- `lat::Real`: Center latitude in decimal degrees.
- `span_meters::Real`: Total width/height of the bounding square (default: 1000.0 m).
- `n_points::Int`: Number of sample points per axis (default: 25).

# Returns
NamedTuple with:
- `depths::Matrix{Float64}`: `(n_points, n_points)` matrix of seabed depths (m).
- `mean_depth::Float64`: Mean water depth over the bounding square (m).
- `min_depth::Float64`: Minimum water depth over the square (m).
- `max_depth::Float64`: Maximum water depth over the square (m).
- `lons::Vector{Float64}`: Sampled longitude coordinates.
- `lats::Vector{Float64}`: Sampled latitude coordinates.
"""
function estimate_aoi_bathymetry(
    lon::Real,
    lat::Real;
    span_meters::Union{Real, Tuple{Real, Real}} = 1000.0,
    n_points::Union{Int, Tuple{Int, Int}} = 25
)
    span_x, span_y = isa(span_meters, Tuple) ?
        (Float64(span_meters[1]), Float64(span_meters[2])) :
        (Float64(span_meters), Float64(span_meters))
    nx, ny = isa(n_points, Tuple) ? (Int(n_points[1]), Int(n_points[2])) :
                                    (Int(n_points), Int(n_points))
    half_x = span_x / 2.0
    half_y = span_y / 2.0
    lat_deg_len = 111139.0
    lon_deg_len = max(1000.0, 111139.0 * cos(deg2rad(Float64(lat))))

    dlat = half_y / lat_deg_len
    dlon = half_x / lon_deg_len

    lon_pts = range(lon - dlon, lon + dlon; length = nx)
    lat_pts = range(lat - dlat, lat + dlat; length = ny)

    candidate_paths = [
        tethysbio_data_path("environmental", "bathymetry.parquet"),
        tethysbio_data_path("inputs", "bathymetry.parquet"),
        tethysbio_data_path("environmental", "bathymetry.zarr"),
        tethysbio_data_path("environmental", "bathymetry.nc"),
        tethysbio_data_path("inputs", "bathymetry.zarr"),
        tethysbio_data_path("inputs", "bathymetry.nc")
    ]
    c_idx = findfirst(p -> ispath(p), candidate_paths)

    depth_mat = zeros(Float64, nx, ny)
    # One depth convention everywhere: elevation is positive on land and negative
    # in water, so depth is `max(0, -elevation)`. The fallback branches used
    # `abs(elevation)`, which turned +25 m of land into 25 m of water.
    if c_idx !== nothing
        try
            candidate_file = candidate_paths[c_idx]
            ds_bathy = occursin(".nc", candidate_file) ?
                load_environmental_dataset(candidate_file; backend = :ncdatasets) :
                load_environmental_dataset(candidate_file)
            bathy_itp = environmental_bathymetry_interpolator(ds_bathy)
            for j in 1:ny, i in 1:nx
                val = bathy_itp(lon_pts[i], lat_pts[j])
                depth_mat[i, j] = isfinite(val) ? max(0.0, -val) :
                    max(0.0, -scotian_shelf_regional_elevation(lon_pts[i], lat_pts[j]))
            end
        catch err
            @warn "AOI bathymetry could not be read; using the regional shelf approximation." exception =
                err maxlog = 1
            for j in 1:ny, i in 1:nx
                depth_mat[i, j] = max(
                    0.0, -scotian_shelf_regional_elevation(lon_pts[i], lat_pts[j]))
            end
        end
    else
        for j in 1:ny, i in 1:nx
            depth_mat[i, j] = max(
                0.0, -scotian_shelf_regional_elevation(lon_pts[i], lat_pts[j]))
        end
    end

    return (
        depths = depth_mat,
        mean_depth = mean(depth_mat),
        min_depth = minimum(depth_mat),
        max_depth = maximum(depth_mat),
        lons = collect(lon_pts),
        lats = collect(lat_pts)
    )
end

"""
    parameter_steering_sliders_widget(; default_years = 30, default_interval = 10,
                                      defaults = Dict(), standalone = false) -> String

Construct the HTML and embedded JavaScript string for the two-column set of
simulation and environmental sliders, fishery thresholds, and biological process toggles.
Synchronizes with `window._TethysBio_state`; in standalone mode, changes are also
posted to the containing dashboard frame.
"""
function parameter_steering_sliders_widget(;
    default_years::Int = 30,
    default_interval::Int = 10,
    defaults::AbstractDict = Dict{Symbol, Any}(),
    standalone::Bool = false
)
    default_value(key, fallback) = get(defaults, key, fallback)
    unit_meters_default = Float64(default_value(:unit_meters, 1.0))
    raw_grid = default_value(:grid, default_value(:grid_res, default_value(:grid_nx, 1000)))
    grid_default_x = raw_grid isa Tuple ? round(Int, raw_grid[1]) : round(Int, raw_grid)
    raw_grid_y = default_value(:grid_ny, raw_grid isa Tuple ? raw_grid[2] : grid_default_x)
    grid_default_y = round(Int, raw_grid_y)
    temp_offset_default = clamp(Float64(default_value(:temp_offset, 0.0)), -5.0, 5.0)
    temp_multiplier_default = clamp(Float64(default_value(:temp_multiplier, 1.0)), 0.0, 3.0)
    habitat_offset_default = clamp(Float64(default_value(:habitat_offset, 0.0)), -1.0, 1.0)
    habitat_multiplier_default = clamp(Float64(default_value(:habitat_multiplier, 1.0)), 0.0, 3.0)
    food_avail_default = clamp(Float64(default_value(:food_availability, 1.0)), 0.2, 2.5)
    capacity_density_default = clamp(Float64(default_value(:benthic_carrying_capacity_density, 6000.0)), 1000.0, 20000.0)
    crowding_box_default = max(0, round(Int, default_value(:local_crowding_box_size, 0)))
    temp_pref_min_default = Float64(default_value(:temp_pref_min, -1.5))
    temp_pref_opt_default = Float64(default_value(:temp_pref_opt, 5.0))
    temp_pref_max_default = Float64(default_value(:temp_pref_max, 10.0))
    depth_opt_default = max(25.0, Float64(default_value(:depth_opt, 200.0)))
    depth_sigma_default = max(10.0, Float64(default_value(:depth_sigma, 100.0)))
    max_move_default = max(0.0, Float64(default_value(:max_move_m_per_year, 7300.0)))
    fishing_start_default = clamp(round(Int, default_value(:fishing_season_start, 90)), 1, 365)
    fishing_end_default = clamp(round(Int, default_value(:fishing_season_end, 150)), 1, 365)
    fishing_rate_default = clamp(Float64(default_value(:fishing_harvest_rate_annual, 0.0)), 0.0, 0.99)
    legal_size_default = clamp(Float64(default_value(:legal_size_male, 95.0)), 70.0, 105.0)
    layer_default = Symbol(default_value(:background_layer, :depth))
    toggle_defaults = Dict(
        :energetics => Bool(default_value(:use_energetics, true)),
        :thermal => Bool(default_value(:use_thermal_stress, true)),
        :cannibalism => Bool(default_value(:use_cannibalism, false)),
        :senescence => Bool(default_value(:use_senescence, true)),
        :movement => Bool(default_value(:use_movement, true)),
        :reproduction => Bool(default_value(:use_reproduction, true)),
        :degree_days => Bool(default_value(:use_degree_days, true)),
        :molting => Bool(default_value(:use_molting, true)),
        :spermatheca => Bool(default_value(:use_spermatheca, true)),
        :directed_movement => Bool(default_value(:use_directed_movement, true))
    )
    return """
<div style="font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif;
            background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 8px; padding: 14px; margin: 12px 0; width: 100%; box-sizing: border-box;">
  
  <div style="display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 12px;">
    <!-- Group 1: Grid & Spatial Habitat -->
    <div style="background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px;">
      <div style="font-weight: 700; font-size: 13px; color: #1e293b; margin-bottom: 10px; border-bottom: 2px solid #cbd5e1; padding-bottom: 4px;">
        Grid & Spatial Habitat
      </div>

      <div title="Number of grid cells along the X axis of the spatial simulation domain." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Grid X (cells):</span>
        <input type="number" id="ctrl_grid" min="20" max="2000" step="10" value="$(grid_default_x)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Number of grid cells along the Y axis of the spatial simulation domain." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Grid Y (cells):</span>
        <input type="number" id="ctrl_grid_y" min="20" max="2000" step="10" value="$(grid_default_y)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Physical width of each grid cell in meters; scales movement step size and domain area." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Grid Unit / Cell Size (m):</span>
        <input type="number" id="ctrl_unit_meters" min="0.5" max="100.0" step="0.5" value="$(unit_meters_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Optimal seabed depth (m) for benthic snow crab habitat suitability (HSI = 1 peak; open-ended deeper)." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Depth Opt (m):</span>
        <input type="number" id="ctrl_depth_opt" min="25" max="1000" step="10" value="$(round(Int, depth_opt_default))" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Gaussian width (m) of the shallow depth suitability taper below Depth Opt." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Depth Sigma (m):</span>
        <input type="number" id="ctrl_depth_sigma" min="10" max="500" step="10" value="$(round(Int, depth_sigma_default))" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Maximum annual movement budget (m/yr) converted into daily habitat taxis step distance." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Max Movement (m/yr):</span>
        <input type="number" id="ctrl_max_move" min="0" max="50000" step="50" value="$(round(Int, max_move_default))" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Environmental raster layer displayed behind agents in the Spatial Habitat map." style="display: flex; justify-content: space-between; align-items: center; margin-top: 6px; cursor: help;">
        <span style="font-size: 11px; font-weight: 600; color: #334155;">Background Layer:</span>
        <select id="ctrl_layer" style="padding: 2px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-size: 11px;">
          <option value="depth" $(layer_default === :depth ? "selected" : "")>Seabed Depth (m)</option>
          <option value="temperature" $(layer_default === :temperature ? "selected" : "")>Bottom Temperature</option>
          <option value="habitat_quality" $(layer_default === :habitat_quality ? "selected" : "")>Habitat Quality (HSI)</option>
        </select>
      </div>
    </div>

    <!-- Group 2: Thermal Environment -->
    <div style="background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px;">
      <div style="font-weight: 700; font-size: 13px; color: #1e293b; margin-bottom: 10px; border-bottom: 2px solid #cbd5e1; padding-bottom: 4px;">
        Thermal Environment
      </div>

      <div title="Constant temperature shift (°C) added to the seasonal bottom temperature climatology." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Base Temp Offset (°C):</span>
        <input type="number" id="ctrl_temp_offset" min="-5.0" max="5.0" step="0.1" value="$(temp_offset_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Scaling factor applied to the seasonal bottom temperature amplitude." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Seasonal Temp Multiplier:</span>
        <input type="number" id="ctrl_temp_mult" min="0.0" max="3.0" step="0.05" value="$(temp_multiplier_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Lower temperature bound (°C) where thermal habitat suitability tapers to zero." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Temp Pref Min (°C):</span>
        <input type="number" id="ctrl_temp_pref_min" min="-5.0" max="15.0" step="0.5" value="$(temp_pref_min_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Optimal bottom temperature (°C) for peak thermal habitat suitability." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Temp Pref Opt (°C):</span>
        <input type="number" id="ctrl_temp_pref_opt" min="-2.0" max="20.0" step="0.5" value="$(temp_pref_opt_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Upper exclusion temperature (°C) above which thermal habitat suitability is zero." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Temp Pref Max (°C):</span>
        <input type="number" id="ctrl_temp_pref_max" min="0.0" max="25.0" step="0.5" value="$(temp_pref_max_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>
    </div>

    <!-- Group 3: Habitat & Carrying Capacity -->
    <div style="background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px;">
      <div style="font-weight: 700; font-size: 13px; color: #1e293b; margin-bottom: 10px; border-bottom: 2px solid #cbd5e1; padding-bottom: 4px;">
        Habitat & Carrying Capacity
      </div>

      <div title="Additive offset applied to computed cell Habitat Suitability Index (HSI)." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Habitat Suitability Offset:</span>
        <input type="number" id="ctrl_hab_offset" min="-1.0" max="1.0" step="0.05" value="$(habitat_offset_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Multiplicative scaling factor applied to cell Habitat Suitability Index (HSI)." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Habitat Multiplier:</span>
        <input type="number" id="ctrl_hab_mult" min="0.0" max="3.0" step="0.05" value="$(habitat_multiplier_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Scaling multiplier for benthic food availability driving bioenergetic intake and taxis." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Food Availability Multiplier:</span>
        <input type="number" id="ctrl_food_avail" min="0.2" max="2.5" step="0.05" value="$(food_avail_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Reference benthic carrying capacity (Total No./km²) for the empirically measured size fraction (instars 8+, stage ≥ 11, and mature crabs); regulates density-dependent baseline mortality when abundance exceeds K." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Carrying Capacity (Total No./km²):</span>
        <input type="number" id="ctrl_k_density" min="1000" max="20000" step="500" value="$(round(Int, capacity_density_default))" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>

      <div title="Local crowding box width B in grid cells (0 = auto 1/5 of grid resolution). Triggers elevated crowding mortality and dispersal when local density exceeds carrying capacity." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
        <span style="font-size: 11px; color: #334155;">Crowding Box B (cells, 0=G/5):</span>
        <input type="number" id="ctrl_crowding_box" min="0" max="2000" step="10" value="$(crowding_box_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
      </div>
    </div>

    <!-- Group 4: Commercial Fishery & Biological Processes -->
    <div style="display: flex; flex-direction: column; gap: 12px;">
      <div style="background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px;">
        <div style="font-weight: 700; font-size: 13px; color: #1e293b; margin-bottom: 10px; border-bottom: 2px solid #cbd5e1; padding-bottom: 4px;">
          Commercial Fishery
        </div>

        <div title="Day of year (1–365) when the commercial snow crab fishing season opens." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
          <span style="font-size: 11px; color: #334155;">Fishing Start (Day):</span>
          <input type="number" id="ctrl_fish_start" min="1" max="365" step="1" value="$(fishing_start_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
        </div>

        <div title="Day of year (1–365) when the commercial snow crab fishing season closes." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
          <span style="font-size: 11px; color: #334155;">Fishing End (Day):</span>
          <input type="number" id="ctrl_fish_end" min="1" max="365" step="1" value="$(fishing_end_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
        </div>

        <div title="Target finite annual harvest rate (0–0.99), rescaled internally to a daily fishing hazard over the active fishing season." style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; cursor: help;">
          <span style="font-size: 11px; color: #334155;">Annual Harvest Rate:</span>
          <input type="number" id="ctrl_fish_rate" min="0.0" max="0.99" step="0.01" value="$(fishing_rate_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
        </div>

        <div title="Minimum carapace width (mm) at 50% gear selectivity for commercial male harvest." style="display: flex; justify-content: space-between; align-items: center; cursor: help;">
          <span style="font-size: 11px; color: #334155;">Legal Male Size (mm):</span>
          <input type="number" id="ctrl_legal_size" min="70.0" max="105.0" step="1.0" value="$(legal_size_default)" style="width: 75px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace; font-size: 11px; text-align: right;">
        </div>
      </div>

      <div style="background: #ffffff; border: 1px solid #e2e8f0; border-radius: 6px; padding: 12px; flex-grow: 1;">
        <div style="font-weight: 700; font-size: 13px; color: #1e293b; margin-bottom: 10px; border-bottom: 2px solid #cbd5e1; padding-bottom: 4px;">
          Biological Processes
        </div>

        <div style="display: grid; grid-template-columns: 1fr 1fr; gap: 8px; font-size: 11px;">
          <label title="Enable Kleiber metabolic maintenance, Holling Type II intake, and starvation/molt energetics." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_energetics" $(toggle_defaults[:energetics] ? "checked" : "")>
            <span>Bioenergetics</span>
          </label>
          <label title="Enable elevated mortality and ecdysial inhibition above thermal stress thresholds." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_thermal" $(toggle_defaults[:thermal] ? "checked" : "")>
            <span>Thermal Stress</span>
          </label>
          <label title="Enable size-dependent cannibalism mortality on small benthic juveniles (< 35 mm)." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_cannibalism" $(toggle_defaults[:cannibalism] ? "checked" : "")>
            <span>Cannibalism</span>
          </label>
          <label title="Enable exponential post-terminal-molt mortality after 3 years of shell age." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_senescence" $(toggle_defaults[:senescence] ? "checked" : "")>
            <span>Senescence</span>
          </label>
          <label title="Enable directed softmax habitat taxis (vs. undirected aquatic random walk)." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_movement" $(toggle_defaults[:movement] ? "checked" : "")>
            <span>Taxis Movement</span>
          </label>
          <label title="Enable annual female egg extrusion, fecundity senescence, and larval cohort seeding." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_reproduction" $(toggle_defaults[:reproduction] ? "checked" : "")>
            <span>Reproduction</span>
          </label>
          <label title="Require accumulated physiological degree-days before a cohort or individual can molt." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_degree_days" $(toggle_defaults[:degree_days] ? "checked" : "")>
            <span>Degree-Days</span>
          </label>
          <label title="Enable ecdysis and post-growth morphometric expansion." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_molting" $(toggle_defaults[:molting] ? "checked" : "")>
            <span>Molting</span>
          </label>
          <label title="Enable multi-clutch spermathecal storage." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_spermatheca" $(toggle_defaults[:spermatheca] ? "checked" : "")>
            <span>Spermatheca</span>
          </label>
          <label title="Bias movement by habitat suitability (off = uniform aquatic random walk)." style="display: flex; align-items: center; gap: 6px; cursor: help;">
            <input type="checkbox" id="tog_directed_movement" $(toggle_defaults[:directed_movement] ? "checked" : "")>
            <span>Directed Movement</span>
          </label>
        </div>
      </div>
    </div>
  </div>

<script>
(() => {
const container = document.currentScript.parentElement;

const c_grid = container.querySelector('#ctrl_grid');
const c_grid_y = container.querySelector('#ctrl_grid_y');
const c_unit_meters = container.querySelector('#ctrl_unit_meters');
const c_toffset = container.querySelector('#ctrl_temp_offset');
const c_tmult = container.querySelector('#ctrl_temp_mult');
const c_hab_offset = container.querySelector('#ctrl_hab_offset');
const c_hab_mult = container.querySelector('#ctrl_hab_mult');
const c_food_avail = container.querySelector('#ctrl_food_avail');
const c_k_density = container.querySelector('#ctrl_k_density');
const c_crowding_box = container.querySelector('#ctrl_crowding_box');
const c_temp_pref_min = container.querySelector('#ctrl_temp_pref_min');
const c_temp_pref_opt = container.querySelector('#ctrl_temp_pref_opt');
const c_temp_pref_max = container.querySelector('#ctrl_temp_pref_max');
const c_depth_opt = container.querySelector('#ctrl_depth_opt');
const c_depth_sigma = container.querySelector('#ctrl_depth_sigma');
const c_max_move = container.querySelector('#ctrl_max_move');
const c_layer = container.querySelector('#ctrl_layer');
const c_fstart = container.querySelector('#ctrl_fish_start');
const c_fend = container.querySelector('#ctrl_fish_end');
const c_frate = container.querySelector('#ctrl_fish_rate');
const c_lsize = container.querySelector('#ctrl_legal_size');

const t_energetics = container.querySelector('#tog_energetics');
const t_thermal = container.querySelector('#tog_thermal');
const t_cannibalism = container.querySelector('#tog_cannibalism');
const t_senescence = container.querySelector('#tog_senescence');
const t_movement = container.querySelector('#tog_movement');
const t_reproduction = container.querySelector('#tog_reproduction');
const t_degree_days = container.querySelector('#tog_degree_days');
const t_molting = container.querySelector('#tog_molting');
const t_spermatheca = container.querySelector('#tog_spermatheca');
const t_directed_movement = container.querySelector('#tog_directed_movement');

if (!window._TethysBio_state) {
  window._TethysBio_state = {
    simState: "stopped",
    currentSimDay: 0,
    timer: null,
    tick: 0,
    update_interval: $(default_interval),
    sim_years: $(default_years),
    activeContainer: null,
    slidersContainer: null,
    transportContainer: null
  };
}

let s = window._TethysBio_state;
s.slidersContainer = container;

function getSlidersState() {
  const toff = parseFloat(c_toffset.value);
  const tmult = parseFloat(c_tmult.value);
  const hab_off = parseFloat(c_hab_offset.value);
  const hab_m = parseFloat(c_hab_mult.value);
  const favail = parseFloat(c_food_avail ? c_food_avail.value : 1.0);
  const kdensity = parseFloat(c_k_density ? c_k_density.value : 6000.0);
  return {
    sim_status: s.simState,
    current_day: s.currentSimDay,
    tick: ++s.tick,
    update_interval: s.update_interval || $(default_interval),
    sim_years: s.sim_years || $(default_years),
    grid_nx: parseInt(c_grid.value),
    grid_ny: parseInt(c_grid_y ? c_grid_y.value : c_grid.value),
    unit_meters: parseFloat(c_unit_meters ? c_unit_meters.value : 1.0),
    temp_offset: toff,
    temp_multiplier: tmult,
    habitat_offset: hab_off,
    habitat_multiplier: hab_m,
    background_layer: c_layer.value,
    food_availability: favail,
    benthic_carrying_capacity_density: kdensity,
    local_crowding_box_size: parseInt(c_crowding_box ? c_crowding_box.value : 0),
    temp_pref_min: parseFloat(c_temp_pref_min ? c_temp_pref_min.value : -1.5),
    temp_pref_opt: parseFloat(c_temp_pref_opt ? c_temp_pref_opt.value : 5.0),
    temp_pref_max: parseFloat(c_temp_pref_max ? c_temp_pref_max.value : 10.0),
    depth_opt: parseFloat(c_depth_opt ? c_depth_opt.value : 200.0),
    depth_sigma: parseFloat(c_depth_sigma ? c_depth_sigma.value : 100.0),
    max_move_m_per_year: parseFloat(c_max_move ? c_max_move.value : 7300.0),
    fishing_season_start: parseFloat(c_fstart.value),
    fishing_season_end: parseFloat(c_fend.value),
    fishing_rate: parseFloat(c_frate.value),
    legal_size: parseFloat(c_lsize.value),
    use_energetics: t_energetics.checked,
    use_thermal_stress: t_thermal.checked,
    use_cannibalism: t_cannibalism.checked,
    use_senescence: t_senescence.checked,
    use_movement: t_movement.checked,
    use_reproduction: t_reproduction.checked,
    use_degree_days: t_degree_days.checked,
    use_molting: t_molting.checked,
    use_spermatheca: t_spermatheca.checked,
    use_directed_movement: t_directed_movement.checked
  };
}

function updateSliders() {
  container.value = getSlidersState();
  container.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
  if ($(standalone) && window.parent !== window) {
    window.parent.postMessage({ type: 'parameters', value: container.value }, '*');
  }
  if (s.transportContainer) {
    s.transportContainer.value = getSlidersState();
    s.transportContainer.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
  }
}

[c_grid, c_grid_y, c_unit_meters, c_toffset, c_tmult, c_hab_offset, c_hab_mult, c_food_avail, c_k_density, c_crowding_box, c_temp_pref_min, c_temp_pref_opt, c_temp_pref_max, c_depth_opt, c_depth_sigma, c_max_move, c_fstart, c_fend, c_frate, c_lsize].forEach(el => {
  if (el) {
    el.addEventListener('input', updateSliders);
    el.addEventListener('change', updateSliders);
  }
});
[c_layer, t_energetics, t_thermal, t_cannibalism, t_senescence, t_movement, t_reproduction, t_degree_days, t_molting, t_spermatheca, t_directed_movement].forEach(el => {
  el.addEventListener('change', updateSliders);
});

container.value = getSlidersState();
})();
</script>
</div>
"""
end

"""
    simulation_transport_widget(; default_interval = 10, default_years = 30) -> String

Construct the standalone HTML and embedded JavaScript string for the transport controls
(Start, Step, Pause, Stop/Reset, Rewind, Update Interval, and Duration in Years).
Positioned below Model Initialization to steer the simulation execution loop.

The standalone web dashboard renders its own inline transport controls; this widget
is provided for embedding in external pages.
"""
function simulation_transport_widget(;
    default_interval::Int = 10,
    default_years::Int = 30,
    standalone::Bool = false
)
    return """
<div style="font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif;
            background: #ffffff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 14px 18px; margin: 0 0 12px 0; width: 100%; box-shadow: 0 1px 3px rgba(0,0,0,0.05);">
  <div style="display: flex; justify-content: space-between; align-items: center; margin-bottom: 10px;">
    <span style="font-weight: 700; font-size: 14px; color: #0f172a;">Simulation Execution & Sequence Controls</span>
    <span id="status_pill" style="font-size: 12px; font-weight: 600; padding: 3px 10px; border-radius: 12px; background: #e2e8f0; color: #475569;">
      Ready (Pending Start)
    </span>
  </div>
  
  <div style="display: flex; gap: 10px; align-items: center; flex-wrap: wrap;">
    <button type="button" id="btn_start" style="background: #16a34a; color: white; border: none; border-radius: 4px; padding: 6px 14px; font-weight: 600; cursor: pointer; font-size: 13px;">
      ▶ Start
    </button>
    <button type="button" id="btn_step" style="background: #0284c7; color: white; border: none; border-radius: 4px; padding: 6px 14px; font-weight: 600; cursor: pointer; font-size: 13px;">
      ▶❚ Step
    </button>
    <button type="button" id="btn_pause" style="background: #d97706; color: white; border: none; border-radius: 4px; padding: 6px 14px; font-weight: 600; cursor: pointer; font-size: 13px;">
      ⏸ Pause
    </button>
    <button type="button" id="btn_stop" style="background: #dc2626; color: white; border: none; border-radius: 4px; padding: 6px 14px; font-weight: 600; cursor: pointer; font-size: 13px;">
      ⏹ Stop / Reset
    </button>
    
    <div style="display: flex; align-items: center; gap: 6px; margin-left: 8px; font-size: 12px; color: #334155;">
      <span>Rewind / Target Day:</span>
      <input type="number" id="ctrl_rewind_day" min="0" max="36500" value="0" style="width: 70px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace;">
      <button type="button" id="btn_rewind" style="background: #3b82f6; color: white; border: none; border-radius: 4px; padding: 4px 10px; font-weight: 500; cursor: pointer; font-size: 12px;">
        Rewind
      </button>
    </div>

    <div style="display: flex; align-items: center; gap: 6px; margin-left: 8px; font-size: 12px; color: #334155;">
      <span>Update Step (days):</span>
      <input type="number" id="ctrl_update_interval" min="1" max="180" value="$(default_interval)" style="width: 55px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace;">
    </div>

    <div style="display: flex; align-items: center; gap: 6px; margin-left: 8px; font-size: 12px; color: #334155;">
      <span>Duration (Years):</span>
      <input type="number" id="ctrl_years" min="1" max="100" step="1" value="$(default_years)" style="width: 55px; padding: 3px 6px; border: 1px solid #cbd5e1; border-radius: 4px; font-family: monospace;">
    </div>
  </div>

<script>
(() => {
const container = document.currentScript.parentElement;

const c_years = container.querySelector('#ctrl_years');
const inp_interval = container.querySelector('#ctrl_update_interval');
const btn_start = container.querySelector('#btn_start');
const btn_step = container.querySelector('#btn_step');
const btn_pause = container.querySelector('#btn_pause');
const btn_stop = container.querySelector('#btn_stop');
const btn_rewind = container.querySelector('#btn_rewind');
const inp_rewind = container.querySelector('#ctrl_rewind_day');
const status_pill = container.querySelector('#status_pill');

if (!window._TethysBio_state) {
  window._TethysBio_state = {
    simState: "stopped",
    currentSimDay: 0,
    timer: null,
    tick: 0,
    update_interval: $(default_interval),
    sim_years: $(default_years),
    activeContainer: null,
    slidersContainer: null,
    transportContainer: null
  };
}

let s = window._TethysBio_state;
s.transportContainer = container;

if (s.currentSimDay > 0) {
  inp_rewind.value = s.currentSimDay;
}

function getTransportState() {
  const years = Math.max(1, parseInt(c_years.value) || $(default_years));
  const interval = Math.max(1, parseInt(inp_interval.value) || $(default_interval));
  s.sim_years = years;
  s.update_interval = interval;
  
  let baseState = {};
  if (s.slidersContainer && s.slidersContainer.value) {
    baseState = s.slidersContainer.value;
  }
  return Object.assign({}, baseState, {
    sim_status: s.simState,
    current_day: s.currentSimDay,
    tick: ++s.tick,
    update_interval: interval,
    sim_years: years
  });
}

function updateBadge() {
  if (!status_pill) return;
  if (s.simState === "running") {
    status_pill.innerText = `Running (Day \${s.currentSimDay})`;
    status_pill.style.background = "#dcfce7";
    status_pill.style.color = "#15803d";
  } else if (s.simState === "paused") {
    status_pill.innerText = `Paused at Day \${s.currentSimDay}`;
    status_pill.style.background = "#fef3c7";
    status_pill.style.color = "#b45309";
  } else {
    status_pill.innerText = `Stopped / Ready (Day \${s.currentSimDay})`;
    status_pill.style.background = "#f1f5f9";
    status_pill.style.color = "#475569";
  }
}

function dispatchTransportChange() {
  const state = getTransportState();
  container.value = state;
  container.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
  if (s.slidersContainer) {
    s.slidersContainer.value = state;
    s.slidersContainer.dispatchEvent(new CustomEvent('input', { bubbles: true, composed: true }));
  }
  if ($(standalone) && window.parent !== window) {
    window.parent.postMessage({ type: 'transport', value: state }, '*');
  }
}

function clearTimer() {
  if (s.timer !== null) {
    clearInterval(s.timer);
    s.timer = null;
  }
}

function advanceStep(force = false) {
  const maxDay = (parseInt(c_years.value) || $(default_years)) * 365;
  const interval = Math.max(1, parseInt(inp_interval.value) || $(default_interval));
  if (s.currentSimDay >= maxDay && !force) {
    s.simState = "paused";
    clearTimer();
    updateBadge();
    dispatchTransportChange();
    return;
  }
  s.currentSimDay = Math.min(maxDay, s.currentSimDay + interval);
  inp_rewind.value = s.currentSimDay;
  updateBadge();
  dispatchTransportChange();
}

btn_start.onclick = () => {
  s.simState = "running";
  updateBadge();
  clearTimer();
  advanceStep();
  s.timer = setInterval(() => {
    if (s.simState === "running") {
      advanceStep();
    } else {
      clearTimer();
    }
  }, 1000);
};

function pauseSimulation() {
  s.simState = "paused";
  clearTimer();
  updateBadge();
  dispatchTransportChange();
}

s.pauseSimulation = pauseSimulation;

btn_step.onclick = () => {
  clearTimer();
  s.simState = "paused";
  advanceStep(true);
};

btn_pause.onclick = () => {
  pauseSimulation();
};

btn_stop.onclick = () => {
  s.simState = "stopped";
  clearTimer();
  s.currentSimDay = 0;
  inp_rewind.value = 0;
  updateBadge();
  dispatchTransportChange();
};

btn_rewind.onclick = () => {
  clearTimer();
  const target = Math.max(0, parseInt(inp_rewind.value) || 0);
  s.currentSimDay = target;
  s.simState = target === 0 ? "stopped" : "paused";
  updateBadge();
  dispatchTransportChange();
};

c_years.addEventListener('change', () => {
  s.sim_years = Math.max(1, parseInt(c_years.value) || $(default_years));
  dispatchTransportChange();
});

inp_interval.addEventListener('change', () => {
  s.update_interval = Math.max(1, parseInt(inp_interval.value) || $(default_interval));
  dispatchTransportChange();
});

container.value = getTransportState();
updateBadge();
})();
</script>
</div>
"""
end

"""
    steering_controls_widget(; default_interval = 10, default_years = 30) -> String

Backward-compatible combined steering control panel combining execution bar
and parameter sliders. Defaults to 10 days step and 30 years duration.

The standalone web dashboard renders its own inline controls; this widget is
provided for embedding in external pages.
"""
function steering_controls_widget(; default_interval::Int = 10, default_years::Int = 30)
    return """
<div>
  $(simulation_transport_widget(default_interval = default_interval, default_years = default_years))
  $(parameter_steering_sliders_widget(default_interval = default_interval, default_years = default_years))
</div>
"""
end



# Dashboard CairoMakie plot builders
include("dashboard_plots.jl")

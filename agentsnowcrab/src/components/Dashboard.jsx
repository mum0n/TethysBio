import React, { useState, useEffect, useMemo } from 'react';
import Plot from 'react-plotly.js';
import { useStore } from '../store/simulationStore.js';
import {
  STAGE_LABELS,
  fitStockRecruitment,
  fitSchaefer,
  fitDelayDifference,
  fitGeneralizedLeslieModel,
  evaluatePopulationCriteria,
  bottomTemperature,
  habitatSuitability,
  seasonalBottomTemperatureCycle,
} from '../model/Analytics.js';
import { SCOTIAN_SHELF_GEO } from '../data/scotianShelfGeo.js';
import { scotianShelfDepth } from '../model/Model.js';

const ETOPO_DEPTH_MATRIX = Array.from({ length: SCOTIAN_SHELF_GEO.ny }, (_, j) =>
  Array.from({ length: SCOTIAN_SHELF_GEO.nx }, (__, i) => {
    const z = SCOTIAN_SHELF_GEO.z[j * SCOTIAN_SHELF_GEO.nx + i];
    return z > 0 ? Math.min(600, z) : null;
  }),
);

export default function Dashboard() {
  const [activeTab, setActiveTab] = useState(1);

  const {
    aoi,
    setAOI,
    exclusionBoxes,
    setExclusionBox,
    clearExclusionBoxes,
    model,
    day,
    status,
    running,
    history,
    annual,
    stageCounts,
    stepDays,
    durationYears,
    rewindDays,
    horizonDays,
    backgroundLayer,
    setBackgroundLayer,
    setStepDays,
    setDurationYears,
    setRewindDays,
    initialize,
    step,
    start,
    pause,
    stop,
    rewind,
    updateParam,
    params,
  } = useStore();

  useEffect(() => {
    if (!model) initialize();
  }, [model, initialize]);

  const agents = model?.agents ?? [];
  const gsz = model?.gridSize || 1000;
  const mpa = exclusionBoxes?.[0] || null;

  // Canonical 7 biological classes with reduced sizes
  const larvaeAgents = agents.filter((a) => (a.stage || 4) <= 3 || a.sex === 'undifferentiated');
  const immFemales = agents.filter((a) => (a.stage || 4) > 3 && a.sex === 'female' && !a.mature);
  const immMales = agents.filter((a) => (a.stage || 4) > 3 && a.sex === 'male' && !a.mature);
  const matFemales = agents.filter((a) => a.sex === 'female' && a.mature && !a.eggs);
  const oviFemales = agents.filter((a) => a.sex === 'female' && a.eggs > 0);
  const legalThresh = params.fishery?.legal_size_male || 95.0;
  const sublegalMatMales = agents.filter((a) => a.sex === 'male' && a.mature && a.cw < legalThresh);
  const legalMatMales = agents.filter((a) => a.sex === 'male' && a.mature && a.cw >= legalThresh);

  // Background Raster Matrix for Spatial Habitat Map (AOI environmental grid)
  const spatialMatrix = useMemo(() => {
    if (!model?.env) return null;

    const nr = model.env.resolution || 50;
    const raw =
      backgroundLayer === 'depth'
        ? model.env.depth
        : backgroundLayer === 'temperature'
          ? model.env.temperature
          : model.env.hsi;
    if (!raw) return null;

    const mat = [];
    for (let j = 0; j < nr; j++) {
      const row = [];
      for (let i = 0; i < nr; i++) {
        const v = raw[j * nr + i];
        row.push(backgroundLayer === 'depth' && v <= 0 ? null : v);
      }
      mat.push(row);
    }
    return {
      mat,
      x: Array.from({ length: nr }, (_, i) => (i / (nr - 1)) * gsz),
      y: Array.from({ length: nr }, (_, j) => (j / (nr - 1)) * gsz),
    };
  }, [model, backgroundLayer, gsz, day]);

  // Seasonal Bottom Temperature Climatology calculation (Tab 1 Right Panel)
  const tempCycle = useMemo(() => {
    const depth = aoi.depth || scotianShelfDepth(aoi.longitude, aoi.latitude);
    const toff = params.environment?.temp_offset || 0.0;
    const tmult = params.environment?.temp_multiplier || 1.0;
    return seasonalBottomTemperatureCycle(aoi.longitude, aoi.latitude, depth, toff, tmult, 80.0);
  }, [aoi, params]);

  // Environmental driver distributions
  const gridDepths = useMemo(() => (model?.env?.depth ? Array.from(model.env.depth) : []), [model, day]);
  const gridTemps = useMemo(() => (model?.env?.temperature ? Array.from(model.env.temperature) : []), [model, day]);
  const gridHsis = useMemo(() => (model?.env?.hsi ? Array.from(model.env.hsi) : []), [model, day]);

  // Fixed climatology bounds for bottom temperature (shared by Spatial Habitat & Environmental Distributions)
  const tempClimatologyBounds = useMemo(() => {
    const temps = tempCycle?.temps || [];
    if (temps.length > 0) {
      const tMin = temps.reduce((a, b) => (b < a ? b : a), Infinity);
      const tMax = temps.reduce((a, b) => (b > a ? b : a), -Infinity);
      return { zmin: tMin, zmax: tMax > tMin ? tMax : tMin + 1.0 };
    }
    return { zmin: -1.0, zmax: 8.0 };
  }, [tempCycle]);

  // Fixed color-scale bounds for Tab 2 Spatial Habitat map
  const spatialColorBounds = useMemo(() => {
    if (backgroundLayer === 'hsi' || backgroundLayer === 'habitat_quality') {
      return { zmin: 0.0, zmax: 1.0 };
    }
    if (backgroundLayer === 'temperature') {
      return tempClimatologyBounds;
    }
    const oceanDepths = gridDepths.filter((d) => d > 0);
    if (oceanDepths.length > 0) {
      const dMin = oceanDepths.reduce((a, b) => (b < a ? b : a), Infinity);
      const dMax = oceanDepths.reduce((a, b) => (b > a ? b : a), -Infinity);
      return { zmin: dMin, zmax: dMax > dMin ? dMax : dMin + 10.0 };
    }
    return { zmin: 0.0, zmax: 400.0 };
  }, [backgroundLayer, tempClimatologyBounds, gridDepths]);

  // Sizes for ogives & densities
  const sizes = useMemo(() => Array.from({ length: 140 }, (_, i) => 20 + i), []);
  const mParam = params.maturity || {};
  const legalSize = params.fishery?.legal_size_male || 95.0;

  const theoryMatMale = sizes.map((cw) => {
    if (cw < (mParam.maturity_size_gate || 35.0)) return 0.0;
    const z = (mParam.maturity_slope_male || 6.9957) * (Math.log(cw) - Math.log(mParam.maturity_l50_male || 91.8));
    return 1.0 / (1.0 + Math.exp(-z));
  });

  const theoryMatFemale = sizes.map((cw) => {
    if (cw < (mParam.maturity_size_gate || 35.0)) return 0.0;
    const z = (mParam.maturity_slope_female || 12.9812) * (Math.log(cw) - Math.log(mParam.maturity_l50_female || 51.6));
    return 1.0 / (1.0 + Math.exp(-z));
  });

  const selectivity = sizes.map((cw) => 1.0 / (1.0 + Math.exp(-0.25 * (cw - legalSize))));

  const empiricalOgive = useMemo(() => {
    const computeSexOgive = (sex) => {
      const bins = {};
      for (let b = 20; b <= 150; b += 10) bins[b] = { total: 0, mature: 0 };
      for (const a of agents) {
        if (a.alive === false || a.sex !== sex || (a.stage || 4) <= 3) continue;
        const b = Math.min(150, Math.max(20, Math.floor(a.cw / 10) * 10));
        if (bins[b]) {
          bins[b].total += 1;
          if (a.mature) bins[b].mature += 1;
        }
      }
      const x = [];
      const y = [];
      for (let b = 20; b <= 150; b += 10) {
        if (bins[b].total >= 2) {
          x.push(b + 5);
          y.push(bins[b].mature / bins[b].total);
        }
      }
      return { x, y };
    };
    return {
      male: computeSexOgive('male'),
      female: computeSexOgive('female'),
    };
  }, [agents]);

  // Macro-ecological model fits (Tab 4)
  const macroFits = useMemo(() => {
    if (!annual || annual.length < 3) return null;
    const times = annual.map((a) => a.year);
    const biomasses = annual.map((a) => a.legal_biomass_kg);
    const catches = annual.map((a) => a.annual_catch_kg);
    const schaefer = fitSchaefer(times, biomasses, catches);
    const delayDiff = fitDelayDifference(times, biomasses, catches, 1);
    return { times, biomasses, catches, schaefer, delayDiff };
  }, [annual]);

  // Stock-recruitment fitting (Tab 4): pairs year t Female SSB (kg) against year t+1 lagged Stage-4 recruits
  // (falling back to contemporaneous pairs when fewer than 2 lagged cohorts are available).
  const srFits = useMemo(() => {
    if (!annual || annual.length < 2) return null;
    const laggedPairs = [];
    for (let i = 0; i < annual.length - 1; i++) {
      const s = Number(annual[i].female_ssb_kg ?? annual[i].spawners ?? 0);
      const r = Number(annual[i + 1].recruits ?? 0);
      if (s > 0 && r > 0) laggedPairs.push({ spawners: s, recruits: r });
    }
    const validPairs = laggedPairs.length >= 2
      ? laggedPairs
      : annual
          .map((a) => ({
            spawners: Number(a.female_ssb_kg ?? a.spawners ?? 0),
            recruits: Number(a.recruits ?? 0),
          }))
          .filter((p) => p.spawners > 0 && p.recruits > 0);
    if (validPairs.length < 2) return null;
    const spawners = validPairs.map((a) => a.spawners);
    const recruits = validPairs.map((a) => a.recruits);
    const fits = fitStockRecruitment(spawners, recruits);

    if (!fits.isFitted) return null;
    const sMin = Math.max(0.1, spawners.reduce((a, b) => (a < b ? a : b), Infinity));
    const sMax = spawners.reduce((a, b) => (a > b ? a : b), -Infinity) * 1.4;
    const sCurve = [];
    const rkCurve = [];
    const bhCurve = [];
    for (let i = 0; i <= 60; i++) {
      const s = sMin + (i / 60) * (sMax - sMin);
      sCurve.push(s);
      rkCurve.push(fits.ricker.predict(s));
      bhCurve.push(fits.bevertonHolt.predict(s));
    }
    return { fits, spawners, recruits, sCurve, rkCurve, bhCurve };
  }, [annual]);

  const lightPlotLayout = (extra = {}) => ({
    paper_bgcolor: '#ffffff',
    plot_bgcolor: '#ffffff',
    font: { color: '#0f172a', size: 11, family: 'system-ui, sans-serif' },
    margin: { l: 50, r: 20, t: 40, b: 40 },
    ...extra,
  });

  const clickRegionalMap = (event) => {
    const point = event.points?.[0];
    const lon = Number.isFinite(point?.lon) ? point.lon : point?.x;
    const lat = Number.isFinite(point?.lat) ? point.lat : point?.y;
    if (Number.isFinite(lon) && Number.isFinite(lat)) {
      const depth = scotianShelfDepth(lon, lat);
      setAOI({ longitude: lon, latitude: lat, depth });
    }
  };

  const handleSpatialBoxSelect = (event) => {
    if (!event || !event.range) return;
    const { x, y } = event.range;
    if (x && y && x.length === 2 && y.length === 2) {
      const xmin = Math.max(0, Math.min(gsz, Math.round(Math.min(x[0], x[1]))));
      const xmax = Math.max(0, Math.min(gsz, Math.round(Math.max(x[0], x[1]))));
      const ymin = Math.max(0, Math.min(gsz, Math.round(Math.min(y[0], y[1]))));
      const ymax = Math.max(0, Math.min(gsz, Math.round(Math.max(y[0], y[1]))));
      if (xmax - xmin >= 10 && ymax - ymin >= 10) {
        setExclusionBox({ xmin, xmax, ymin, ymax, active: true });
      }
    }
  };

  const currentT = bottomTemperature(aoi.depth || 135, aoi.latitude, params.environment?.temp_offset || 0);
  const currentHSI = habitatSuitability(currentT, aoi.depth || 135, params.environment);

  const meanDepthVal = gridDepths.length ? (gridDepths.reduce((a, b) => a + b, 0) / gridDepths.length).toFixed(1) : '135.0';
  const maxDepthVal = gridDepths.length ? gridDepths.reduce((a, b) => (a > b ? a : b), -Infinity) : 0;
  const minDepthVal = gridDepths.length ? gridDepths.reduce((a, b) => (a < b ? a : b), Infinity) : 0;
  const spanDepthVal = gridDepths.length ? (maxDepthVal - minDepthVal).toFixed(1) : '0.0';
  const meanTempVal = gridTemps.length ? (gridTemps.reduce((a, b) => a + b, 0) / gridTemps.length).toFixed(2) : '3.40';
  const maxTempVal = gridTemps.length ? gridTemps.reduce((a, b) => (a > b ? a : b), -Infinity) : 0;
  const minTempVal = gridTemps.length ? gridTemps.reduce((a, b) => (a < b ? a : b), Infinity) : 0;
  const spanTempVal = gridTemps.length ? (maxTempVal - minTempVal).toFixed(2) : '0.00';
  const meanHsiVal = gridHsis.length ? (gridHsis.reduce((a, b) => a + b, 0) / gridHsis.length).toFixed(3) : '0.750';
  const minHsiVal = gridHsis.length ? gridHsis.reduce((a, b) => (a < b ? a : b), Infinity).toFixed(3) : '0.000';
  const maxHsiVal = gridHsis.length ? gridHsis.reduce((a, b) => (a > b ? a : b), -Infinity).toFixed(3) : '1.000';

  return (
    <div>
      {/* Top Header */}
      <header className="tethysbio-header">
        <h1 title="Spatially explicit Individual-Based Model (IBM) for snow crab (Chionoecetes opilio) coupling Eulerian shelf habitat with 20-stage Lagrangian life history.">
          TethysBio Interactive Dashboard
        </h1>
        <div
          className="status"
          title="Live simulation telemetry: elapsed simulation days and calendar date (Year-Month-Day starting at 0-01-01), step count, living benthic agents (Instars 1–16), cumulative commercial catch (individuals), and legal-sized mature male stock (CW ≥ 95 mm)."
          style={{ cursor: 'help' }}
        >
          {status}
        </div>

        <div className="tethysbio-toolbar-row">
          <nav className="tethysbio-tab-bar">
            <button
              type="button"
              className={`tethysbio-tab-btn ${activeTab === 1 ? 'active' : ''}`}
              onClick={() => setActiveTab(1)}
              title="Tab 1: Select the Scotian Shelf Area of Interest (AOI) on ETOPO 2022 bathymetry and inspect the local seasonal bottom-water temperature cycle."
            >
              1. Controls & AOI Setup
            </button>
            <button
              type="button"
              className={`tethysbio-tab-btn ${activeTab === 2 ? 'active' : ''}`}
              onClick={() => setActiveTab(2)}
              title="Tab 2: View the 2D spatial habitat lattice and individual crab distribution, draw no-take MPA exclusion zones, track log10 population trajectories, and adjust environmental and fishery parameters."
            >
              2. Simulation & Habitat
            </button>
            <button
              type="button"
              className={`tethysbio-tab-btn ${activeTab === 3 ? 'active' : ''}`}
              onClick={() => setActiveTab(3)}
              title="Tab 3: Inspect the 20-stage ontogenetic distribution, sex-specific terminal-molt maturity ogives and trap selectivity, and population-weighted carapace width kernel densities."
            >
              3. Demographics & Growth
            </button>
            <button
              type="button"
              className={`tethysbio-tab-btn ${activeTab === 4 ? 'active' : ''}`}
              onClick={() => setActiveTab(4)}
              title="Tab 4: Evaluate annual biomass and harvest summaries, Ricker and Beverton-Holt stock-recruitment fits, Schaefer and Delay-Difference macro-models, and 5-point calibration criteria."
            >
              4. Assessment & Calibration
            </button>
          </nav>

          {/* Top Transport Toolbar */}
          <div className="transport-controls">
            <div className="transport-btn-group">
              <button
                type="button"
                className="btn-start"
                onClick={start}
                title="Start continuous asynchronous simulation stepping in chunks of Step (d) days up to the configured Duration (y) horizon."
              >
                ▶ Start
              </button>
              <button
                type="button"
                className="btn-step"
                onClick={() => step()}
                title="Advance the simulation synchronously by one Step (d) interval (evaluating daily energetics, Arrhenius degree-days, molting, mortality, taxis, and harvest)."
              >
                ▶❚ Step
              </button>
              <button
                type="button"
                className="btn-pause"
                onClick={pause}
                title="Pause continuous simulation stepping while preserving current agent states and history."
              >
                ⏸ Pause
              </button>
              <button
                type="button"
                className="btn-stop"
                onClick={stop}
                title="Stop and re-seed the simulation back to Day 0 (0-01-01) using the current spatial habitat and parameter settings."
              >
                ⏹ Stop / Reset
              </button>
            </div>

            <span style={{ color: '#cbd5e1', margin: '0 4px' }}>|</span>

            <div className="transport-inputs">
              <label
                className="transport-label"
                title="Number of daily time steps (dt = 1 day) executed per UI update tick (1–365 days)."
                style={{ cursor: 'help' }}
              >
                Step (d):
                <input
                  type="number"
                  min="1"
                  max="365"
                  className="transport-input"
                  value={stepDays}
                  onChange={(e) => setStepDays(e.target.value)}
                />
              </label>
              <label
                className="transport-label"
                title="Total simulation horizon in years (365 days/year; 1–50 years). Continuous runs stop automatically upon reaching this horizon."
                style={{ cursor: 'help' }}
              >
                Duration (y):
                <input
                  type="number"
                  min="1"
                  max="50"
                  className="transport-input"
                  value={durationYears}
                  onChange={(e) => setDurationYears(e.target.value)}
                />
              </label>
              <label
                className="transport-label"
                title="Number of simulated days to roll back when clicking Rewind."
                style={{ cursor: 'help' }}
              >
                Rewind (d):
                <input
                  type="number"
                  min="1"
                  max="3650"
                  className="transport-input"
                  value={rewindDays}
                  onChange={(e) => setRewindDays(e.target.value)}
                />
              </label>
              <button
                type="button"
                className="btn-rewind"
                onClick={() => rewind()}
                title="Restore the simulation state and time series to the nearest saved snapshot prior to (current day − Rewind days)."
              >
                ⏪ Rewind
              </button>
            </div>
          </div>
        </div>
      </header>

      {/* Main Container */}
      <main className="tethysbio-layout">
        {/* ================================================================== */}
        {/* TAB 1: Controls & AOI Setup (5:4 Aspect Ratio side-by-side) */}
        {/* ================================================================== */}
        {activeTab === 1 && (
          <div className="tab1-grid" style={{ width: '80%', margin: '0 auto' }}>
            {/* Left: Regional Scotian Shelf Map */}
            <div className="card-panel">
              <h2
                title="Geographic Map & Axes Guide — X-Axis: Longitude (°W, linear scale [-66.5, -56.5]); Y-Axis: Latitude (°N, linear scale [42.0, 48.5], 1.38 cosine aspect projection at 45°N); Colorbar: ETOPO 2022 seabed depth (m, positive downward) with 100 m and 200 m shelf isobaths. Click any marine cell to anchor the local simulation domain."
                style={{ cursor: 'help' }}
              >
                Scotian Shelf Regional Bathymetry (Click Map to Select AOI) ⓘ
              </h2>
              <div style={{ width: '100%', aspectRatio: '5 / 4', position: 'relative' }}>
                <Plot
                  data={[
                    {
                      type: 'heatmap',
                      x: SCOTIAN_SHELF_GEO.lons,
                      y: SCOTIAN_SHELF_GEO.lats,
                      z: ETOPO_DEPTH_MATRIX,
                      zsmooth: 'best',
                      colorscale: [
                        [0.0, '#bae6fd'],
                        [0.15, '#38bdf8'],
                        [0.35, '#0284c7'],
                        [0.6, '#1e3a8a'],
                        [1.0, '#08142c'],
                      ],
                      colorbar: { title: 'Depth (m)', thickness: 12, len: 0.9 },
                      hovertemplate: 'Lon %{x:.2f}°W<br>Lat %{y:.2f}°N<br>Depth %{z:.0f} m<extra></extra>',
                      showscale: true,
                    },
                    ...(SCOTIAN_SHELF_GEO.isobaths || []).map((iso) => ({
                      type: 'scatter',
                      mode: 'lines',
                      x: iso.lon,
                      y: iso.lat,
                      line: {
                        color: iso.level === 200 ? 'rgba(255, 255, 255, 0.65)' : 'rgba(255, 255, 255, 0.4)',
                        width: iso.level === 200 ? 1.0 : 0.6,
                      },
                      hoverinfo: 'skip',
                      showlegend: false,
                    })),
                    ...(SCOTIAN_SHELF_GEO.coastline || []).map((poly) => ({
                      type: 'scatter',
                      mode: 'lines',
                      x: poly.lon,
                      y: poly.lat,
                      fill: 'toself',
                      fillcolor: 'rgba(226, 232, 240, 0.95)',
                      line: { color: '#64748b', width: 1.0 },
                      hoverinfo: 'skip',
                      showlegend: false,
                    })),
                    {
                      type: 'scatter',
                      x: [aoi.longitude],
                      y: [aoi.latitude],
                      mode: 'markers',
                      marker: {
                        size: 14,
                        color: '#dc2626',
                        symbol: 'circle',
                        line: { color: '#ffffff', width: 2.5 },
                      },
                      name: 'AOI Center',
                      showlegend: false,
                    },
                  ]}
                  layout={lightPlotLayout({
                    autosize: true,
                    xaxis: {
                      title: 'Longitude (°W)',
                      range: [-66.5, -56.5],
                      showgrid: true,
                      gridcolor: '#e2e8f0',
                    },
                    yaxis: {
                      title: 'Latitude (°N)',
                      range: [42.0, 48.5],
                      showgrid: true,
                      gridcolor: '#e2e8f0',
                      scaleanchor: 'x',
                      scaleratio: 1.38,
                    },
                    margin: { l: 45, r: 15, t: 15, b: 35 },
                  })}
                  onClick={clickRegionalMap}
                  useResizeHandler
                  style={{ width: '100%', height: '100%' }}
                />
              </div>

              {/* Text placed below map */}
              <div style={{ marginTop: 8, padding: '8px 10px', background: '#f8fafc', borderRadius: 6, border: '1px solid #e2e8f0' }}>
                <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', flexWrap: 'wrap', gap: 6, marginBottom: 6 }}>
                  <div
                    style={{ fontSize: 13, fontWeight: 700, color: '#1e3a8a', cursor: 'help' }}
                    title="Center coordinates of the selected Scotian Shelf simulation domain."
                  >
                    Selected: {aoi.latitude.toFixed(2)}°N, {Math.abs(aoi.longitude).toFixed(2)}°W
                  </div>
                  <div
                    style={{ fontSize: 12, color: '#475569', cursor: 'help' }}
                    title="AOI environmental summary — Depth: local ETOPO 2022 seabed depth (m); Temp: annual-mean bottom temperature (°C) from Cold Intermediate Layer stratification; HSI: composite Habitat Suitability Index S_T(T) × S_z(z) in [0, 1]."
                  >
                    Depth: <strong>{aoi.depth || 135} m</strong> | Temp: <strong>{currentT.toFixed(2)} °C</strong> | HSI: <strong>{currentHSI.toFixed(3)}</strong>
                  </div>
                </div>

                <div style={{ display: 'flex', gap: 12, alignItems: 'center', flexWrap: 'wrap', marginBottom: 8 }}>
                  <label
                    style={{ display: 'flex', alignItems: 'center', gap: 6, fontSize: 12, color: '#334155', cursor: 'help' }}
                    title="Geographic longitude (°W, negative west of Greenwich) of the AOI center within [-66.5, -56.5]."
                  >
                    Longitude (°W):
                    <input
                      type="number"
                      step="0.1"
                      className="ctrl-input"
                      style={{ width: 80 }}
                      value={aoi.longitude}
                      onChange={(e) => setAOI({ longitude: parseFloat(e.target.value) || -59.0 })}
                    />
                  </label>
                  <label
                    style={{ display: 'flex', alignItems: 'center', gap: 6, fontSize: 12, color: '#334155', cursor: 'help' }}
                    title="Geographic latitude (°N) of the AOI center within [42.0, 48.5]; higher latitudes cool the annual-mean bottom temperature (-0.3 °C per degree N)."
                  >
                    Latitude (°N):
                    <input
                      type="number"
                      step="0.1"
                      className="ctrl-input"
                      style={{ width: 80 }}
                      value={aoi.latitude}
                      onChange={(e) => setAOI({ latitude: parseFloat(e.target.value) || 45.0 })}
                    />
                  </label>
                </div>

                <div style={{ display: 'flex', alignItems: 'center', gap: 8, flexWrap: 'wrap' }}>
                  <span style={{ fontSize: 11, fontWeight: 600, color: '#64748b' }}>Presets:</span>
                  <button
                    type="button"
                    className="preset-btn"
                    title="Laurentian Channel margin (CFA 20/23): deep, stable Cold Intermediate Layer habitat (~180 m, ~2.8 °C)."
                    onClick={() => setAOI({ longitude: -59.0, latitude: 45.0 })}
                  >
                    Laurentian (-59°W, 45°N)
                  </button>
                  <button
                    type="button"
                    className="preset-btn"
                    title="Sable Bank / Middle Bank (CFA 24): intermediate-depth shelf trough (~120 m) with stronger seasonal thermal amplitude."
                    onClick={() => setAOI({ longitude: -60.0, latitude: 43.8 })}
                  >
                    Sable Bank (-60°W, 43.8°N)
                  </button>
                  <button
                    type="button"
                    className="preset-btn"
                    title="Banquereau Bank / Eastern Scotian Shelf (CFA 23): core commercial snow crab fishing grounds (~145 m)."
                    onClick={() => setAOI({ longitude: -58.5, latitude: 44.5 })}
                  >
                    Banquereau (-58.5°W, 44.5°N)
                  </button>
                  <button
                    type="button"
                    className="preset-btn"
                    title="Emerald Basin / Western Scotian Shelf (CFA 4X): warmer slope-water-influenced deep basin (~190 m, southern thermal range boundary)."
                    onClick={() => setAOI({ longitude: -62.8, latitude: 43.8 })}
                  >
                    Emerald (-62.8°W, 43.8°N)
                  </button>
                </div>
              </div>
            </div>

            {/* Right: Seasonal Bottom Temperature Climatology (5:4 Aspect Ratio) */}
            <div className="card-panel">
              <h2
                title="Climatology & Axes Guide — X-Axis: Day of Year (linear calendar scale 1–365, Jan–Dec); Y-Axis: Bottom Temperature (°C, linear scale [-1, 7] °C). Models the annual benthic thermal cycle T(d) = T_mean(z, lat) + A(z)·sin(2π(d − 80)/365) with depth-attenuated seasonal amplitude A(z) and teal 0–4 °C stenothermal preference band."
                style={{ cursor: 'help' }}
              >
                Seasonal Bottom Temperature Climatology ⓘ
              </h2>
              <div style={{ width: '100%', aspectRatio: '5 / 4', position: 'relative' }}>
                <Plot
                  data={[
                    // Thermal envelope band (0 to 4 °C)
                    {
                      x: [1, 365, 365, 1],
                      y: [0, 0, 4, 4],
                      fill: 'toself',
                      fillcolor: 'rgba(13, 148, 136, 0.15)',
                      line: { width: 0 },
                      hoverinfo: 'skip',
                      name: 'Preferred Habitat Envelope (0–4°C)',
                      type: 'scatter',
                    },
                    // Mean dashed line
                    {
                      x: [1, 365],
                      y: [tempCycle.meanT, tempCycle.meanT],
                      mode: 'lines',
                      line: { color: '#64748b', dash: 'dash', width: 1.5 },
                      name: `Mean: ${tempCycle.meanT.toFixed(1)}°C`,
                      type: 'scatter',
                    },
                    // Seasonal Cycle crimson line
                    {
                      x: tempCycle.days,
                      y: tempCycle.temps,
                      mode: 'lines',
                      line: { color: '#dc2626', width: 2.8 },
                      name: 'Seasonal Cycle',
                      type: 'scatter',
                    },
                  ]}
                  layout={lightPlotLayout({
                    autosize: true,
                    title: {
                      text: `Seasonal Bottom Temperature Climatology<br>(${aoi.latitude.toFixed(2)}°N, ${Math.abs(aoi.longitude).toFixed(2)}°W | Depth: ${tempCycle.depth.toFixed(0)} m)`,
                      font: { size: 13, color: '#0f172a' },
                    },
                    xaxis: {
                      title: 'Day of Year',
                      tickmode: 'array',
                      tickvals: [1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335],
                      ticktext: ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'],
                      range: [1, 365],
                      showgrid: true,
                      gridcolor: '#e2e8f0',
                    },
                    yaxis: {
                      title: 'Bottom Temp (°C)',
                      range: [-1, 7],
                      showgrid: true,
                      gridcolor: '#e2e8f0',
                    },
                    legend: {
                      x: 0.98,
                      y: 0.98,
                      xanchor: 'right',
                      yanchor: 'top',
                      bgcolor: 'rgba(255,255,255,0.85)',
                      bordercolor: '#cbd5e1',
                      borderwidth: 1,
                    },
                    margin: { l: 45, r: 15, t: 45, b: 35 },
                  })}
                  useResizeHandler
                  style={{ width: '100%', height: '100%' }}
                />
              </div>
            </div>
          </div>
        )}

        {/* ================================================================== */}
        {/* TAB 2: Simulation & Habitat */}
        {/* ================================================================== */}
        {activeTab === 2 && (
          <>
          <div className="tab2-grid">
            {/* Left Column: Spatial Plot + Below 2-Column Controls */}
            <div style={{ display: 'flex', flexDirection: 'column', gap: 14 }}>
              {/* Spatial Plot Card */}
              <div className="card-panel">
                <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', marginBottom: 6 }}>
                  <span
                    style={{ fontWeight: 700, fontSize: 13, color: '#1e293b', cursor: 'help' }}
                    title="Spatial Lattice & Axes Guide — X/Y Axes: 2D grid coordinates [0, G] in cells (1:1 isometric scale, physical width = Grid Unit m/cell). Overlays 7 Lagrangian organism classes onto the selected Eulerian habitat layer (Depth, Bottom Temperature, or HSI). Assumptions: reflective domain boundaries; 9-point Moore softmax habitat taxis with C⁰-bilinear B×B crowding escape and 8-direction probes from inhospitable cells."
                  >
                    Spatial Habitat & Organism Distribution ⓘ
                  </span>
                  <span
                    style={{ fontSize: 11, color: '#64748b', fontStyle: 'italic', cursor: 'help' }}
                    title="Click and drag a rectangle on the spatial grid to define a dynamic no-take Marine Protected Area (MPA) where commercial harvest is excluded."
                  >
                    Drag mouse to set Exclusion Area
                  </span>
                </div>
                <div
                  style={{ fontSize: 11, color: '#475569', marginBottom: 6, cursor: 'help' }}
                  title="Current simulation timestamp (days and fractional years) relative to the configured run horizon."
                >
                  Day {day} (Yr {(day / 365).toFixed(1)}) / {horizonDays} [{running ? 'RUNNING' : 'STOPPED'}]
                </div>

                <div style={{ width: '100%', aspectRatio: '1 / 1', position: 'relative' }}>
                  <Plot
                    data={[
                      ...(spatialMatrix
                        ? [
                            {
                              z: spatialMatrix.mat,
                              x: spatialMatrix.x,
                              y: spatialMatrix.y,
                              type: 'heatmap',
                              zsmooth: 'best',
                              zauto: false,
                              zmin: spatialColorBounds.zmin,
                              zmax: spatialColorBounds.zmax,
                              colorscale: [
                                [0.0, '#15385E'],
                                [0.25, '#00A6CA'],
                                [0.5, '#C1EEF1'],
                                [0.75, '#FFE14F'],
                                [1.0, '#FE7958'],
                              ],
                              reversescale: backgroundLayer !== 'temperature',
                              showscale: true,
                              colorbar: {
                                title:
                                  backgroundLayer === 'temperature'
                                    ? 'Temp (°C)'
                                    : backgroundLayer === 'depth'
                                    ? 'Depth (m)'
                                    : 'HSI',
                                thickness: 12,
                                len: 0.85,
                              },
                              opacity: 0.85,
                              hoverinfo: 'none',
                            },
                          ]
                        : []),
                      {
                        x: larvaeAgents.map((a) => a.x),
                        y: larvaeAgents.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Larvae / Undifferentiated',
                        marker: { color: '#E69F00', size: 2.5, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: immFemales.map((a) => a.x),
                        y: immFemales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Immature Female',
                        marker: { color: '#CC79A7', size: 2.7, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: immMales.map((a) => a.x),
                        y: immMales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Immature Male',
                        marker: { color: '#56B4E9', size: 2.7, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: matFemales.map((a) => a.x),
                        y: matFemales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Mature Female',
                        marker: { color: '#785EF0', size: 3.3, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: oviFemales.map((a) => a.x),
                        y: oviFemales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Ovigerous Female',
                        marker: { color: '#D55E00', size: 3.3, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: sublegalMatMales.map((a) => a.x),
                        y: sublegalMatMales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Sublegal Mature Male',
                        marker: { color: '#0072B2', size: 3.3, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                      {
                        x: legalMatMales.map((a) => a.x),
                        y: legalMatMales.map((a) => a.y),
                        type: 'scatter',
                        mode: 'markers',
                        name: 'Legal Mature Male (≥95mm)',
                        marker: { color: '#003B73', size: 4.0, opacity: 0.72, line: { color: '#0f172a', width: 0.4 } },
                      },
                    ]}
                    layout={lightPlotLayout({
                      autosize: true,
                      dragmode: 'select',
                      xaxis: {
                        title: 'Grid X (cells)',
                        range: [0, gsz],
                        scaleanchor: 'y',
                        scaleratio: 1,
                        constrain: 'domain',
                        showgrid: true,
                        gridcolor: '#e2e8f0',
                      },
                      yaxis: {
                        title: 'Grid Y (cells)',
                        range: [0, gsz],
                        constrain: 'domain',
                        showgrid: true,
                        gridcolor: '#e2e8f0',
                      },
                      shapes: mpa && mpa.active
                        ? [
                            {
                              type: 'rect',
                              x0: mpa.xmin,
                              x1: mpa.xmax,
                              y0: mpa.ymin,
                              y1: mpa.ymax,
                              line: { color: '#f59e0b', width: 2, dash: 'dash' },
                              fillcolor: 'rgba(245, 158, 11, 0.25)',
                            },
                          ]
                        : [],
                      showlegend: false,
                      margin: { l: 45, r: 15, t: 15, b: 35 },
                    })}
                    onSelected={handleSpatialBoxSelect}
                    useResizeHandler
                    style={{ width: '100%', height: '100%' }}
                  />
                </div>

                {/* External Organism Class Legend */}
                <div style={{ display: 'flex', flexWrap: 'wrap', gap: '6px 12px', marginTop: 8, padding: '6px 8px', background: '#f8fafc', borderRadius: 4, border: '1px solid #e2e8f0', fontSize: 10.5, color: '#334155' }}>
                  {[
                    { label: 'Larvae / Undiff.', color: '#E69F00', tip: 'Early pelagic/post-larval undifferentiated cohorts (Stages 1–4).' },
                    { label: 'Immature Female', color: '#CC79A7', tip: 'Pre-terminal-molt benthic juvenile and adolescent females (Stages 4–15, not yet mature).' },
                    { label: 'Immature Male', color: '#56B4E9', tip: 'Pre-terminal-molt benthic juvenile and adolescent males (Stages 4–18, not yet mature).' },
                    { label: 'Mature Female', color: '#785EF0', tip: 'Terminally molted adult females (non-ovigerous; governed by log-logistic maturity ogive L50 = 51.6 mm).' },
                    { label: 'Ovigerous Female', color: '#D55E00', tip: 'Berried mature females brooding an extruded egg clutch (moncton allometric fecundity with shell-age senescence).' },
                    { label: 'Sublegal Mature Male', color: '#0072B2', tip: 'Terminally molted adult males with carapace width CW < 95 mm (protected from commercial retention).' },
                    { label: 'Legal Mature Male (≥95mm)', color: '#003B73', tip: 'Commercial-sized mature males (CW ≥ 95 mm and ≥ 68 mm adult threshold) subject to seasonal trap harvest outside MPAs.' },
                  ].map((item) => (
                    <span
                      key={item.label}
                      title={item.tip}
                      style={{ display: 'inline-flex', alignItems: 'center', gap: 5, cursor: 'help' }}
                    >
                      <span style={{ width: 8, height: 8, borderRadius: '50%', background: item.color, opacity: 0.78, border: '1px solid #0f172a', display: 'inline-block' }} />
                      {item.label}
                    </span>
                  ))}
                </div>

                {/* Background Layer & Exclusion Zone Controls (Side-by-Side) */}
                <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', gap: 8, flexWrap: 'wrap', marginTop: 8, padding: '4px 8px', background: '#f8fafc', borderRadius: 4, border: '1px solid #e2e8f0' }}>
                  <div
                    style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}
                    title="Select the 2D Eulerian environmental field rendered behind the organism particles: Seabed Depth (m), Bottom Temperature (°C), or composite Habitat Suitability Index (HSI ∈ [0, 1])."
                  >
                    <span style={{ fontSize: 11, fontWeight: 600, color: '#334155' }}>Background Layer:</span>
                    <select
                      value={backgroundLayer}
                      onChange={(e) => setBackgroundLayer(e.target.value)}
                      style={{ padding: '2px 6px', border: '1px solid #cbd5e1', borderRadius: 4, fontSize: 11, background: '#ffffff', color: '#0f172a' }}
                    >
                      <option value="depth">Seabed Depth (m)</option>
                      <option value="temperature">Bottom Temperature</option>
                      <option value="habitat_quality">Habitat Quality (HSI)</option>
                    </select>
                  </div>
                  <div style={{ display: 'flex', alignItems: 'center', gap: 8 }}>
                    <div
                      style={{ fontSize: 11, cursor: 'help' }}
                      title="Active rectangular Marine Protected Area (MPA) grid bounds where commercial fishing mortality is set to zero."
                    >
                      <span style={{ fontWeight: 600, color: '#334155' }}>Exclusion: </span>
                      <span style={{ color: '#64748b', fontFamily: 'monospace' }}>
                        {mpa && mpa.active ? `X [${Math.round(mpa.xmin)}–${Math.round(mpa.xmax)}], Y [${Math.round(mpa.ymin)}–${Math.round(mpa.ymax)}]` : 'None'}
                      </span>
                    </div>
                    <button
                      type="button"
                      onClick={clearExclusionBoxes}
                      title="Remove all active no-take MPA exclusion zones and restore fishing across the full domain."
                      style={{
                        background: '#f1f5f9',
                        border: '1px solid #cbd5e1',
                        borderRadius: 4,
                        padding: '2px 8px',
                        fontSize: 11,
                        fontWeight: 600,
                        cursor: 'pointer',
                        color: '#475569',
                      }}
                    >
                      Clear exclusion zone
                    </button>
                  </div>
                </div>
              </div>
            </div>

            {/* Right Column: Population Abundance + Environmental Distributions */}
            <div style={{ display: 'flex', flexDirection: 'column', gap: 16 }}>
              {/* Abundance Trajectories (aligned height with spatial plot) */}
              <div className="card-panel">
                <h2
                  title="Abundance Trajectories & Axes Guide — X-Axis: Elapsed Simulation Time (days, linear scale); Y-Axis: log10(count) on [0, 5] (base-10 logarithm of live headcount, log10(max(1, N))). Tracks Total Living benthic crabs, Mature Females (spawning stock), Mature Males, and fishable Legal Males (CW ≥ 95 mm)."
                  style={{ cursor: 'help' }}
                >
                  Population Abundance Trajectories ⓘ
                </h2>
                <div style={{ width: '100%', height: 350 }}>
                  <Plot
                    data={[
                      {
                        x: history.map((r) => r.day),
                        y: history.map((r) => Math.log10(Math.max(1, r.total))),
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Total Living',
                        line: { color: '#0284c7', width: 2.2 },
                      },
                      {
                        x: history.map((r) => r.day),
                        y: history.map((r) => Math.log10(Math.max(1, r.mature_females))),
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Mature Females',
                        line: { color: '#785EF0', width: 1.8 },
                      },
                      {
                        x: history.map((r) => r.day),
                        y: history.map((r) => Math.log10(Math.max(1, r.mature_males))),
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Mature Males',
                        line: { color: '#0072B2', width: 1.8 },
                      },
                      {
                        x: history.map((r) => r.day),
                        y: history.map((r) => Math.log10(Math.max(1, r.legal))),
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Legal Males (≥95mm)',
                        line: { color: '#dc2626', width: 2.0, dash: 'dash' },
                      },
                    ]}
                    layout={lightPlotLayout({
                      autosize: true,
                      xaxis: { title: 'Time (days)', showgrid: true, gridcolor: '#e2e8f0' },
                      yaxis: { title: 'log10(count)', showgrid: true, gridcolor: '#e2e8f0', range: [0, 5] },
                      legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                      margin: { l: 45, r: 15, t: 15, b: 35 },
                    })}
                    useResizeHandler
                    style={{ width: '100%', height: '100%' }}
                  />
                </div>
              </div>

              {/* Environmental Distributions Card */}
              <div className="card-panel">
                <h2
                  title="Environmental Distributions & Axes Guide — 24-bin spatial histograms across all sampled grid cells (Y-Axis: cell count; X-Axis: linear physical/index units). Left: Seabed Depth (m, marine habitat ≥ 20 m, peak suitability ≥ Depth Opt); Center: Bottom Temperature (°C, fixed annual climatological bounds; drives Arrhenius metabolism, degree-days, and thermal stress); Right: Habitat Suitability Index HSI = S_T(T) × S_z(z) ∈ [0, 1]."
                  style={{ cursor: 'help' }}
                >
                  Environmental Distributions ⓘ
                </h2>
                <div style={{ display: 'grid', gridTemplateColumns: 'repeat(3, 1fr)', gap: 10, height: 210 }}>
                  {/* Depth */}
                  <div>
                    <Plot
                      data={[{
                        x: gridDepths,
                        type: 'histogram',
                        autobinx: false,
                        xbins: {
                          start: minDepthVal,
                          end: maxDepthVal > minDepthVal ? maxDepthVal : minDepthVal + 1.0,
                          size: Math.max(0.1, (maxDepthVal - minDepthVal) / 24.0),
                        },
                        marker: { color: 'rgba(30, 58, 138, 0.45)', line: { color: '#1e3a8a', width: 1 } },
                      }]}
                      layout={lightPlotLayout({
                        autosize: true,
                        title: { text: `Seabed Depth<br>(μ = ${meanDepthVal} m, Δ = ${spanDepthVal} m)`, font: { size: 11, color: '#1e293b' } },
                        xaxis: { title: 'Depth (m)', showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Cells', showgrid: true, gridcolor: '#f1f5f9' },
                        margin: { l: 35, r: 10, t: 35, b: 30 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  </div>
                  {/* Temp */}
                  <div>
                    <Plot
                      data={[{
                        x: gridTemps,
                        type: 'histogram',
                        autobinx: false,
                        xbins: {
                          start: tempClimatologyBounds.zmin,
                          end: tempClimatologyBounds.zmax,
                          size: Math.max(0.01, (tempClimatologyBounds.zmax - tempClimatologyBounds.zmin) / 24.0),
                        },
                        marker: { color: 'rgba(185, 28, 28, 0.45)', line: { color: '#b91c1c', width: 1 } },
                      }]}
                      layout={lightPlotLayout({
                        autosize: true,
                        title: { text: `Bottom Temperature<br>(μ = ${meanTempVal} °C, Δ = ${spanTempVal} °C)`, font: { size: 11, color: '#1e293b' } },
                        xaxis: {
                          title: 'Temp (°C)',
                          range: [tempClimatologyBounds.zmin, tempClimatologyBounds.zmax],
                          showgrid: true,
                          gridcolor: '#f1f5f9',
                        },
                        yaxis: { title: 'Cells', showgrid: true, gridcolor: '#f1f5f9' },
                        margin: { l: 35, r: 10, t: 35, b: 30 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  </div>
                  {/* HSI */}
                  <div>
                    <Plot
                      data={[{
                        x: gridHsis,
                        type: 'histogram',
                        autobinx: false,
                        xbins: { start: 0.0, end: 1.0, size: 1.0 / 24.0 },
                        marker: { color: 'rgba(15, 118, 110, 0.45)', line: { color: '#0f766e', width: 1 } },
                      }]}
                      layout={lightPlotLayout({
                        autosize: true,
                        title: { text: `Habitat Suitability (HSI)<br>(μ = ${meanHsiVal}, [${minHsiVal}, ${maxHsiVal}])`, font: { size: 11, color: '#1e293b' } },
                        xaxis: { title: 'HSI [0, 1]', range: [0, 1], showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Cells', showgrid: true, gridcolor: '#f1f5f9' },
                        margin: { l: 35, r: 10, t: 35, b: 30 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  </div>
                </div>
              </div>
            </div>
          </div>

          {/* Full-Width Grouped Controls Panel */}
          <div style={{ background: '#f8fafc', border: '1px solid #e2e8f0', borderRadius: 8, padding: 14, marginTop: 14 }}>
            <div style={{ display: 'grid', gridTemplateColumns: 'repeat(4, minmax(0, 1fr))', gap: 12 }}>
              {/* Group 1: Grid & Spatial Habitat */}
              <div className="controls-col-card">
                <div className="controls-col-title">Grid & Spatial Habitat</div>
                <div className="ctrl-row" title="Number of grid cells along each axis of the spatial simulation domain." style={{ cursor: 'help' }}>
                  <span>Grid Resolution (cells):</span>
                  <input
                    type="number"
                    className="ctrl-input"
                    value={params.ibm?.grid_size || 1000}
                    onChange={(e) => updateParam('ibm.grid_size', parseInt(e.target.value) || 1000)}
                  />
                </div>
                <div className="ctrl-row" title="Physical width of each grid cell in meters; scales movement step size and domain area." style={{ cursor: 'help' }}>
                  <span>Grid Unit / Cell Size (m):</span>
                  <input
                    type="number"
                    step="0.5"
                    className="ctrl-input"
                    value={params.ibm?.unit_meters || 1.0}
                    onChange={(e) => updateParam('ibm.unit_meters', parseFloat(e.target.value) || 1.0)}
                  />
                </div>
                <div className="ctrl-row" title="Optimal seabed depth (m) for benthic snow crab habitat suitability (HSI = 1 peak; open-ended deeper)." style={{ cursor: 'help' }}>
                  <span>Depth Opt (m):</span>
                  <input
                    type="number"
                    step="10"
                    min="25"
                    className="ctrl-input"
                    value={params.environment?.depth_opt ?? 200.0}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v) && v >= 25) updateParam('environment.depth_opt', v);
                    }}
                  />
                </div>
                <div className="ctrl-row" title="Gaussian width (m) of the shallow depth suitability taper below Depth Opt." style={{ cursor: 'help' }}>
                  <span>Depth Sigma (m):</span>
                  <input
                    type="number"
                    step="10"
                    min="10"
                    className="ctrl-input"
                    value={params.environment?.depth_sigma ?? 100.0}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v) && v >= 10) updateParam('environment.depth_sigma', v);
                    }}
                  />
                </div>
                <div className="ctrl-row" title="Maximum annual movement budget (m/yr) converted into daily habitat taxis step distance." style={{ cursor: 'help' }}>
                  <span>Max Movement (m/yr):</span>
                  <input
                    type="number"
                    step="500"
                    min="0"
                    className="ctrl-input"
                    value={params.ibm?.max_move_m_per_year ?? 7300}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v) && v >= 0) updateParam('ibm.max_move_m_per_year', v);
                    }}
                  />
                </div>
              </div>

              {/* Group 2: Thermal & Food Environment */}
              <div className="controls-col-card">
                <div className="controls-col-title">Thermal & Food Environment</div>
                <div className="ctrl-row" title="Constant temperature shift (°C) added to the seasonal bottom temperature climatology." style={{ cursor: 'help' }}>
                  <span>Base Bottom Temp Offset (°C):</span>
                  <input
                    type="number"
                    step="0.1"
                    className="ctrl-input"
                    value={params.environment?.temp_offset || 0.0}
                    onChange={(e) => updateParam('environment.temp_offset', parseFloat(e.target.value) || 0.0)}
                  />
                </div>
                <div className="ctrl-row" title="Scaling factor applied to the seasonal bottom temperature amplitude." style={{ cursor: 'help' }}>
                  <span>Seasonal Temp Multiplier:</span>
                  <input
                    type="number"
                    step="0.05"
                    className="ctrl-input"
                    value={params.environment?.temp_multiplier || 1.0}
                    onChange={(e) => updateParam('environment.temp_multiplier', parseFloat(e.target.value) || 1.0)}
                  />
                </div>
                <div className="ctrl-row" title="Lower temperature bound (°C) where thermal habitat suitability tapers to zero." style={{ cursor: 'help' }}>
                  <span>Temp Pref Min (°C):</span>
                  <input
                    type="number"
                    step="0.5"
                    className="ctrl-input"
                    value={params.environment?.temp_pref_min ?? -1.5}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v)) updateParam('environment.temp_pref_min', v);
                    }}
                  />
                </div>
                <div className="ctrl-row" title="Optimal bottom temperature (°C) for peak thermal habitat suitability." style={{ cursor: 'help' }}>
                  <span>Temp Pref Opt (°C):</span>
                  <input
                    type="number"
                    step="0.5"
                    className="ctrl-input"
                    value={params.environment?.temp_pref_opt ?? 5.0}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v)) updateParam('environment.temp_pref_opt', v);
                    }}
                  />
                </div>
                <div className="ctrl-row" title="Upper exclusion temperature (°C) above which thermal habitat suitability is zero." style={{ cursor: 'help' }}>
                  <span>Temp Pref Max (°C):</span>
                  <input
                    type="number"
                    step="0.5"
                    className="ctrl-input"
                    value={params.environment?.temp_pref_max ?? 10.0}
                    onChange={(e) => {
                      const v = parseFloat(e.target.value);
                      if (Number.isFinite(v)) updateParam('environment.temp_pref_max', v);
                    }}
                  />
                </div>
              </div>

              {/* Group 3: Habitat & Carrying Capacity */}
              <div className="controls-col-card">
                <div className="controls-col-title">Habitat & Carrying Capacity</div>
                <div className="ctrl-row" title="Additive offset applied to computed cell Habitat Suitability Index (HSI)." style={{ cursor: 'help' }}>
                  <span>Habitat Suitability Offset:</span>
                  <input
                    type="number"
                    step="0.05"
                    className="ctrl-input"
                    value={params.environment?.habitat_offset || 0.0}
                    onChange={(e) => updateParam('environment.habitat_offset', parseFloat(e.target.value) || 0.0)}
                  />
                </div>
                <div className="ctrl-row" title="Multiplicative scaling factor applied to cell Habitat Suitability Index (HSI)." style={{ cursor: 'help' }}>
                  <span>Habitat Multiplier:</span>
                  <input
                    type="number"
                    step="0.05"
                    className="ctrl-input"
                    value={params.environment?.habitat_multiplier || 1.0}
                    onChange={(e) => updateParam('environment.habitat_multiplier', parseFloat(e.target.value) || 1.0)}
                  />
                </div>
                <div className="ctrl-row" title="Scaling multiplier for benthic food availability driving bioenergetic intake and taxis." style={{ cursor: 'help' }}>
                  <span>Food Availability Multiplier:</span>
                  <input
                    type="number"
                    step="0.05"
                    className="ctrl-input"
                    value={params.environment?.food_availability || 1.0}
                    onChange={(e) => updateParam('environment.food_availability', parseFloat(e.target.value) || 1.0)}
                  />
                </div>
                <div
                  className="ctrl-row"
                  title="Reference benthic carrying capacity (Total No./km²) for the empirically measured size fraction (instars 8+, stage ≥ 11, and mature crabs); regulates density-dependent baseline mortality when abundance exceeds K."
                  style={{ cursor: 'help' }}
                >
                  <span>Carrying Capacity (Total No./km²):</span>
                  <input
                    type="number"
                    step="500"
                    className="ctrl-input"
                    value={params.environment?.benthic_carrying_capacity_density || 6000}
                    onChange={(e) => updateParam('environment.benthic_carrying_capacity_density', parseFloat(e.target.value) || 6000)}
                  />
                </div>
                <div
                  className="ctrl-row"
                  title="Local crowding box width B in grid cells (0 = auto 1/5 of grid resolution). Triggers elevated crowding mortality and dispersal when local density exceeds carrying capacity."
                  style={{ cursor: 'help' }}
                >
                  <span>Crowding Box B (cells, 0=G/5):</span>
                  <input
                    type="number"
                    step="10"
                    min="0"
                    className="ctrl-input"
                    value={params.environment?.local_crowding_box_size ?? 0}
                    onChange={(e) => {
                      const v = parseInt(e.target.value, 10);
                      if (Number.isFinite(v) && v >= 0) updateParam('environment.local_crowding_box_size', v);
                    }}
                  />
                </div>
              </div>

              {/* Group 4: Fishery & Biological Processes */}
              <div style={{ display: 'flex', flexDirection: 'column', gap: 10 }}>
                <div className="controls-col-card">
                  <div className="controls-col-title">Commercial Fishery</div>
                  <div className="ctrl-row" title="Day of year (1–365) when the commercial snow crab fishing season opens." style={{ cursor: 'help' }}>
                    <span>Fishing Start (Day):</span>
                    <input
                      type="number"
                      className="ctrl-input"
                      value={params.fishery?.fishing_season_start || 90}
                      onChange={(e) => updateParam('fishery.fishing_season_start', parseInt(e.target.value) || 90)}
                    />
                  </div>
                  <div className="ctrl-row" title="Day of year (1–365) when the commercial snow crab fishing season closes." style={{ cursor: 'help' }}>
                    <span>Fishing End (Day):</span>
                    <input
                      type="number"
                      className="ctrl-input"
                      value={params.fishery?.fishing_season_end || 150}
                      onChange={(e) => updateParam('fishery.fishing_season_end', parseInt(e.target.value) || 150)}
                    />
                  </div>
                  <div className="ctrl-row" title="Target finite annual harvest rate (0–0.99), rescaled internally to a daily fishing hazard over the active fishing season." style={{ cursor: 'help' }}>
                    <span>Annual Harvest Rate:</span>
                    <input
                      type="number"
                      step="0.01"
                      min="0"
                      max="0.99"
                      className="ctrl-input"
                      value={params.fishery?.fishing_harvest_rate_annual ?? 0.0}
                      onChange={(e) => {
                        const v = parseFloat(e.target.value);
                        if (Number.isFinite(v) && v >= 0 && v < 1) {
                          updateParam('fishery.fishing_harvest_rate_annual', v);
                        }
                      }}
                    />
                  </div>
                  <div className="ctrl-row" title="Minimum carapace width (mm) at 50% gear selectivity for commercial male harvest." style={{ cursor: 'help' }}>
                    <span>Legal Male Size (mm):</span>
                    <input
                      type="number"
                      step="1.0"
                      className="ctrl-input"
                      value={params.fishery?.legal_size_male || 95.0}
                      onChange={(e) => updateParam('fishery.legal_size_male', parseFloat(e.target.value) || 95.0)}
                    />
                  </div>
                </div>

                <div className="controls-col-card" style={{ flexGrow: 1 }}>
                  <div className="controls-col-title">Biological Processes</div>
                  <div style={{ display: 'grid', gridTemplateColumns: '1fr 1fr', gap: 8, fontSize: 11 }}>
                    <label title="Enable Kleiber metabolic maintenance, Holling Type II intake, and starvation/molt energetics." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_energetics ?? true}
                        onChange={(e) => updateParam('ibm.toggles.use_energetics', e.target.checked)}
                      />
                      <span>Bioenergetics</span>
                    </label>
                    <label title="Enable elevated mortality and ecdysial inhibition above thermal stress thresholds." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_thermal ?? true}
                        onChange={(e) => updateParam('ibm.toggles.use_thermal', e.target.checked)}
                      />
                      <span>Thermal Stress</span>
                    </label>
                    <label title="Enable size-dependent cannibalism mortality on small benthic juveniles (< 35 mm)." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_cannibalism ?? false}
                        onChange={(e) => updateParam('ibm.toggles.use_cannibalism', e.target.checked)}
                      />
                      <span>Cannibalism</span>
                    </label>
                    <label title="Enable exponential post-terminal-molt mortality after 3 years of shell age." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_senescence ?? true}
                        onChange={(e) => updateParam('ibm.toggles.use_senescence', e.target.checked)}
                      />
                      <span>Senescence</span>
                    </label>
                    <label title="Enable directed softmax habitat taxis (vs. undirected aquatic random walk)." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_movement ?? true}
                        onChange={(e) => updateParam('ibm.toggles.use_movement', e.target.checked)}
                      />
                      <span>Taxis Movement</span>
                    </label>
                    <label title="Enable annual female egg extrusion, fecundity senescence, and larval cohort seeding." style={{ display: 'flex', alignItems: 'center', gap: 6, cursor: 'help' }}>
                      <input
                        type="checkbox"
                        checked={params.ibm?.toggles?.use_reproduction ?? true}
                        onChange={(e) => updateParam('ibm.toggles.use_reproduction', e.target.checked)}
                      />
                      <span>Reproduction</span>
                    </label>
                  </div>
                </div>
              </div>
            </div>
          </div>
          </>
        )}

        {/* ================================================================== */}
        {/* TAB 3: Demographics & Growth (2 Columns) */}
        {/* ================================================================== */}
        {activeTab === 3 && (
          <div className="tab3-grid">
            {/* Column 1 */}
            <div style={{ display: 'flex', flexDirection: 'column', gap: 16 }}>
              <div className="card-panel">
                <h2
                  title="Stage Distribution & Axes Guide — X-Axis: 20 discrete ontogenetic stages (Stage 0 brooded egg, Stages 1–3 pelagic zoea I/II & megalopa, Stages 4–19 benthic instars j1–j16); Y-Axis: living organism count (linear scale). Assumptions: females reach terminal maturity by Stage 16 (L∞ = 95 mm); males continue molting up to Stage 19 (L∞ = 160 mm)."
                  style={{ cursor: 'help' }}
                >
                  Stage / Size Class Distribution ⓘ
                </h2>
                <div style={{ width: '100%', height: 320 }}>
                  <Plot
                    data={(() => {
                      const alive = agents.filter((a) => a.alive);
                      const labels = STAGE_LABELS;
                      const maleCounts = new Array(labels.length).fill(0);
                      const femaleCounts = new Array(labels.length).fill(0);
                      for (const a of alive) {
                        const st = Math.min(labels.length - 1, Math.max(0, Math.round(a.stage || 4)));
                        if (a.sex === 'female') {
                          femaleCounts[st] += 1;
                        } else {
                          maleCounts[st] += 1;
                        }
                      }
                      const xpos = labels.map((_, i) => i);
                      const offset = 0.2;
                      const xm = xpos.map((i) => i - offset);
                      const xf = xpos.map((i) => i + offset);
                      const maleStemX = [];
                      const maleStemY = [];
                      const femaleStemX = [];
                      const femaleStemY = [];
                      for (let i = 0; i < labels.length; i++) {
                        maleStemX.push(xm[i], xm[i], null);
                        maleStemY.push(0, maleCounts[i], null);
                        femaleStemX.push(xf[i], xf[i], null);
                        femaleStemY.push(0, femaleCounts[i], null);
                      }
                      return [
                        {
                          x: maleStemX,
                          y: maleStemY,
                          type: 'scatter',
                          mode: 'lines',
                          connectgaps: false,
                          line: { color: '#0284c7', width: 2 },
                          showlegend: false,
                          hoverinfo: 'skip',
                        },
                        {
                          x: xm,
                          y: maleCounts,
                          type: 'scatter',
                          mode: 'markers',
                          marker: { color: '#0284c7', size: 9, symbol: 'circle' },
                          name: 'Males',
                        },
                        {
                          x: femaleStemX,
                          y: femaleStemY,
                          type: 'scatter',
                          mode: 'lines',
                          connectgaps: false,
                          line: { color: '#e11d48', width: 2 },
                          showlegend: false,
                          hoverinfo: 'skip',
                        },
                        {
                          x: xf,
                          y: femaleCounts,
                          type: 'scatter',
                          mode: 'markers',
                          marker: { color: '#e11d48', size: 9, symbol: 'circle' },
                          name: 'Females',
                        },
                      ];
                    })()}
                    layout={lightPlotLayout({
                      autosize: true,
                      xaxis: { tickvals: Array.from({ length: STAGE_LABELS.length }, (_, i) => i), ticktext: STAGE_LABELS, title: 'Developmental Stage', showgrid: true, gridcolor: '#f1f5f9', tickangle: -45 },
                      yaxis: { title: 'Organisms', rangemode: 'tozero', showgrid: true, gridcolor: '#f1f5f9' },
                      margin: { l: 45, r: 15, t: 15, b: 80 },
                    })}
                    useResizeHandler
                    style={{ width: '100%', height: '100%' }}
                  />
                </div>
              </div>

              <div className="card-panel">
                <h2
                  title="Maturity Ogives & Axes Guide — X-Axis: Carapace Width CW (mm, linear scale [20, 160]); Y-Axis: Probability [0, 1] of terminal morphometric maturity P(Mature | CW, T) or commercial trap retention S(CW). Solid curves show theoretical log-logistic ogives (Male L50 = 91.8 mm, Female L50 = 51.6 mm at T_ref = 4 °C, shifting -2 mm/°C); diamonds show empirical binned maturity proportions from live agents; dashed orange curve shows logistic trap selectivity (S50 = 95 mm, σ = 5 mm)."
                  style={{ cursor: 'help' }}
                >
                  Maturity Ogives & Fishery Selectivity ⓘ
                </h2>
                <div style={{ width: '100%', height: 320 }}>
                  <Plot
                    data={[
                      {
                        x: sizes,
                        y: theoryMatMale,
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Male Ogive (L50=91.8)',
                        line: { color: '#0284c7', width: 2.2 },
                      },
                      {
                        x: sizes,
                        y: theoryMatFemale,
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Female Ogive (L50=51.6)',
                        line: { color: '#e11d48', width: 2.2 },
                      },
                      {
                        x: sizes,
                        y: selectivity,
                        type: 'scatter',
                        mode: 'lines',
                        name: 'Gear Selectivity (95mm)',
                        line: { color: '#f59e0b', dash: 'dash', width: 2 },
                      },
                      ...(empiricalOgive.male.x.length > 0
                        ? [
                            {
                              x: empiricalOgive.male.x,
                              y: empiricalOgive.male.y,
                              type: 'scatter',
                              mode: 'markers',
                              name: 'Empirical Male Maturity',
                              marker: { color: '#0284c7', size: 7, symbol: 'diamond', line: { color: '#0f172a', width: 0.8 } },
                            },
                          ]
                        : []),
                      ...(empiricalOgive.female.x.length > 0
                        ? [
                            {
                              x: empiricalOgive.female.x,
                              y: empiricalOgive.female.y,
                              type: 'scatter',
                              mode: 'markers',
                              name: 'Empirical Female Maturity',
                              marker: { color: '#e11d48', size: 7, symbol: 'diamond', line: { color: '#0f172a', width: 0.8 } },
                            },
                          ]
                        : []),
                    ]}
                    layout={lightPlotLayout({
                      autosize: true,
                      xaxis: { title: 'Carapace Width (mm)', range: [20, 160], showgrid: true, gridcolor: '#f1f5f9' },
                      yaxis: { title: 'P(Mature) / Selectivity', range: [0, 1.05], showgrid: true, gridcolor: '#f1f5f9' },
                      legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                      margin: { l: 45, r: 15, t: 15, b: 40 },
                    })}
                    useResizeHandler
                    style={{ width: '100%', height: '100%' }}
                  />
                </div>
              </div>
            </div>

            {/* Column 2 */}
            <div style={{ display: 'flex', flexDirection: 'column', gap: 16 }}>
              <div className="card-panel">
                <h2
                  title="Size Frequency KDE & Axes Guide — X-Axis: Carapace Width CW (mm, linear scale [0, 165]) with dashed red legal size threshold (95 mm); Y-Axis: Population-weighted Gaussian Kernel Density (bandwidth h = 3.0 mm, normalized by total living benthic crabs so the integral of each curve equals that demographic group's fraction of the benthic stock)."
                  style={{ cursor: 'help' }}
                >
                  Size Frequency by Sex & Maturity ⓘ
                </h2>
                <div style={{ width: '100%', height: 320 }}>
                  <Plot
                    data={(() => {
                      const allMatFemales = [...matFemales, ...oviFemales];
                      const totalBenthic = Math.max(
                        1,
                        immMales.length + sublegalMatMales.length + legalMatMales.length + immFemales.length + allMatFemales.length
                      );
                      const kde = (vals, h = 3.0) => {
                        if (!vals.length) return Array(100).fill(0);
                        const grid = Array.from({ length: 100 }, (_, i) => 10 + (i / 99) * 160);
                        return grid.map(x => {
                          let sum = 0;
                          for (const v of vals) {
                            const z = (x - v) / h;
                            sum += Math.exp(-0.5 * z * z);
                          }
                          return sum / (totalBenthic * h * Math.sqrt(2 * Math.PI));
                        });
                      };
                      const grid = Array.from({ length: 100 }, (_, i) => 10 + (i / 99) * 160);
                      const imM = kde(immMales.map(a => a.cw));
                      const subM = kde(sublegalMatMales.map(a => a.cw));
                      const legM = kde(legalMatMales.map(a => a.cw));
                      const imF = kde(immFemales.map(a => a.cw));
                      const matF = kde(allMatFemales.map(a => a.cw));
                      const maxY = Math.max(...imM, ...subM, ...legM, ...imF, ...matF, 0.01);
                      return [
                        { x: grid, y: imM, type: 'scatter', mode: 'lines', name: 'Immature Male', line: { color: '#56B4E9', width: 2 }, fill: 'tozeroy', fillcolor: 'rgba(86, 180, 233, 0.3)' },
                        { x: grid, y: subM, type: 'scatter', mode: 'lines', name: 'Sublegal Mature Male', line: { color: '#0072B2', width: 2 }, fill: 'tozeroy', fillcolor: 'rgba(0, 114, 178, 0.3)' },
                        { x: grid, y: legM, type: 'scatter', mode: 'lines', name: 'Legal Mature Male (≥95mm)', line: { color: '#003B73', width: 2 }, fill: 'tozeroy', fillcolor: 'rgba(0, 59, 115, 0.3)' },
                        { x: grid, y: imF, type: 'scatter', mode: 'lines', name: 'Immature Female', line: { color: '#CC79A7', width: 2 }, fill: 'tozeroy', fillcolor: 'rgba(204, 121, 167, 0.3)' },
                        { x: grid, y: matF, type: 'scatter', mode: 'lines', name: 'Mature Female', line: { color: '#785EF0', width: 2 }, fill: 'tozeroy', fillcolor: 'rgba(120, 94, 240, 0.3)' },
                      ];
                    })()}
                    layout={lightPlotLayout({
                      autosize: true,
                      xaxis: { title: 'Carapace Width (mm)', range: [0, 165], showgrid: true, gridcolor: '#f1f5f9' },
                      yaxis: { title: 'Density', showgrid: true, gridcolor: '#f1f5f9' },
                      shapes: [
                        {
                          type: 'line',
                          x0: legalSize,
                          x1: legalSize,
                          y0: 0,
                          y1: 1,
                          yref: 'paper',
                          line: { color: '#dc2626', width: 2, dash: 'dash' },
                        },
                      ],
                      annotations: [
                        {
                          x: legalSize,
                          y: 0.95,
                          yref: 'paper',
                          text: `Legal (${legalSize} mm)`,
                          font: { color: '#dc2626', size: 10 },
                          showarrow: false,
                        },
                      ],
                      legend: { x: 0.65, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                      margin: { l: 45, r: 15, t: 15, b: 40 },
                    })}
                    useResizeHandler
                    style={{ width: '100%', height: '100%' }}
                  />
                </div>
              </div>
            </div>
          </div>
        )}

        {/* ================================================================== */}
        {/* TAB 4: Assessment & Calibration */}
        {/* ================================================================== */}
        {activeTab === 4 && (
          <div>
            {/* Top Toolbar */}
            <div style={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', background: '#ffffff', border: '1px solid #cbd5e1', borderRadius: 8, padding: '10px 14px', marginBottom: 14 }}>
              <div style={{ display: 'flex', alignItems: 'center', gap: 10 }}>
                <button
                  type="button"
                  className="secondary"
                  title="Restore transport step size (10 d), horizon (2 y), and rewind increment (10 d) to their default values."
                  onClick={() => {
                    setStepDays(10);
                    setDurationYears(2);
                    setRewindDays(10);
                  }}
                >
                  Reset Transport
                </button>
                <span
                  style={{ color: '#64748b', fontSize: 12, cursor: 'help' }}
                  title="Active simulation horizon (years) and stepping stride (days per UI tick)."
                >
                  Horizon: <strong>{durationYears} y</strong> · Step: <strong>{stepDays} d</strong>
                </span>
              </div>
              <div style={{ display: 'flex', gap: 6 }}>
                <button type="button" className="secondary" title="Advance simulation by one Step (d) interval." onClick={() => step()}>▶❚ Step</button>
                <button type="button" className={running ? 'btn-pause' : 'btn-start'} title={running ? 'Pause continuous simulation stepping.' : 'Start continuous simulation stepping.'} onClick={running ? pause : start}>
                  {running ? '⏸ Pause' : '▶ Start'}
                </button>
                <button type="button" className="btn-stop" title="Stop and reset simulation to Day 0 (0-01-01)." onClick={stop}>⏹ Stop</button>
                <button type="button" className="btn-rewind" title="Roll simulation state back by Rewind (d) days." onClick={() => rewind()}>⏪ Rewind</button>
              </div>
            </div>

            {/* Row 1: Annual Production Table + Stock-Recruitment */}
            <div style={{ display: 'grid', gridTemplateColumns: '1fr 1fr', gap: 14, marginBottom: 14 }}>
              {/* Annual Production Table */}
              <div className="card-panel">
                <h2
                  title="Annual Production Table Guide — End-of-year (365-day cadence) demographic, biomass, spawning stock, recruitment, and harvest accounting. Hover over any column header or value for variable definitions and units."
                  style={{ cursor: 'help' }}
                >
                  Annual Production & Assessment Summary ⓘ
                </h2>
                <div style={{ overflowX: 'auto' }}>
                  <table style={{ width: '100%', borderCollapse: 'collapse', fontSize: 11 }}>
                    <thead>
                      <tr style={{ background: '#f1f5f9', color: '#334155' }}>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Completed annual simulation cycle (1 year = 365 days).">Year</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Total living benthic wet biomass (kg) summed over all surviving male and female instars using sex- and maturity-specific allometry (W = α·CW^β).">Biomass (kg)</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Commercial fishable stock biomass (kg): living morphometrically mature males with carapace width CW ≥ 95 mm.">Legal Biomass (kg)</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Realized annual commercial harvest landings (kg wet mass) removed during that year's fishing season.">Catch (kg)</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Cumulative total number of legal males harvested since simulation Day 0.">Cumul. Catch</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Spawners — Female Spawning Stock Biomass (SSB_F, kg wet mass of all living morphometrically mature females). Hover over row values to view mature female headcount and annual eggs spawned.">Spawners (SSB kg)</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Annual recruitment (individuals): net new Stage 4 (Instar 1) benthic juveniles settling from pelagic megalopae during the year.">Recruits</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Arithmetic mean carapace width (mm) across all living benthic crabs at year-end.">Mean CW (mm)</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Realized annual exploitation fraction: Catch (kg) / (Legal Biomass (kg) + Catch (kg)).">Harvest Rate</th>
                      </tr>
                    </thead>
                    <tbody>
                      {annual.map((a) => {
                        const ssbKg = Number(a.female_ssb_kg ?? a.spawners ?? 0);
                        const matFemCnt = a.mature_females ?? '—';
                        const eggsYr = a.eggs_spawned !== undefined ? Math.round(a.eggs_spawned).toLocaleString() : '—';
                        return (
                          <tr key={a.year}>
                            <td style={cellStyle} title={`Year ${a.year} (Day ${a.day})`}>{a.year}</td>
                            <td style={cellStyle} title={`Total benthic biomass: ${a.biomass_kg.toFixed(2)} kg`}>{a.biomass_kg.toFixed(0)}</td>
                            <td style={cellStyle} title={`Fishable legal male biomass (CW ≥ 95 mm): ${a.legal_biomass_kg.toFixed(2)} kg`}>{a.legal_biomass_kg.toFixed(0)}</td>
                            <td style={cellStyle} title={`Annual commercial landings: ${(a.annual_catch_kg || 0).toFixed(2)} kg`}>{(a.annual_catch_kg || 0).toFixed(0)}</td>
                            <td style={cellStyle} title={`Cumulative legal males harvested: ${a.cumulative_catch} crabs (${(a.cumulative_catch_kg || 0).toFixed(1)} kg)`}>{a.cumulative_catch}</td>
                            <td
                              style={{ ...cellStyle, cursor: 'help' }}
                              title={`Female Spawning Stock Biomass: ${ssbKg.toFixed(2)} kg | Mature Females: ${matFemCnt} crabs | Annual Eggs Extruded: ${eggsYr}`}
                            >
                              {ssbKg.toFixed(1)}
                            </td>
                            <td style={cellStyle} title={`New Stage 4 (Instar 1) benthic recruits settled in Year ${a.year}: ${a.recruits} crabs`}>{a.recruits}</td>
                            <td style={cellStyle} title={`Mean benthic carapace width: ${a.mean_cw.toFixed(2)} mm`}>{a.mean_cw.toFixed(1)}</td>
                            <td style={cellStyle} title={`Realized annual harvest fraction of available legal male biomass: ${(a.f_rate * 100).toFixed(2)}%`}>{(a.f_rate * 100).toFixed(1)}%</td>
                          </tr>
                        );
                      })}
                      {annual.length === 0 && (
                        <tr>
                          <td colSpan={9} style={{ ...cellStyle, textAlign: 'center', color: '#94a3b8' }}>
                            Run simulation for ≥1 year to populate annual summary.
                          </td>
                        </tr>
                      )}
                    </tbody>
                  </table>
                </div>
              </div>

              {/* Stock-Recruitment Panel */}
              <div className="card-panel">
                <h2
                  title="Stock-Recruitment & Axes Guide — X-Axis: Spawners S_t (Female Spawning Stock Biomass in kg, log10 scale); Y-Axis: Lagged Recruits R_{t+1} (Age-0 Stage 4 benthic recruits in individuals, log10 scale). Fits Ricker R = α·S·exp(-β·S) (overcompensatory cannibalism/crowding) and Beverton-Holt R = α·S/(1 + β·S) (asymptotic nursery habitat ceiling) via log-linear regression."
                  style={{ cursor: 'help' }}
                >
                  Stock-Recruitment Relationship ⓘ
                </h2>
                <div style={{ width: '100%', height: 360 }}>
                  {srFits ? (
                    <Plot
                      data={[
                        {
                          x: srFits.spawners,
                          y: srFits.recruits,
                          mode: 'markers',
                          type: 'scatter',
                          name: 'Observed',
                          marker: { color: '#0f172a', size: 9, symbol: 'diamond' },
                        },
                        {
                          x: srFits.sCurve,
                          y: srFits.rkCurve,
                          mode: 'lines',
                          type: 'scatter',
                          name: `Ricker (R²=${srFits.fits.ricker.r2.toFixed(3)})`,
                          line: { color: '#e11d48', width: 2.2 },
                        },
                        {
                          x: srFits.sCurve,
                          y: srFits.bhCurve,
                          mode: 'lines',
                          type: 'scatter',
                          name: `Beverton-Holt (R²=${srFits.fits.bevertonHolt.r2.toFixed(3)})`,
                          line: { color: '#0284c7', width: 2.2, dash: 'dash' },
                        },
                      ]}
                      layout={lightPlotLayout({
                        autosize: true,
                        xaxis: { title: 'Spawners (Female SSB, kg; log scale)', type: 'log', showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Recruits (Stage-4 Abundance; log scale)', type: 'log', showgrid: true, gridcolor: '#f1f5f9' },
                        legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                        margin: { l: 50, r: 15, t: 15, b: 40 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  ) : (
                    <div style={{ display: 'flex', alignItems: 'center', justifyContent: 'center', height: '100%', color: '#94a3b8', fontSize: 13 }}>
                      Run simulation for ≥2 years to fit stock-recruitment curves.
                    </div>
                  )}
                </div>
              </div>
            </div>

            {/* Row 2: Macro-Ecological Model Fits */}
            <div style={{ display: 'grid', gridTemplateColumns: '1fr 1fr', gap: 14, marginBottom: 14 }}>
              {/* Macro Model Comparison */}
              <div className="card-panel">
                <h2
                  title="Macro-Model Comparison & Axes Guide — X-Axis: Simulation Year (linear annual scale); Y-Axis: Fishable Legal Male Biomass B_t (kg, linear scale). Compares individual-based legal male biomass against fitted discrete-time Schaefer surplus production B_{t+1} = B_t + r·B_t(1 − B_t/K) − C_t and Deriso-Schnute Delay-Difference B_{t+1} = s(B_t − C_t) + R_{t+1} trajectories."
                  style={{ cursor: 'help' }}
                >
                  Macro-Ecological Model Comparison ⓘ
                </h2>
                <div style={{ width: '100%', height: 360 }}>
                  {macroFits ? (
                    <Plot
                      data={[
                        {
                          x: macroFits.times,
                          y: macroFits.biomasses,
                          mode: 'lines+markers',
                          type: 'scatter',
                          name: 'Observed Legal Biomass',
                          line: { color: '#0f172a', width: 2.5 },
                          marker: { size: 7 },
                        },
                        {
                          x: macroFits.times,
                          y: macroFits.schaefer.predicted,
                          mode: 'lines',
                          type: 'scatter',
                          name: `Schaefer (r=${macroFits.schaefer.r.toFixed(3)}, R²=${macroFits.schaefer.r2.toFixed(3)})`,
                          line: { color: '#0284c7', width: 2.2, dash: 'dash' },
                        },
                        {
                          x: macroFits.times,
                          y: macroFits.delayDiff.predicted,
                          mode: 'lines',
                          type: 'scatter',
                          name: `Delay-Diff (s=${macroFits.delayDiff.s.toFixed(3)}, R²=${macroFits.delayDiff.r2.toFixed(3)})`,
                          line: { color: '#e11d48', width: 2.2, dash: 'dot' },
                        },
                      ]}
                      layout={lightPlotLayout({
                        autosize: true,
                        xaxis: { title: 'Year', showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Legal Biomass (kg)', showgrid: true, gridcolor: '#f1f5f9' },
                        legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                        margin: { l: 50, r: 15, t: 15, b: 40 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  ) : (
                    <div style={{ display: 'flex', alignItems: 'center', justifyContent: 'center', height: '100%', color: '#94a3b8', fontSize: 13 }}>
                      Run simulation for ≥3 years to fit macro-ecological models.
                    </div>
                  )}
                </div>
              </div>

              {/* Calibration Criteria */}
              <div className="card-panel">
                <h2
                  title="Multi-Attribute Calibration Criteria Guide — Automated 5-point biological and dynamical realism audit comparing live IBM state against empirical snow crab reference bounds. Hover over each criterion row for mathematical threshold definitions."
                  style={{ cursor: 'help' }}
                >
                  Multi-Attribute Calibration Criteria ⓘ
                </h2>
                <div style={{ overflowX: 'auto' }}>
                  <table style={{ width: '100%', borderCollapse: 'collapse', fontSize: 11 }}>
                    <thead>
                      <tr style={{ background: '#f1f5f9', color: '#334155' }}>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Diagnostic biological or demographic invariant tested.">Criterion</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Realized metric computed from the current simulation trajectory.">Metric Value</th>
                        <th style={{ ...cellStyle, cursor: 'help' }} title="Validation outcome (PASS, FAIL, or PENDING if further simulation years are required).">Status</th>
                      </tr>
                    </thead>
                    <tbody>
                      {(() => {
                        const crit = evaluatePopulationCriteria(history, agents, params);
                        return (
                          <>
                            <tr title="Verifies that the benthic population avoids extinction (N_living ≥ 1 individual).">
                              <td style={{ ...cellStyle, cursor: 'help' }}>1. Population Persistence (≥ 1)</td>
                              <td style={cellStyle}>{`${crit.nLiving} alive`}</td>
                              <td style={{ ...cellStyle, color: crit.persistence ? '#16a34a' : '#dc2626', fontWeight: 600 }}>
                                {crit.persistence ? 'PASS' : 'FAIL'}
                              </td>
                            </tr>
                            <tr title="Verifies that density-dependent carrying-capacity feedback prevents demographic explosion (peak abundance ≤ 3K).">
                              <td style={{ ...cellStyle, cursor: 'help' }}>2. Population Bounds (≤ 3K)</td>
                              <td style={cellStyle}>{`${crit.maxPop} / ${Math.round(crit.k * 3)}`}</td>
                              <td style={{ ...cellStyle, color: crit.noExplosion ? '#16a34a' : '#dc2626', fontWeight: 600 }}>
                                {crit.noExplosion ? 'PASS' : 'FAIL'}
                              </td>
                            </tr>
                            <tr title="Verifies that mean benthic carapace width remains within ±20% of its initial value, ruling out runaway dwarfism or gigantism.">
                              <td style={{ ...cellStyle, cursor: 'help' }}>3. Size Structure Stability (≤ 20%)</td>
                              <td style={cellStyle}>{crit.sizeDrift !== null ? `${(crit.sizeDrift * 100).toFixed(1)}%` : 'N/A'}</td>
                              <td style={{ ...cellStyle, color: crit.sizeDrift === null ? '#64748b' : (crit.sizeStabilityOk ? '#16a34a' : '#dc2626'), fontWeight: 600 }}>
                                {crit.sizeDrift === null ? 'PENDING' : (crit.sizeStabilityOk ? 'PASS' : 'FAIL')}
                              </td>
                            </tr>
                            <tr title="Root-mean-square error between realized binned maturity proportions and theoretical DFO log-logistic maturity ogives (RMSE ≤ 0.35).">
                              <td style={{ ...cellStyle, cursor: 'help' }}>4. Maturity Ogive Fidelity (RMSE ≤ 0.35)</td>
                              <td style={cellStyle}>{crit.maturityRmse !== null ? crit.maturityRmse.toFixed(3) : 'N/A'}</td>
                              <td style={{ ...cellStyle, color: crit.maturityRmse === null ? '#64748b' : (crit.isMaturityRealistic ? '#16a34a' : '#dc2626'), fontWeight: 600 }}>
                                {crit.maturityRmse === null ? 'PENDING' : (crit.isMaturityRealistic ? 'PASS' : 'FAIL')}
                              </td>
                            </tr>
                            <tr title="Root-mean-square error (mm) between realized mean carapace width by stage and empirical modal instar bounds (RMSE ≤ 15 mm).">
                              <td style={{ ...cellStyle, cursor: 'help' }}>5. Growth Schedule Fidelity (RMSE ≤ 15 mm)</td>
                              <td style={cellStyle}>{crit.growthRmse !== null ? `${crit.growthRmse.toFixed(1)} mm` : 'N/A'}</td>
                              <td style={{ ...cellStyle, color: crit.growthRmse === null ? '#64748b' : (crit.isGrowthRealistic ? '#16a34a' : '#dc2626'), fontWeight: 600 }}>
                                {crit.growthRmse === null ? 'PENDING' : (crit.isGrowthRealistic ? 'PASS' : 'FAIL')}
                              </td>
                            </tr>
                          </>
                        );
                      })()}
                    </tbody>
                  </table>
                </div>
                <div style={{ marginTop: 12, padding: 10, background: '#f8fafc', borderRadius: 6, fontSize: 11, color: '#475569' }}>
                  Full criteria evaluation requires ≥5 annual periods. Advance simulation to unlock complete assessment.
                </div>
              </div>
            </div>

            {/* Row 3: Macro Model Diagnostics */}
            <div style={{ display: 'grid', gridTemplateColumns: '1fr 1fr', gap: 14 }}>
              {/* Schaefer Diagnostics */}
              <div className="card-panel">
                <h2
                  title="Schaefer Phase-Plane & Axes Guide — X-Axis: Standing Legal Biomass B_t (kg, linear scale); Y-Axis: Annual Surplus Production P_t = B_{t+1} − B_t + C_t (kg/yr, linear scale). Overlays the fitted logistic parabola P(B) = r·B(1 − B/K), whose apex gives Maximum Sustainable Yield MSY = r·K/4 at B_MSY = K/2."
                  style={{ cursor: 'help' }}
                >
                  Schaefer Surplus Production Diagnostics ⓘ
                </h2>
                <div style={{ width: '100%', height: 360 }}>
                  {macroFits ? (
                    <Plot
                      data={[
                        {
                          x: macroFits.biomasses,
                          y: macroFits.biomasses.map((b, i) => i > 0 ? b - macroFits.biomasses[i - 1] + macroFits.catches[i - 1] : null),
                          mode: 'markers',
                          type: 'scatter',
                          name: 'Observed Production',
                          marker: { color: '#0f172a', size: 8 },
                        },
                        {
                          x: [...Array(60)].map((_, i) => macroFits.schaefer.K * i / 60),
                          y: [...Array(60)].map((_, i) => {
                            const B = macroFits.schaefer.K * i / 60;
                            return macroFits.schaefer.r * B * (1 - B / macroFits.schaefer.K);
                          }),
                          mode: 'lines',
                          type: 'scatter',
                          name: `Fitted Parabola (MSY = ${macroFits.schaefer.msy.toFixed(0)} kg)`,
                          line: { color: '#0284c7', width: 2.5 },
                        },
                      ]}
                      layout={lightPlotLayout({
                        autosize: true,
                        xaxis: { title: 'Legal Biomass B_t (kg)', showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Surplus Production ΔB + C (kg/yr)', showgrid: true, gridcolor: '#f1f5f9' },
                        legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                        margin: { l: 50, r: 15, t: 15, b: 40 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  ) : (
                    <div style={{ display: 'flex', alignItems: 'center', justifyContent: 'center', height: '100%', color: '#94a3b8', fontSize: 13 }}>
                      Awaiting macro-model fit (≥3 annual periods).
                    </div>
                  )}
                </div>
              </div>

              {/* Macro-Model Residual Diagnostics */}
              <div className="card-panel">
                <h2
                  title="Macro-Model Residuals & Axes Guide — X-Axis: Simulation Year (linear annual scale); Y-Axis: Biomass Residual e_t = B_{t,obs} − B_{t,pred} (kg, linear scale centered at 0). Compares annual prediction errors for the Schaefer and Deriso-Schnute Delay-Difference models to detect structural bias or cyclic lag mismatch."
                  style={{ cursor: 'help' }}
                >
                  Macro-Model Residual Diagnostics (Obs − Pred) ⓘ
                </h2>
                <div style={{ width: '100%', height: 360 }}>
                  {macroFits ? (
                    <Plot
                      data={[
                        {
                          x: macroFits.times,
                          y: macroFits.biomasses.map((b, i) => b - (macroFits.schaefer.predicted[i] ?? b)),
                          mode: 'lines+markers',
                          type: 'scatter',
                          name: `Schaefer Residuals (R²=${macroFits.schaefer.r2.toFixed(3)})`,
                          line: { color: '#0284c7', width: 2 },
                          marker: { size: 6 },
                        },
                        {
                          x: macroFits.times,
                          y: macroFits.biomasses.map((b, i) => b - (macroFits.delayDiff.predicted[i] ?? b)),
                          mode: 'lines+markers',
                          type: 'scatter',
                          name: `Delay-Diff Residuals (s=${macroFits.delayDiff.s.toFixed(3)}, R²=${macroFits.delayDiff.r2.toFixed(3)})`,
                          line: { color: '#e11d48', width: 2, dash: 'dash' },
                          marker: { size: 6 },
                        },
                        {
                          x: [macroFits.times[0], macroFits.times[macroFits.times.length - 1]],
                          y: [0, 0],
                          mode: 'lines',
                          type: 'scatter',
                          name: 'Zero Residual',
                          line: { color: '#94a3b8', width: 1, dash: 'dot' },
                          showlegend: false,
                        },
                      ]}
                      layout={lightPlotLayout({
                        autosize: true,
                        xaxis: { title: 'Year', showgrid: true, gridcolor: '#f1f5f9' },
                        yaxis: { title: 'Biomass Residual (kg)', showgrid: true, gridcolor: '#f1f5f9' },
                        legend: { x: 0.02, y: 0.98, bgcolor: 'rgba(255,255,255,0.85)', bordercolor: '#cbd5e1', borderwidth: 1 },
                        margin: { l: 55, r: 15, t: 15, b: 40 },
                      })}
                      useResizeHandler
                      style={{ width: '100%', height: '100%' }}
                    />
                  ) : (
                    <div style={{ display: 'flex', alignItems: 'center', justifyContent: 'center', height: '100%', color: '#94a3b8', fontSize: 13 }}>
                      Awaiting macro-model residuals (≥3 annual periods).
                    </div>
                  )}
                </div>
              </div>
            </div>
          </div>
        )}
      </main>
    </div>
  );
}

const cellStyle = { padding: '6px 8px', border: '1px solid #e2e8f0', textAlign: 'center' };
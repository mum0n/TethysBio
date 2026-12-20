# AgentSnowCrab

Browser/Electron port of the TethysBio snow crab IBM, vendored at
`TethysBio/agentsnowcrab/`. It is a simplified implementation of the same
biology, not an equivalent simulator. Pre-recruit stages 1–11 are developmentally
quantized aggregate cohorts that individuate at stage 12, with a separate surface
temperature field for pelagic stages; movement still evaluates a 9-point stencil
rather than the full movement neighbourhood.

A hosted build of an earlier version is at https://mum0n.github.io/agentsnowcrab/.

Runs in any supported browser via Vite, or as a desktop Electron app. All data
is stored internally (Zustand state + local JSON export/import); no external
services.

## Features
- **Tab 1: Controls & AOI Setup** — Scotian Shelf bathymetry AOI selector and seasonal bottom temperature climatology.
- **Tab 2: Simulation & Habitat** — spatial habitat & organism distribution, abundance trajectories, environmental distributions, exclusion zones, and simulation parameter controls.
- **Tab 3: Demographics & Growth** — stage structure, maturity ogives, size-frequency distributions, and biological summary.
- **Tab 4: Assessment & Calibration** — annual production summary, stock-recruitment fits, macro-ecological fits, and multi-attribute criteria.

## Model
- Snow-crab (*Chionoecetes opilio*) IBM following `TethysBio`'s biological rules:
  - Hiatt logarithmic growth increment with terminal-molt penalty, condition modifier, and mass-conserving ecdysis coupling ($\Delta W$ deducted directly from `energy_reserve`).
  - Boltzmann-Arrhenius physiological rate factor (`arrheniusRate`) and degree-day progression (`arrheniusDegreeDayIncrement`, anchored at $4.5^\circ\text{C}\cdot\text{d/day}$ at $T_{\text{ref}} = 3.0^\circ\text{C}$) governing basal metabolic maintenance (`calculateEnergyChange`) and ecdysis gating (`moltProbability`).
  - Sex-specific size- and temperature-dependent maturity ogives (`maturityProbability`), competing-risks multi-hazard daily mortality (`mortalityHazards` including soft-shell vulnerability, trait heterogeneity, and $C^0$-bilinear $B \times B$ localized crowding feedback), and 9-point habitat taxis with 8-direction inhospitable escape probes.
  - Commercial fishery harvest gate on legal-size males (threshold from `[fishery]`) parameterized by finite annual harvest rate ($F_{\text{daily}} = -\ln(1 - H_{\text{annual}}) / D_{\text{season}}$) outside active MPA exclusion zones.
- Configs: `default` and `snowcrab` overlays in `src/config/`, cross-checked against `TethysBio/configs/snowcrab.toml` for shared parameter names by `TethysBio/scripts/check_js_parity.jl`.

## Run

Requires Node.js (v18+ recommended).

```powershell
cd TethysBio/agentsnowcrab
npm install
npm run dev            # browser dev server at http://localhost:5173
npm run electron:dev   # desktop Electron window with live Vite server
```

To open the prebuilt standalone HTML dashboard directly without running a server:

```powershell
Start-Process index.html
```

## Rebuilding

Whenever source files under `src/` are modified, rebuild both `dist/` and the self-contained `index.html` bundle:

```powershell
cd TethysBio/agentsnowcrab
npm install            # required once or after dependency changes
npm run build          # runs `vite build && node scripts/make_standalone.mjs`
```

`npm run build` compiles the Vite bundle into `dist/` and inlines the generated JS and CSS into `dist/index.html` and the root `index.html` so it can be opened directly via `file://` without CORS issues.

To run the unit test suite or build the packaged Electron desktop installer:

```powershell
npm test               # runs Vitest (`vitest run`)
npm run electron:build # builds Vite bundle and Electron desktop package
```

Data store: internal only. Use "Export run (JSON)" / file import to persist runs locally.


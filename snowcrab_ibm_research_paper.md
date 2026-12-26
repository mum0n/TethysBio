---
title: "TethysBio: A Modular Individual- and Cohort-Based Modeling Framework for Crustacean Population Dynamics, Applied to Snow Crab (*Chionoecetes opilio*)"
author: "Jae S. Choi"
date: "December 2026"
bibliography: references.bib
papersize: letter
fontsize: 10pt
geometry: margin=2.0cm
header-includes:
  - \usepackage{etoolbox}
  - \usepackage{listings}
  - \AtBeginEnvironment{longtable}{\scriptsize\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.15}}
  - \lstset{basicstyle=\ttfamily\scriptsize,breaklines=true,breakatwhitespace=false,columns=fullflexible,keepspaces=true,frame=none}
  - \setlength{\emergencystretch}{1.5em}
  - \sloppy
abstract: |
  Snow crab (*Chionoecetes opilio*) supports cold-water crustacean fisheries across the Northwest Atlantic, Arctic, and subarctic Pacific shelves. Evaluating stock resilience under ocean warming, shifting Cold Intermediate Layer hydrography, and size-selective male-only exploitation requires simulation tools that resolve decapod life-history processes omitted by conventional aggregated assessment models: discontinuous growth through ecdysis, determinate terminal molt, pronounced sexual size dimorphism, multi-annual spermathecal sperm storage, temperature-modulated embryonic incubation, competing-risks natural mortality, and localized density dependence. Here `TethysBio`, an open-source individual- and cohort-based modeling framework written in Julia atop `Agents.jl`, is formulated, documented, and audited. Species-specific biological rules (allometry, developmental thresholds, ecdysis, and reproduction) are decoupled from the generic spatial simulation engine through an explicit `SpeciesBehavior` dynamic dispatch contract, with *C. opilio* provided as the calibrated reference implementation. Pre-recruit pelagic and early benthic instars (stages 1 through 11) are tracked in developmentally quantized aggregate cohorts (`AggregateGroup`) on a closed $1\text{ km}^2$ reference survey stratum (local self-recruitment without pelagic advection) before individuating into spatial agents (`Organism`) at stage 12, balancing computational scalability against individual-level fidelity. Process toggles permit systematic comparison between a parsimonious demographic baseline and an articulated eco-physiological configuration coupling Kleiber ($W^{0.75}$) bioenergetics, Boltzmann-Arrhenius thermal rates ($E_a = 0.55\text{ eV}$), mass-conserving ecdysis, competing-risks mortality, $C^0$-interpolated local crowding feedback, and softmax habitat taxis. Integrated analytical modules automate empirical covariance initialization, stock-recruitment estimation, Schaefer surplus production, Deriso-Schnute delay-difference, and Generalized Leslie matrix fitting, together with Mohn's $\rho$ retrospective diagnostics. Architectural verification, benchmark timing on $1000 \times 1000$ spatial lattices, and a replicated 36-year multi-stressor contrast experiment (environmental variability, bottom warming, predation, and male-only harvest) are presented.
---

*Fisheries and Oceans Canada, Bedford Institute of Oceanography, Dartmouth, NS, Canada. Contact: `choi.jae.seok@gmail.com`, ORCID: `0000-0003-3632-5723`. Code: [github.com/mum0n/TethysBio](https://github.com/mum0n/TethysBio). Interactive browser dashboard: [mum0n.github.io/TethysBio/agentsnowcrab/](https://mum0n.github.io/TethysBio/agentsnowcrab/).*

# 1. Introduction

## 1.1 Ecological and Fishery Context

The snow crab (*Chionoecetes opilio*, Brachyura: Oregoniidae) is a stenothermic, cold-water decapod distributed across continental shelves of the Northwest Atlantic, the Arctic Ocean, the eastern Bering Sea, and the Sea of Japan [@Tremblay1997; @AlunnoBruscia1998; @Dawe2012]. Ecologically, the species operates as a benthic omnivore and macro-invertebrate predator consuming polychaetes, bivalves, crustaceans, and ophiuroids, while serving as a major prey item for demersal teleosts such as Atlantic cod (*Gadus morhua*) and Atlantic halibut (*Hippoglossus hippoglossus*) [@Dionne2003; @Drinkwater2005; @Boudreau2011]. Spatial distribution is closely bounded by bottom temperature and bathymetry, concentrating on soft-sediment shelf basins bathed by Cold Intermediate Layer (CIL) water masses below approximately $4^\circ\text{C}$ [@Tremblay1997; @Dionne2003; @Marcello2012].

Commercially, *C. opilio* supports valuable trap fisheries across Atlantic Canada and Alaska. Harvest regulation has historically relied on three structural controls (size, sex, and season), restricting landings to males at or above a minimum carapace width ($CW \ge 95\text{ mm}$), protecting female spawning biomass, and scheduling fishing seasons outside soft-shell post-molt periods [@Choi2012; @Skanes2017; @DFO2020; @DFO2022]. Despite conservative male-only harvest rules, abrupt population contractions (most starkly the collapse of the eastern Bering Sea stock between 2018 and 2022 following marine heatwaves and elevated metabolic demand [@Fedewa2020; @Szuwalski2021; @Szuwalski2023]) indicate that exploitation interacts strongly with thermal, bioenergetic, and demographic constraints operating at the individual scale.

## 1.2 Decapod Life-History Mechanics

Modeling snow crab population dynamics requires resolving physiological and developmental mechanisms that differentiate majoid brachyurans from continuously growing finfish or indeterminately molting crustaceans:

- **Discontinuous ecdysis and terminal molt invariance**: Somatic growth occurs solely during discrete molting events. Unlike homarid lobsters (*Homarus americanus*), *C. opilio* undergoes a determinate terminal molt to morphometric maturity, after which somatic growth permanently ceases [@Conan1986; @SainteMarie1995; @SainteMarie1999].
- **Sexual size dimorphism**: Morphometrically mature males reach carapace widths of $95$ to $160\text{ mm}$ with hyper-allometric chelae used in agonistic competition and mate guarding, whereas females undergo terminal molt earlier at $50$ to $95\text{ mm}$ with a broadened abdominal flap adapted for external brood carriage [@AlunnoBruscia1998; @Comeau1998; @Hebert2002].
- **Thermal phenology and skip-molting**: Development from hatching through three pelagic larval stages (Zoea I, Zoea II, Megalopa) and benthic juvenile instars to morphometric maturity spans six to eight years [@Incze1987; @Ouellet2018]. Early benthic instars molt semi-annually, whereas adolescent stages transition to an annual late-winter and spring molt window. When thermal degree-day accumulation or internal energy reserves fall below physiological thresholds during that window, individuals skip-molt and defer ecdysis by one year [@SainteMarie1995; @Dawe2012].
- **Post-terminal cuticular senescence**: Adults survive approximately four to seven years following terminal ecdysis, progressing through five fisheries carapace condition categories (from newly molted soft shell to clean hard, intermediate, worn, and decaying cuticles) accompanied by epibiont fouling, declining multiparous fecundity, and escalating natural mortality [@Moriyasu1998; @DFO2020].
- **Spermathecal storage and thermal embryogenesis**: Females store viable ejaculate in paired ectodermal spermathecae, enabling autonomous fertilization of up to three consecutive annual broods even when local adult males are scarce [@Elner1995; @SainteMarie1997; @SainteMarie2000; @Rondeau2001; @SainteMarie2002]. Clutches of $20{,}000$ to $150{,}000$ eggs [@SainteMarie1993] incubate on maternal pleopods for roughly 12 months in $3$ to $5^\circ\text{C}$ bottom water, extending to 24 months in sub-zero regimes below $1^\circ\text{C}$, generating an alternation between annual and biennial brooding cycles [@Webb2007; @Kuhn2011].

## 1.3 Phenomenological Assessment Models versus Mechanistic IBMs

Fisheries population modeling encompasses two complementary representations: phenomenological macroscopic models (such as lumped-biomass surplus production [@Schaefer1954], delay-difference [@Deriso1980; @Schnute1985], and stage-structured matrix models [@Leslie1945; @Lefkovitch1965; @Caswell2001]) and mechanistic microscopic representations implemented as individual-based models (IBMs) [@Grimm2006; @Visser2008; @Railsback2019]. Phenomenological models are parsimonious and readily estimable from survey indices, yet their state variables are aggregated proxies that assume continuous growth, stationary vital rates, and homogeneous spatial mixing. Under rapid thermal forcing, non-stationary skip-molting, or localized male depletion, these structural assumptions can induce systematic retrospective bias in stock assessments [@Mohn1999; @HurtadoFerro2015].

Conversely, fully articulated IBMs capture individual bioenergetics, spatial taxis, and discontinuous life-history transitions, but often suffer from high computational overhead during pelagic larval phases, opaque parameter coupling, and poor integration with operational stock assessment estimators. Bridging these two levels of description requires a simulation architecture that (i) maintains explicit separation between generic spatial-agent mechanics and species-specific biological rules, (ii) permits controlled toggling of eco-physiological mechanisms against a parsimonious demographic baseline, and (iii) couples individual-level output directly to standard macro-ecological assessment estimators for closed-loop evaluation [@Punt2016].

## 1.4 Objectives and Scope

This paper consolidates the architectural specification, mathematical formulations, software implementation, verification audit, and research framework of `TethysBio`, an open-source Julia package for individual- and cohort-based marine population modeling built on `Agents.jl` [@Datseris2022]. Specifically, the work addresses four objectives:

- Formalize a two-tier modular architecture separating a generic spatial simulation core from species-specific biological dispatch (`SpeciesBehavior`), using *C. opilio* as the empirically calibrated reference system.
- Specify the complete governing equations for pelagic and benthic cohort dynamics, Boltzmann-Arrhenius physiological degree-days, Kleiber bioenergetics, mass-conserving Hiatt ecdysis, log-logistic maturation, spermathecal reproduction, competing-risks mortality, localized crowding feedback, and directed habitat taxis.
- Document the computational implementation, operating-scale benchmarks, environmental data assimilation, configuration hierarchy, programmatic API, and automated verification audit.
- Execute a replicated 36-year multi-stressor contrast experiment across thermal variability, spatial habitat variability, sustained bottom warming, elevated predation, and male-only harvest, and evaluate implications for fisheries stock assessment and downstream Management Strategy Evaluation (MSE).

---

# 2. Model Description (ODD Overview)

The description of `TethysBio` follows the Overview, Design Concepts, and Details (ODD) protocol for individual-based models [@Grimm2006; @Grimm2020]. To keep the architecture transparent before introducing formal state vectors and equations, the conceptual structure is summarized first in plain terms.

## 2.1 Conceptual Overview of Model Structure

At its core, `TethysBio` simulates a virtual patch of seafloor divided into a rectangular grid of cells and stepped forward one day at a time. The entire system consists of three interacting components:

- **A gridded benthic environment**: Every grid cell holds a water depth, a daily bottom temperature, a renewable benthic food stock, and a habitat suitability score. Cells shallower than $20\text{ m}$ or with zero habitat suitability act as non-habitable barriers (land or rocky shoals).
- **Grouped early-life cohorts (`AggregateGroup`)**: Because a single female snow crab releases tens of thousands of eggs, tracking every larva as a separate agent is computationally prohibitive. Eggs (stage 0) remain attached to the mother until spring hatching. From hatching through the three pelagic larval stages (stages 1 to 3) and the first eight benthic juvenile instars (stages 4 to 11), animals at the same stage, cell, and developmental progress are grouped into collective cohorts that survive, grow, and molt together.
- **Individual benthic crabs (`Organism`)**: Once a cohort completes stage 11, it splits into individual spatial agents at stage 12 with an equal sex ratio. Each individual crab tracks its own carapace width, wet mass, energy reserve, time since last molt, accumulated thermal degree-days, maturity status, reproductive state, and four permanent phenotypic traits. Individuals eat, expend energy, molt to grow, undergo a single irreversible terminal molt to adulthood, move toward cooler food-rich cells, compete for mates, die from competing natural causes, and (if they are legal-sized males during the fishing season) face trap capture.

| Model Stage | Biological Phase | Representation | Sex Structure | Molt Cadence |
| :--- | :--- | :--- | :--- | :--- |
| `0` | Brooded embryos | Maternal `egg_count` | Undifferentiated | Incubated on pleopods (1 to 2 yr) |
| `1` to `3` | Pelagic larvae (Zoea I, Zoea II, Megalopa) | `AggregateGroup` | Undifferentiated | $270^\circ\text{C}\cdot\text{d}$ / stage (min 36 to 42 d) |
| `4` to `7` | Early benthic juveniles (Instars 1 to 4) | `AggregateGroup` | Undifferentiated | Semi-annual ($\ge 182.5\text{ d}$, $912.5^\circ\text{C}\cdot\text{d}$) |
| `8` to `11` | Mid-benthic juveniles (Instars 5 to 8) | `AggregateGroup` | Undifferentiated | Annual ($\ge 365\text{ d}$, $1825^\circ\text{C}\cdot\text{d}$) |
| `12` to `16` | Adolescent & adult females (Instars 9 to 13) | Individual `Organism` | Sex-specific | Annual spring window; ceases at terminal molt |
| `12` to `19` | Adolescent & adult males (Instars 9 to 16) | Individual `Organism` | Sex-specific | Annual spring window; ceases at terminal molt |

Table 1: Mapping between `TethysBio` model stage indices, biological phases, computational representations, and developmental cadence.

Each simulated day follows a fixed, two-phase sequence across the stage mapping in Table 1 so that environmental conditions and population-level crowding are updated consistently before individual decisions occur:

```text
DAILY TIME STEP (dt = 1 day)
|
+-- 1. ENVIRONMENT & COHORT PHASE (model_step!)
|      +-- Advance calendar day of year and seasonal fishery flags
|      +-- Update bottom temperature and replenish benthic food in every cell
|      +-- Compute global and local (B x B tile) crowding density ratios
|      `-- Advance AggregateGroups (stages 1-11): survive, accrue degree-days,
|          molt, merge matching cohorts, and individuate stage-12 recruits
|
+-- 2. INDIVIDUAL AGENT PHASE (agent_step!, random activation order)
|      +-- Feed on local food and pay Kleiber metabolic maintenance (update E)
|      +-- Accrue Arrhenius physiological degree-days (update DD)
|      +-- If immature and gates met: molt, grow (Hiatt), test terminal maturity
|      +-- Evaluate competing-risks natural mortality (7 attributed causes)
|      +-- If legal male in fishing season & outside MPA: evaluate trap capture
|      +-- Move to neighboring marine cell (random walk or softmax habitat taxis)
|      `-- If mature female in spring window: mate / use stored sperm / hatch eggs
|
`-- 3. OBSERVATION & ASSESSMENT LAYER (periodic / annual snapshot)
       `-- Record biomass, stage counts, catches, and mortality causes -->
           Fit Schaefer, Delay-Difference, Generalized Leslie, and Mohn's rho
```

Two architectural design choices keep this structure interpretable. First, generic simulation mechanics (grid movement, scheduling, cohort merging, and accounting) are separated from species biology via the `SpeciesBehavior` interface; changing species requires supplying new biological rules without altering the simulation core. Second, ten boolean process toggles allow every eco-physiological mechanism (energetics, thermal stress, degree-days, senescence, spermathecal storage, habitat taxis, cannibalism) to be switched on or off independently against a minimal demographic baseline.

## 2.2 Purpose, Modular Dispatch, and Reporting Invariants

The purpose of `TethysBio` is to simulate individual bioenergetic budgets, thermal molting phenology, spatial movement, reproductive buffering, multi-driver natural mortality, commercial harvest, and emergent population biomass trajectories across multi-annual to multi-decadal horizons, while providing direct diagnostic linkage to macro-ecological assessment models.

The engine is partitioned into two structural tiers:

- **Generic individual- and cohort-based simulation core**: Manages a closed, non-periodic two-dimensional spatial lattice (`GridSpace`), schedules agent execution via `Agents.jl`, maintains environmental forcing fields (temperature, food availability, bathymetry, habitat suitability), tracks pre-individuation pelagic and early benthic instars in `AggregateGroup` containers, and records demographic telemetry.
- **Species-specific behavioral dispatch layer**: Defines abstract types `SpeciesBehavior` and `SpeciesParams`. Generic stepping routines query stage size curves, Hiatt growth increments, physiological degree-day requirements, maturation ogives, fecundity allometries, and Leslie stage tables exclusively via dynamic dispatch. Concrete methods in `SpeciesBehaviorImpl` realize the snow crab (*C. opilio*) parameterization, while fallback methods on `SpeciesBehavior` raise explicit runtime errors if an unimplemented species type is invoked. This contract prevents a newly parameterized species from silently inheriting reference snow crab rates.

```text
                      [ SpeciesBehavior ]  <-- abstract interface
                              |
               +--------------+--------------+
               v                             v
      [ SpeciesBehaviorImpl ]          [ OtherSpeciesBehavior ]
      (Chionoecetes opilio)                (Extensible)
               |
   +-----------+----------------------------------------+
   v           v                    v                   v
Allometry   Development         Phenology         Reproduction
(Hiatt)   (Arrhenius DD)   (Intermolt Gates)   (Spermathecal Store)
```

Two demographic reporting invariants are enforced across the simulation and assessment layers. Total catch (`catch_total`) and legal catch (`catch_legal`) are recorded as distinct telemetry series to conform to stock assessment conventions; under the baseline commercial gate (`is_legal_male`), removals are restricted to males meeting the size-based legal threshold ($CW \ge 95\text{ mm}$; morphometric maturity is not required unless `require_mature_harvest = true`), so both series coincide unless experimental configurations admit sublegal retention. Commercial harvest is controlled solely by `fishery.fishing_probability_daily` and `fishery.fishing_harvest_rate_annual`; setting both to zero deactivates harvest without a redundant toggle.

## 2.3 Entities, State Variables, and Scales

The model tracks three entity classes: individuated spatial agents (`Organism`), pre-individuation aggregate cohorts (`AggregateGroup`), and the discrete spatial environment.

### 2.3.1 Spatial Agents (`Organism`)

Post-individuation benthic crabs (stages 12 through 19 for males, stages 12 through 16 for females) are represented as mobile `GridAgent{2}` structs positioned on the discrete lattice $\Omega = \{1, \dots, N_x\} \times \{1, \dots, N_y\}$. Each individual $i$ carries an internal state vector:

$$\mathbf{x}_i = \left(\text{id}_i,\; \mathbf{p}_i,\; \iota_i,\; s_i,\; a_i,\; CW_i,\; W_i,\; E_i,\; t_{\text{molt}, i},\; \text{DD}_i,\; \mu_{\text{ready}, i},\; N_{\text{eggs}, i},\; t_{\text{hatch}, i},\; S_i,\; m_i,\; \mathbf{q}_i\right)$$

where $\text{id}_i \in \mathbb{N}$ is the unique agent identifier, $\mathbf{p}_i = (x_i, y_i) \in \Omega$ is the grid coordinate, $\iota_i \in \{12, \dots, \iota_{\max}(s_i)\}$ is the integer developmental stage index, $s_i \in \{\text{male}, \text{female}, \text{undifferentiated}\}$ is morphological sex, $a_i \in \mathbb{R}^+$ is chronological age (days), $CW_i \in \mathbb{R}^+$ is carapace width (mm), $W_i \in \mathbb{R}^+$ is wet body mass (g), $E_i \in \mathbb{R}$ is somatic energy reserve (wet-mass-equivalent g), $t_{\text{molt}, i} \in \mathbb{R}$ is the simulation day of the most recent ecdysis, $\text{DD}_i \in \mathbb{R}^+$ is cumulative physiological degree-days since last molt ($^\circ\text{C}\cdot\text{d}$), $\mu_{\text{ready}, i} \in \{0, 1\}$ indicates mating receptivity, $N_{\text{eggs}, i} \in \mathbb{N}_0$ is the extruded pleopod clutch count, $t_{\text{hatch}, i} \in \mathbb{R}^+$ is the scheduled larval hatch day, $S_i \in \{0, 1, 2, 3\}$ is the number of viable spermathecal clutches remaining, $m_i \in \{0, 1\}$ is the irreversible terminal morphometric maturity flag, and $\mathbf{q}_i = (q_g, q_m, q_f, q_z) \in (0.01, 0.99)^4$ is a persistent vector of individual phenotypic quantiles governing growth, maturity, fecundity, and baseline mortality. Carapace condition category $CC_i \in \{1, 2, 3, 4, 5\}$ is computed deterministically from elapsed post-molt shell age $(t - t_{\text{molt}, i})$ rather than stored as a redundant state field.

### 2.3.2 Aggregate Pre-Individuation Cohorts (`AggregateGroup`)

High-abundance early life stages prior to individuation (pelagic Zoea I [stage 1], Zoea II [stage 2], Megalopa [stage 3], and early benthic instars 1 through 8 [model stages 4 through 11]) are represented as collective `AggregateGroup` containers tracking stage index $\iota$, numerical abundance $N_c \in \mathbb{R}^+$, abundance-weighted mean size $CW_c$ (mm), wet mass $W_c$ (g), chronological age $a_c$ (days), accumulated physiological degree-days $\text{DD}_c$, last transition time $t_{\text{molt}, c}$, and grid position $\mathbf{p}_c$. Sex is undifferentiated within aggregate cohorts and assigned at a 1:1 ratio (`male_split_fraction = 0.5`) upon individuation at `juvenile_max_stage` (stage 12). Stage 0 represents brooded embryos carried on maternal pleopods (`Organism.egg_count`) prior to hatching into stage 1 cohorts.

```text
       [ Adult Females ] --(Mating Encounter)--> [ Spermathecal Storage ]
              |                                           |
              v                                           v
       [ Brood Incubation ] <-------------------- [ Egg Extrusion ]
       (Stage 0 on Pleopods, Arrhenius Rate)     (Allometric Fecundity)
              |
              v (Spring Hatch Window: Stage 1 Inflow)
       [ Pelagic Larvae (Stages 1-3) ]
       (Zoea I, Zoea II, Megalopa; 270 DD/stage, T_opt = 11 C)
              |
              v (Settlement & Benthic Metamorphosis at Stage 4)
       [ Aggregate Benthic Cohorts (Stages 4-11) ]
              |
              v (Individuation at Stage 12, 1:1 Sex Split)
       [ Spatial Organism Agents (Stages 12-19) ]
              |
              v (Log-Logistic Terminal Maturation)
       [ Morphometric Adults ]
      +----------+----------+
      v                     v
[ Adult Females ]     [ Adult Males ]
(Breeding Stock)    (Commercial Fishery)
(Terminal Stage 16) (Terminal Stage 19)
```

### 2.3.3 Spatial Environment and Operating Scales

The environment is a closed, non-periodic lattice $\Omega$ (`GridSpace(grid; periodic = false)`) with cell edge length `unit_meters` ($\Delta x$, m). Each cell $(x, y)$ stores bathymetric depth $z(x, y)$ (m), bottom temperature $T(x, y, t)$ ($^\circ\text{C}$), benthic forage density $F(x, y, t)$, and static/climatological habitat suitability $H(x, y) \in [0, 1]$. Simulations step daily ($\Delta t = 1.0\text{ d}$) over multi-annual to multi-decadal horizons.

The baseline `configs/default.toml` specifies a $100 \times 100$ synthetic lattice, whereas `configs/snowcrab.toml` configures a $1000 \times 1000$ lattice at $\Delta x = 1.0\text{ m}$ ($1\text{ km} \times 1\text{ km}$, the spatial footprint of a single snow crab survey stratum) with carrying capacity density $K_{\text{den}} = 6000\text{ individuals km}^{-2}$ for empirically measured stages ($\iota \ge 11$ or mature). Local forage density relaxes via exact exponential integration toward $F_{\max}$ each step, followed by local consumer grazing during the agent phase:

$$F(x, y, t + \Delta t) = \max\!\left(0,\; F_{\max} + \left(F(x, y, t) - F_{\max}\right)\exp(-r_F \Delta t)\right) - \sum_{i \in (x, y)} I_i \Delta t$$

where $r_F = 0.1\text{ d}^{-1}$ is the daily renewal rate, $F_{\max} = 10.0\text{ g cell}^{-1}$ is local per-cell forage capacity (with half-saturation $K_F = 2.0\text{ g cell}^{-1}$, both scaled by `food_availability` in wet-mass-equivalent grams per grid cell rather than areal density $\text{g m}^{-2}$), and $I_i$ is individual ingestion rate ($\text{g d}^{-1}$). Temperature fields are either generated deterministically from sinusoidal seasonal climatologies or assimilated from local oceanographic stores (`data/environmental/` and `data/inputs/`) using ETOPO 2022 / `nwa_bathymetry` bathymetry and World Ocean Atlas 2023 (WOA23) hydrography prepared via the external companion `Tethys` bathymetry and climate-data modules.

## 2.4 Process Scheduling and Configurable Toggle Architecture

Each daily time step executes in a deterministic phase sequence. Model-level updates (`model_step!`) refresh the calendar day of year, seasonal temperature and food fields, cached fishery season flags, global and local $B \times B$ crowding ratios, and aggregate cohort transitions. Individual agents (`agent_step!`) are activated in pseudo-random order using `Agents.Schedulers.Randomly()`, ensuring strict bit-level reproducibility for a fixed RNG seed (`simulation.seed`) because neighborhood density, mate competition, and cannibalism depend on update order. Within `agent_step!`, each individual updates bioenergetics, accumulates degree-days, evaluates ecdysis and terminal maturation, undergoes competing-risks natural mortality, faces commercial fishery capture (if in season and outside the no-take zone), disperses across the spatial lattice, and executes seasonal reproduction.

Ten boolean switches in `IBMParameters.toggles` permit controlled ablation between a parsimonious demographic baseline and the fully articulated eco-physiological configuration (Table 2).

| Biological Process | Distilled Baseline (`toggles` disabled) | Fully Articulated Eco-Physiological Configuration |
| :--- | :--- | :--- |
| Ecdysis eligibility | Minimum intermolt duration ($t - t_{\text{molt}} \ge \Delta t_{\min}$) | Intermolt duration, Arrhenius degree-days ($\text{DD} \ge \text{DD}_{\text{req}}$), energy reserve floor, spring window ($\iota \ge 13$), thermal inhibition |
| Growth increments | Log-scale Hiatt model with phenotypic quantiles and maturity penalty | Hiatt model with nutritional condition modifier, thermal sensitivity, and reserve-constrained wet-mass conservation |
| Foraging and energetics | Unlimited forage; energy balance bypassed | Holling Type II intake with Gaussian thermal scope, Kleiber $W^{0.75}$ Arrhenius maintenance, starvation deficit |
| Temperature coupling | Uncoupled | Drives Arrhenius metabolism, degree-days, embryogenesis, larval viability, molt inhibition, thermal mortality, and taxis |
| Cuticular condition | Tracked by shell age; senescence disabled | Five shell condition classes ($CC_1$ to $CC_5$) with post-terminal senescence mortality and multiparous fecundity decay |
| Mating and fertilization | Local pairing within radius; immediate extrusion | Size-assortative competition ($CW^2$), male mating energy cost, spermathecal storage (3 legal / 2 sublegal clutches) |
| Embryonic incubation | Fixed annual incubation ($\tau = 365\text{ d}$) | Arrhenius annual-to-biennial brooding transition and Jan 1 to Apr 30 truncated Normal spring hatch window |
| Spatial dispersal | Unbiased marine random walk (rejecting $z < 20\text{ m}$) | Softmax habitat taxis over HSI, temperature, food, and $C^0$ crowding repulsion, plus 8-direction escape probes |
| Natural mortality | Stage baseline and size-attenuated predation | Seven competing-risks hazards (baseline $\times$ crowding, predation, soft-shell, starvation, thermal stress, senescence, cannibalism) |

Table 2: Comparison of biological mechanisms across configurable process-toggle states in `TethysBio`.

---

# 3. Mathematical Formulations

Each subsection below formalizes one link in the daily cycle introduced in Section 2.1: how temperature sets physiological clocks and stage size bounds (§3.1), how molting increments body size while conserving mass (§3.2), how individuals reach irreversible terminal maturity (§3.3), how length converts to wet mass and initial survey traits (§3.4), how daily energy balance governs starvation and molt readiness (§3.5 to 3.6), how mating, spermathecal storage, and brooding close the life cycle (§3.7), how competing mortality hazards and local crowding regulate abundance (§3.8), how crabs select benthic habitat (§3.9), and how commercial harvest feeds into macro-ecological assessment estimators (§3.10).

## 3.1 Developmental Indexing, Pelagic Ontogeny, and Saturating Stage Bounds

Life-history indexing maps stage 0 to brooded eggs on maternal pleopods, stages 1 to 3 to pelagic larvae (Zoea I, Zoea II, Megalopa), and stages $\iota \ge 4$ to benthic instars ($\text{instar} = \iota - 3$), up to terminal stage ceilings $\iota_{\max,\text{male}} = 19$ and $\iota_{\max,\text{female}} = 16$.

Physiological progression across pelagic larvae, benthic cohorts, and basal metabolism is governed by a common Boltzmann-Arrhenius rate factor [@Gillooly2001; @Brown2004]:

$$r(T) = \exp\!\left[-\frac{E_a}{k_B}\left(\frac{1}{\max(270.0,\; T + 273.15)} - \frac{1}{T_{\text{ref}} + 273.15}\right)\right]$$

where $E_a = 0.55\text{ eV}$ is the activation energy ($Q_{10}(3\text{ to }13^\circ\text{C}) \approx 2.24$), $k_B = 8.617333262 \times 10^{-5}\text{ eV K}^{-1}$ is the Boltzmann constant, $T$ is ambient temperature ($^\circ\text{C}$), and $T_{\text{ref}} = 3.0^\circ\text{C}$ is the reference benthic temperature where $r(T_{\text{ref}}) = 1.0$. Daily physiological degree-day accumulation is anchored at $(T_{\text{ref}} - T_0)$ with thermal base $T_0 = -1.5^\circ\text{C}$:

$$\Delta \text{DD}_t = (T_{\text{ref}} - T_0) \cdot r(T_t) \, \Delta t$$

yielding $4.5^\circ\text{C}\cdot\text{d/day}$ at $T = 3.0^\circ\text{C}$ while remaining smooth and strictly positive across sub-zero CIL waters. Consistent with larval rearing and Gulf of St. Lawrence field studies [@Incze1987; @Ouellet2018], Zoea I, Zoea II, and Megalopa each require $270^\circ\text{C}\cdot\text{d}$ subject to minimum stage durations of $36$, $36$, and $42\text{ d}$ (`intermolt_days_larval = [0, 36, 36, 42]`). Pelagic larval mortality is amplified away from the thermal optimum $T_{\text{opt,larv}} = 11.0^\circ\text{C}$ ($\sigma_{T,\text{larv}} = 3.5^\circ\text{C}$) by the convex hazard multiplier:

$$h_{\text{temp}}(T) = 1 + \frac{1}{2}\left(\frac{T - T_{\text{opt,larv}}}{\sigma_{T,\text{larv}}}\right)^2$$

and larvae remaining in a pelagic stage past $84\text{ d}$ incur an escalating over-age hazard $Z_{\text{overage}} = 0.05 \cdot \max(0, t_{\text{stage}} - 84.0) / 10.0\text{ d}^{-1}$.

Benthic aggregate cohorts (stages 4 to 11) require $912.5^\circ\text{C}\cdot\text{d}$ and $182.5\text{ d}$ (semi-annual molting) for stages 4 to 7, and $1825.0^\circ\text{C}\cdot\text{d}$ and $365.0\text{ d}$ (annual molting) for stage 8 onward. Cohort transitions follow a cumulative Poisson hazard over accumulated degree-days:

$$h_{\text{trans}}(\text{DD}) = h_0 \cdot F_{\text{Poisson}}(\text{DD}_{\text{acc}};\; \text{DD}_{\text{req}})$$

with $h_0 = 0.35\text{ d}^{-1}$, producing realistic cohort desynchronization. To prevent geometric fragmentation of cohort objects while preserving phenological diversity across the Jan to Apr hatch window, cohorts sharing `(stage, cell_x, cell_y, dd_bin)` in $25^\circ\text{C}\cdot\text{d}$ developmental quanta are merged with abundance-weighted state variables. Upon completing stage 11, cohorts individuate into spatial `Organism` agents at stage 12 within a 2-cell settlement radius (`settlement_dispersal_radius = 2`) with log-normal size dispersion ($\sigma = 0.04$).

For benthic stages ($\iota \ge 4$), the lower carapace-width boundary follows a saturating exponential curve on the logarithmic scale approaching sex-specific asymptotic ceilings ($L_{\infty,\text{male}} = 160.0\text{ mm}$, $L_{\infty,\text{female}} = 95.0\text{ mm}$):

$$\ln S(\iota) = \ln L_\infty + \left(\alpha_{\iota_0} - \ln L_\infty\right)\exp\!\left(-\kappa (\iota - \iota_0)\right)$$

with male parameters $(\alpha_{\iota_0} = 1.102422,\; \kappa = 0.235833,\; \iota_0 = 4.0)$ and female parameters $(\alpha_{\iota_0} = 1.930054,\; \kappa = 0.308476,\; \iota_0 = 5.0)$, while pre-benthic stages use a lookup table ($[0.95, 1.45, 2.5]\text{ mm}$). Unlike unbounded log-linear bounds, this saturating form guarantees monotonicity and prevents impossible size projections at high instars.

## 3.2 Allometric Hiatt Growth and Mass-Conserving Ecdysis

Post-molt carapace width $CW_{t+1}$ (mm) is governed by a sex-specific logarithmic Hiatt relation [@Hiatt1948; @SainteMarie1995] incorporating persistent individual growth quantiles $z_1 = \Phi^{-1}(q_g)$ and stochastic residual variation $z_2, \epsilon$:

$$\ln(CW_{t+1}) = \left(\beta_0 + \beta_1 z_1\right) + \left(s_0 + \beta_2 z_1 + \beta_3 z_2\right)\ln(CW_t) + \delta_{\text{mat}}\,\mathbb{I}_{\text{mat}} + c_{\text{cond}}(C - 1) + \gamma_T (T - T_{\text{ref}, g}) + \epsilon$$

where $\mathbb{I}_{\text{mat}} \in \{0, 1\}$ indicates terminal maturation, $C$ is a bounded nutritional condition factor derived from pre-molt reserves, $c_{\text{cond}} = 0.05$, $\gamma_T = -0.004^\circ\text{C}^{-1}$, $T_{\text{ref}, g} = 4.0^\circ\text{C}$, and $\epsilon \sim \mathcal{N}(0, 0.04^2)$. Male coefficients are $(\beta_0 = 0.30153,\; \beta_1 = 0.02198,\; s_0 = 1.00027,\; \beta_2 = -0.00643655,\; \beta_3 = 0.0017492,\; \delta_{\text{mat}} \sim \mathcal{N}(-0.13564, 0.00922^2))$; female coefficients are $(\beta_0 = 0.1931,\; \beta_1 = 0.0545,\; s_0 = 1.0372,\; \beta_2 = -0.017376,\; \beta_3 = 0.005068,\; \delta_{\text{mat}} \sim \mathcal{N}(-0.131, 0.0252^2))$. Because log-scale slopes slightly exceed unity, post-molt sizes are bounded below by a minimum fractional expansion floor ($12\%$ immature, $6\%$ maturing) and above by $L_\infty$.

When bioenergetics are active, ecdysis enforces wet-mass conservation. The stochastic allometric mass factor $\exp(\varepsilon_W - \sigma_W^2 / 2)$ is drawn once per molt so that required structural tissue accretion $\Delta W = \max(0, W_{\text{post}} - W_{\text{pre}})$ equals the realized mass gain funded from pre-molt energy reserve $E_{\text{pre}}$ (g). If $E_{\text{pre}} < \Delta W$, target post-molt size is scaled down to the fundable mass $W_{\text{pre}} + \max(0, E_{\text{pre}})$ via the exact sex- and maturity-specific allometric exponent $\beta_{\text{wt}}$, bounded below by pre-molt size $CW_t$. Post-molt reserve is updated as:

$$E_{\text{post}} = \max\!\left(0,\; \min\!\left(\kappa_{\text{ret}} E_{\text{pre}},\; E_{\text{pre}} - \Delta W\right)\right)$$

with retention ceiling $\kappa_{\text{ret}} = 0.10$ accounting for exuvial shedding and osmotic work.

## 3.3 Morphometric Maturation Ogives and Terminal Molt Invariance

Morphometric maturation at ecdysis is governed by a log-logistic ogive guarded by an absolute minimum size gate $L_{\text{gate}} = 35.0\text{ mm}$ below which $P(\text{mature}) = 0$:

$$P(\text{mature} \mid CW, T) = \frac{1}{1 + \exp\!\left[-\beta_{\text{mat}}\left(\ln CW - \ln L_{50}(T)\right)\right]}, \qquad L_{50}(T) = \max\!\left(L_{\text{gate}},\; L_{50,\text{base}} + \kappa_T (T - T_{\text{ref}, m})\right)$$

where $\kappa_T = -2.0\text{ mm }^\circ\text{C}^{-1}$ and $T_{\text{ref}, m} = 4.0^\circ\text{C}$ capture the Temperature-Size Rule shift toward larger maturation sizes in colder waters [@SainteMarie1993; @Dawe2012]. Individual $L_{50,\text{base}}$ and slope $\beta_{\text{mat}}$ are mapped deterministically from the agent's persistent `trait_maturity_quantile` against empirical DFO survey distributions (the same quantile drives both, so the two are comonotonic): males $L_{50} \sim \mathcal{N}(91.8, 1.2^2)\text{ mm}$, $\beta_{\text{mat}} \sim \mathcal{N}(6.9957, 0.25^2)$; females $L_{50} \sim \mathcal{N}(51.6, 0.8^2)\text{ mm}$, $\beta_{\text{mat}} \sim \mathcal{N}(12.9812, 0.40^2)$. Maturation is also forced upon reaching each sex's terminal stage ceiling ($\iota_{\max,\text{male}} = 19$, $\iota_{\max,\text{female}} = 16$). Once mature ($m_i = 1$), all subsequent ecdysis is permanently disabled.

## 3.4 Allometric Mass Scaling and Empirical Covariance Initialization

Wet body mass $W$ (g) scales allometrically with carapace width $CW$ (mm) according to sex- and maturity-stratified power laws [@Hebert2002]:

$$W = \alpha_{\text{wt}} \cdot CW^{\beta_{\text{wt}}} \cdot \exp\!\left(\varepsilon_W - \frac{\sigma_W^2}{2}\right), \qquad \varepsilon_W \sim \mathcal{N}(0, \sigma_W^2)$$

with $\sigma_W = 0.08$ and coefficients $(\alpha_{\text{wt}}, \beta_{\text{wt}})$ equal to $(1.830 \times 10^{-4}, 3.160)$ for immature males, $(2.665 \times 10^{-4}, 3.098)$ for mature males, $(3.440 \times 10^{-4}, 2.980)$ for immature females, and $(4.500 \times 10^{-4}, 2.920)$ for mature females.

To preserve empirical joint trait correlations when initializing populations from survey observations, `fit_empirical_biology_model` estimates the covariance of the raw trait vector $\mathbf{y} = [CW,\; W,\; \mathbb{I}_{\text{mat}},\; F]^\mathsf{T}$ (carapace width in mm, wet mass in g, maturity indicator, fecundity), adds a small ridge $10^{-4}\mathbf{I}$ so the estimate stays positive definite even when a trait is constant, and draws synthetic traits from the corresponding multivariate normal.

## 3.5 Bioenergetics and Metabolic Scaling

Under `use_energetics = true`, daily somatic energy reserve balance (wet-mass-equivalent g) integrates assimilated Holling Type II foraging [@Holling1959] minus Kleiber allometric basal maintenance [@Kleiber1932; @Foyle1989; @Thompson1990; @Kooijman2010]:

$$\frac{dE_i}{dt} = \eta_{\text{assim}}(1 - \text{SDA})\, I_i(W_i, F, T) - C_{\text{maint}}(W_i, T)$$

$$I_i(W_i, F, T) = \min\!\left(R_{\text{intake}}\,\frac{F(x, y)}{F(x, y) + K_F}\, W_i^{0.75}\,\exp\!\left[-\frac{(T - T_{\text{opt,met}})^2}{2\sigma_{T,\text{met}}^2}\right],\; \frac{F(x, y)}{\Delta t}\right)$$

$$C_{\text{maint}}(W_i, T) = R_{\text{meta}}\, W_i^{0.75}\, r(T)$$

where $\eta_{\text{assim}} = 0.75$ is gross assimilation efficiency (dimensionless), $\text{SDA} = 0.15$ is specific dynamic action (dimensionless), $R_{\text{intake}} = 0.05\text{ g}^{0.25}\,\text{d}^{-1}$ is the maximum intake coefficient, $K_F = 2.0$ is half-saturation food density (in the same forage units as $F$), $T_{\text{opt,met}} = 3.0^\circ\text{C}$ and $\sigma_{T,\text{met}} = 2.5^\circ\text{C}$ define the Gaussian foraging thermal envelope, and $R_{\text{meta}} = 0.01\text{ g}^{0.25}\,\text{d}^{-1}$ is the basal metabolic coefficient at $T_{\text{ref}} = 3.0^\circ\text{C}$. Sustained negative energy balance ($E_i < 0$) activates both behavioral lethargy and starvation mortality.

## 3.6 Molting Phenology and Skip-Molting

Ecdysis eligibility requires satisfying a composite physiological and seasonal gate:

$$\Phi_{\text{molt}} = (\neg m_i) \land (t - t_{\text{molt}, i} \ge \Delta t_{\min}(\iota_i)) \land (\text{DD}_i \ge \text{DD}_{\text{req}}(\iota_i)) \land \Psi_{\text{season}}(\iota_i, t) \land \left(E_i \ge \max(E_{\text{floor}}, E_{\text{slope}} CW_i)\right)$$

where $E_{\text{floor}} = 2.0\text{ g}$, $E_{\text{slope}} = 0.03\text{ g mm}^{-1}$, and the seasonal gate $\Psi_{\text{season}}$ restricts stages $\iota_i \ge 13$ to days 15 to 140 of the calendar year. Failure to satisfy degree-day or energetic thresholds before day 140 induces an annual skip-molt. Above $T_{\text{onset}} = 10.0^\circ\text{C}$, thermal inhibition attenuates ecdysis via $\Phi_{\text{therm}}(T) = \max(0, 1 - ((T - T_{\text{onset}}) / \sigma_{\text{inh}})^2)$ with $\sigma_{\text{inh}} = 3.0^\circ\text{C}$. When $\Phi_{\text{molt}}$ holds, the daily molt probability is:

$$p_{\text{molt}} = 1 - \exp(-\lambda_{\text{molt}} \Delta t), \qquad \lambda_{\text{molt}} = 0.15 \cdot \min\!\left(\frac{\text{DD}_i}{\text{DD}_{\text{req}}},\; 3.0\right)\cdot \Phi_{\text{therm}}(T)$$

## 3.7 Reproduction, Spermathecal Buffering, and Embryogenesis

During the spring mating window ($\text{DOY} \in [30, 120]$), mature non-ovigerous females search for mature males within `mating_search_radius = 5` cells. Candidate males carrying sufficient energy to pay `mating_energy_cost = 8.0 g` (wet-mass-equivalent reserve) compete size-assortatively with selection weights proportional to $CW^2$ (`mating_size_weight_exponent = 2.0`) [@Rondeau2001]. Successful copulation charges the female spermatheca to $S_i = 3$ clutches for legal-sized sires ($CW \ge 95\text{ mm}$) or $S_i = 2$ clutches for sublegal sires. When `use_spermatheca = true`, females with $S_i \ge 1$ extrude and fertilize broods autonomously in subsequent years even in the absence of males, decrementing $S_i$ by one per clutch [@SainteMarie1997; @SainteMarie2002].

Brood fecundity (egg count, bounded below by `minimum_clutch_size = 1000`) follows empirical log-linear allometries differentiated by reproductive parity inferred from post-terminal shell age ($\tau_{\text{shell}} \le 2.0\text{ yr}$ primiparous; $> 2.0\text{ yr}$ multiparous) [@SainteMarie1993]:

$$\log_{10}(\text{Fecundity}) = a_p + b_p \log_{10}(CW) + \epsilon_p, \qquad \epsilon_p \sim \mathcal{N}(0, \sigma_p^2)$$

with primiparous coefficients $(a_1 = -0.7229,\; b_1 = 2.94,\; \sigma_1 = 0.090)$ and multiparous coefficients $(a_2 = 0.0158,\; b_2 = 2.5811,\; \sigma_2 = 0.145)$. Multiparous females older than $\tau_{\text{shell}} = 3.0\text{ yr}$ incur cuticular senescence discounting of $\max(0.60,\; 1 - 0.08(\tau_{\text{shell}} - 3.0))$.

Embryonic incubation span and spring larval emergence timing depend on local annual-mean bottom temperature $\bar{T}_{\text{bed}}$ through the Arrhenius rate $r(\bar{T}_{\text{bed}})$ [@Webb2007; @Kuhn2011]:

$$\tau_{\text{mat}} = \frac{365.0}{r(\bar{T}_{\text{bed}})}, \qquad p_{\text{biennial}} = \text{clamp}\!\left(\frac{\tau_{\text{mat}} - 365.0}{100.0},\; 0,\; 1\right)$$

producing annual (1-year) brooding at $\bar{T}_{\text{bed}} \ge 3.0^\circ\text{C}$ and transitioning smoothly to biennial (2-year) brooding in sub-zero bottom waters ($\bar{T}_{\text{bed}} \le 0.0^\circ\text{C}$). Within-year hatch day is sampled via inverse-CDF from a truncated Normal distribution over the Jan 1 to Apr 30 spring window ($\text{DOY} \in [1, 120]$) with modal day $\mu_{\text{doy}} = \text{clamp}(60.0 / r(\bar{T}_{\text{bed}}),\; 11.0,\; 110.0)$ and dispersion $\sigma_{\text{hatch}} = 20.0\text{ d}$. Upon reaching $t_{\text{hatch}, i}$, extruded eggs enter the pelagic compartment as a stage 1 `AggregateGroup`, and the female immediately becomes eligible for post-hatch re-extrusion (`just_hatched`, within $2\Delta t$ of hatching) to reflect rapid spring re-extrusion in multiparous *C. opilio* even when hatching precedes day 30; because `sample_seasonal_hatch_day` always adds 1 or 2 calendar years to the current year, successive broods remain strictly separated by at least one annual cycle.

## 3.8 Cuticular Condition, Competing-Risks Mortality, and Crowding Feedback

Carapace condition $CC \in \{1, 2, 3, 4, 5\}$ maps elapsed post-molt shell age against breakpoints `[30.0, 365.0, 730.0, 1277.5]` days. Individual daily natural mortality combines seven independent hazard components under a competing-risks formulation capped at `hazard_cap = 1.0`:

$$H_{\text{total}} = h_{\text{base}} \cdot \phi_{\text{crowd}} + h_{\text{pred}}(CW) + h_{\text{soft}}(\Delta t_{\text{molt}}) + h_{\text{starve}}(E, W) + h_{\text{thermal}}(T) + h_{\text{senescence}}(\tau) + h_{\text{cannibal}}$$

$$P_{\text{mort}} = 1 - \exp(-H_{\text{total}}\Delta t), \qquad P_k = P_{\text{mort}} \cdot \frac{h_k}{H_{\text{total}}}$$

so that each death is attributed categorically via a single random draw (`sample_mortality_cause`) with probability $h_k / H_{\text{total}}$ (renormalized if `hazard_cap` binds), yielding unbiased integer cause counts in expectation:

- **Stage-specific baseline hazard** ($h_{\text{base}}$): Annual rates declining from $0.35\text{ yr}^{-1}$ (stages 0 to 3) to $0.15\text{ yr}^{-1}$ (stages 4 to 7), $0.08\text{ yr}^{-1}$ (stages 8 to 19), and $0.06\text{ yr}^{-1}$ (stage 20), modulated by individual mortality quantile ($\sigma = 0.25$) and multiplied by crowding feedback $\phi_{\text{crowd}} = \max(\phi_{\text{global}}, \phi_{\text{local}})$ for empirically measured stages ($\iota \ge 11$ or mature). Local crowding $\phi_{\text{local}} = 1 + (D_{\text{local}} / K_{\text{den}} - 1)^2$ (for $D_{\text{local}} > K_{\text{den}}$, continuous at $D_{\text{local}} = K_{\text{den}}$) is evaluated in $O(N)$ time by binning measured crabs into coarse $B \times B$ tiles ($B = \text{round}(\min(N_x, N_y) / 5)$ by default) and applying $C^0$ bilinear interpolation across tile centers.
- **Size-attenuated predation**: $h_{\text{pred}} = (0.05 / 365)\exp(-0.03 \max(0, CW - 5.0))$.
- **Soft-shell post-molt vulnerability**: $h_{\text{soft}} = (0.12 / 365)\exp(-\Delta t_{\text{molt}} / 15.0)$ for $\Delta t_{\text{molt}} \le 30\text{ d}$, and $0$ otherwise.
- **Starvation**: $h_{\text{starve}} = (0.20 / 365)(1 - \exp(E / E_{\text{crit}}))$ for $E < 0$, with $E_{\text{crit}} = \max(0.5\text{ g},\; 0.05 W)$ (matching the $0.5\text{ g}$ numerical floor in `src/organism_dynamics.jl`), and $0$ otherwise.
- **Thermal stress**: $h_{\text{thermal}} = k_{\text{therm}}(T - 8.0)^{1.5}$ for $T > 8.0^\circ\text{C}$ (where $k_{\text{therm}} = (0.05 / 365)\text{ d}^{-1}\,^\circ\text{C}^{-1.5}$), and $0$ otherwise.
- **Adult senescence**: Restricted strictly to terminally molted adults ($m_i = 1$) using unfloored post-terminal shell age $\tau$: $h_{\text{senescence}} = (0.05 / 365)\exp(0.80(\tau - 3.0))$ for $\tau > 3.0\text{ yr}$.
- **Juvenile cannibalism**: Toggleable (`use_cannibalism = false` by default) encounter hazard for small juveniles ($CW < 35.0\text{ mm}$) scaling with local conspecific density up to a $2\times$ cap.

## 3.9 Spatial Movement and Directed Habitat Taxis

Movement step radius is derived from maximum annual displacement (`max_move_m_per_year = 7300.0` m/yr) and cell resolution $\Delta x$. Energy-depleted agents ($E_i \le 0$) remain stationary with probability `energy_deficit_removal_probability = 0.75`. Under `use_directed_movement = false`, mobile agents execute a uniform random walk restricted to marine cells ($z \ge 20\text{ m}$ and $H > 0$).

Under directed habitat taxis (`use_directed_movement = true`), each candidate cell $\mathbf{p}' = (x', y')$ within the movement neighborhood is scored by a multiplicative suitability utility combining habitat suitability $H$, Gaussian thermal preference ($T_{\text{opt,hab}} = 2.5^\circ\text{C}$, $\sigma_{T,\text{hab}} = 1.5^\circ\text{C}$), hyperbolic forage saturation, local crowding repulsion, and a gradient escape bias when the current tile exceeds $K_{\text{den}}$:

$$U(\mathbf{p}') = H(\mathbf{p}') \cdot \exp\!\left[-\frac{(T(\mathbf{p}') - T_{\text{opt,hab}})^2}{2\sigma_{T,\text{hab}}^2}\right] \cdot \left(1 + \omega_F \frac{F(\mathbf{p}')}{F(\mathbf{p}') + K_F}\right) \cdot s_{\text{crowd}}(\mathbf{p}') \cdot b_{\text{escape}}(\mathbf{p}')$$

for marine cells satisfying $z(\mathbf{p}') \ge 20\text{ m}$, $H(\mathbf{p}') > 0$, and $T(\mathbf{p}') < 10.0^\circ\text{C}$ (and $U = 0$ otherwise), where $\omega_F = 0.5$ and $s_{\text{crowd}} = [1 + (r_{\text{crowd}} - 1)^2]^{-1}$ for $r_{\text{crowd}} > 1$. Destination cells are sampled via softmax selection $P(\mathbf{p}') \propto \exp((U(\mathbf{p}') - U_{\max}) / \tau)$ with temperature $\tau = 0.5$. When all local neighbors are inhospitable ($U_{\max} = 0$), the agent probes 8 compass directions at extended radii ($5\%$ and $15\%$ of grid extent) to orient escape toward hospitable benthic habitat.

## 3.10 Commercial Exploitation and Macro-Ecological Model Estimation

During the fishing season ($\text{DOY} \in [90, 150]$), legal-sized males ($CW \ge 95.0\text{ mm}$, reflecting size-based fisheries regulation) outside the leftmost marine protected area (MPA) no-take column fraction (`no_take_proportion`) experience logistic trap selectivity ($S_{50} = 95.0\text{ mm}$, $\sigma_S = 5.0\text{ mm}$):

$$S_{\text{trap}}(CW) = \frac{1}{1 + \exp(-(CW - S_{50}) / \sigma_S)}$$

with step capture probability computed via two explicit modes: when `fishing_harvest_rate_annual` ($H_{\text{ann}} > 0$) is active (used in Section 5.2), $H_{\text{ann}}$ is converted to an instantaneous daily fishing mortality $F_{\text{daily}} = -\ln(1 - H_{\text{ann}}) / D_{\text{season}}$ across the $D_{\text{season}} = 61\text{ d}$ inclusive season (DOY 90 to 150) and $p_{\text{step}} = 1 - \exp(-F_{\text{daily}} S_{\text{trap}}(CW)\,\Delta t)$; when `fishing_harvest_rate_annual == 0`, the discrete daily capture probability scales as $p_{\text{step}} = 1 - (1 - p_{\text{daily}} S_{\text{trap}}(CW))^{\Delta t}$. Note that because $S_{\text{trap}}(95\text{ mm}) = 0.50$, nominal `fishing_harvest_rate_annual` values represent *fully selected* ($S_{\text{trap}} \to 1$) annual harvest rates (for example, at `H_ann = 0.60`, a legal crab at $95\text{ mm}$ experiences $1 - (1 - 0.60)^{0.5} = 36.8\%$ seasonal removal). Two optional harvest gates in `[fishery]` allow modeling operational selectivity practices: `require_mature_harvest = true` restricts retention to morphometrically mature males (representing fisher high-grading for meat yield), and `min_harvest_shell_condition` (e.g., $\ge 2$) excludes newly molted soft-shell males.

To evaluate operational assessment estimators against known individual-level ground truth, `TethysBio` extracts annual survey-snapshot series (default `snapshot_day = 274.0`, ~1 September) and fits four macro-ecological model classes:

- **Stock-recruitment models**: Non-linear Beverton-Holt ($R = \alpha S / (1 + \beta S)$) [@Beverton1957] and Ricker ($R = \alpha S e^{-\beta S}$) [@Ricker1954] regressions with AIC model selection.
- **Schaefer surplus production** [@Schaefer1954]: $N_{t+1} = N_t + r N_t (1 - N_t / K) - C_t$, estimated by `fit_schaefer` on abundance (or biomass) series by minimizing log-scale (pointwise-relative) process error so low- and high-abundance years receive equal proportional weight, reporting $r$, $K$, $\text{MSY}$, $N_{\text{MSY}}$, $U_{\text{MSY}}$, $R^2$, RMSE, and AIC.
- **Deriso-Schnute delay-difference** [@Deriso1980; @Schnute1985]: $N_{t+1} = s (N_t - C_t) + R_{t+1}$, estimating survival $s$, natural mortality $M$, and recruitment dynamics.
- **Generalized Leslie / Lefkovitch stage-transition matrix** [@Leslie1945; @Lefkovitch1965; @Caswell2001]: $\mathbf{n}_{t+1} = \mathbf{A}\mathbf{n}_t - \mathbf{C}_t$ across pooled juvenile and sex-specific benthic stages, computing dominant eigenvalue $\lambda_1$, intrinsic growth rate $r = \ln \lambda_1$, damping ratio $\rho_d = \lambda_1 / |\lambda_2| \ge 1$, stable stage distribution $\mathbf{w}$, reproductive value vector $\mathbf{v}$, and elasticity matrix $\mathbf{E}$.

Retrospective consistency is quantified by sequential terminal-year peeling and Mohn's $\rho$ [@Mohn1999; @HurtadoFerro2015]:

$$\rho = \frac{1}{P}\sum_{p=1}^P \frac{B_{T-p,\;\text{peel } p} - B_{T-p,\;\text{ref}}}{B_{T-p,\;\text{ref}}}$$

benchmarked against the operational stability criterion $|\rho| \le 0.20$. Multi-attribute biological fidelity is scored by `evaluate_population_criteria` across five thresholds: persistence ($N \ge 1$), non-explosion ($N \le 3K$), fractional mean-size drift ($\le 0.20$), empirical maturity ogive RMSE ($\le 0.35$), and stage-mean growth schedule RMSE ($\le 15.0\text{ mm}$).

---

# 4. Software Implementation, Workflows, and Performance

## 4.1 Package Organization and Execution Interfaces

`TethysBio` is structured as a self-contained Julia package with no external database dependencies; all assimilated environmental fields, simulation results, and diagnostic figures remain project-local under `data/`, `outputs/`, and `scratch/` (paths escaping the repository root are rejected):

- **Core types and biology** (`src/types.jl`, `src/species.jl`, `src/organism_dynamics.jl`): Abstract dispatch interface, `Organism` and `AggregateGroup` structs, eleven nested parameter structs in `IBMParameters`, bioenergetics, ecdysis, mortality, and cohort stepping.
- **Simulation engine and stepping** (`src/simulation.jl`, `src/simulation_step.jl`): `ModelProperties{B<:SpeciesBehavior}`, initialization, $B \times B$ crowding tiles, habitat taxis, `agent_step!`, `model_step!`, and `run_simulation`.
- **Environmental assimilation** (`src/environmental_io.jl`, `src/assimilation.jl`, `src/hsi.jl`): Local Parquet and Zarr loaders for ETOPO 2022 / `nwa_bathymetry` bathymetry, WOA23 monthly hydrography, coastline geometries, and habitat suitability cubes.
- **Analytical and macro-modeling layer** (`src/analysis.jl`, `src/analysis_io.jl`, `src/analysis_surplus.jl`, `src/analysis_leslie_criteria.jl`, `src/analysis_empirical.jl`): KDE stage proportions, IRLS logistic ogives, Zstd-compressed Parquet persistence (`annual_production.parquet`, `run_metadata.parquet`), surplus production, delay-difference, Generalized Leslie matrices, Mohn's $\rho$, and empirical covariance sampling.
- **Visualization, CLI, and interactive dashboards** (`src/cli.jl`, `src/visualization.jl`, `src/visualization_panels.jl`, `src/web_dashboard.jl`, `src/dashboard_shared.jl`, `src/dashboard_widgets.jl`, `src/dashboard_plots.jl`): CairoMakie diagnostic figures and `.mp4` animations, and a synchronized Bonito web dashboard supporting live parameter steering and MPA exclusion editing. The former interactive research workflow is available as a non-interactive script, `scripts/research_workflow.jl`.

Configuration resolves hierarchically across four layers: struct defaults in `src/types.jl`, the baseline file `configs/default.toml`, the species calibration and operating scale `configs/snowcrab.toml` (which writes out all 282 declared parameters), and exact-name command-line flags via `scripts/organism_ibm.jl`. Multi-parameter calibration and sensitivity sweeps are orchestrated by `scripts/organism_orchestrator.jl`, and post-hoc macro-model fitting with retrospective peeling is invoked via `scripts/fit_macro_models.jl`.

## 4.2 Computational Performance and Scaling Benchmarks

Bitstype agent fields allow compact memory layouts, while targeted algorithmic optimizations eliminate primary per-step bottlenecks:

- **Developmental-quantum cohort merging**: Merging `AggregateGroup` instances sharing `(stage, cell_x, cell_y, dd_bin)` prevented geometric group proliferation (reducing a 500-day run from $1135$ fragmented groups across six stages to $12$ groups and cutting cohort stepping time from $143\text{ ms/day}$ to $0.3\text{ ms/day}$).
- **Allocation-free environmental updates**: The temperature field is a deterministic seasonal fill and allocates nothing. An earlier in-place `randn!` Gaussian draw was removed when the stochastic thermal noise was replaced by deterministic drivers. Food replenishment is an exact exponential relaxation.
- **Per-step hoisting and caching**: Global density multipliers, `model.params` lookups, cell temperature reads, calendar day of year, fishery season flags, and legal-size thresholds are resolved once per step rather than per agent; `IBMParameters` property lookup uses a single dictionary dispatch; cannibalism neighborhood queries are gated on `use_cannibalism`.

Median per-day execution costs from a three-replicate benchmark of 1,500 organisms (warm-up excluded, benchmarked 2026-10-23; replicate spread $\approx \pm 25\%$) demonstrate linear-to-sublinear scaling across lattice sizes (Table 3).

| Grid Resolution (cells) | Bare Dynamics (ms/day) | With Default CLI Observations (ms/day) |
| :--- | :---: | :---: |
| $30 \times 30$ | 22.6 | 20.9 |
| $100 \times 100$ | 36.5 | 28.5 |
| $200 \times 200$ | 30.7 | 29.3 |
| $1000 \times 1000$ | 40.3 | 49.9 |

Table 3: Median per-day execution cost across spatial grid resolutions (3 replicates, 1,500 organisms, warm-up excluded).

Two competing cost drivers govern scaling: environmental field updates scale proportionally with total cell count ($N_x N_y$), whereas individual neighborhood queries scale with local cell occupancy, which is highest on compact grids. For the shipped $1000 \times 1000$ snow crab configuration ($1\text{ km}^2$ survey stratum), bare dynamics execute at a median of $40.3\text{ ms/day}$ (Table 3; ~29 s for a 730-day two-year run, or ~36 s with full per-step observation columns; specifying a sampling interval `when` reduces observation overhead for multi-decadal projections).

## 4.3 Stability Invariants

Two analytical invariants govern numerical stability. First, benthic carrying capacity $K$ must strictly exceed initial seeded abundance $N_0$; otherwise the crowding multiplier $1 + (N / K)^2$ immediately inflates mortality hazards and induces artificial day-one extinction (the model constructor checks this invariant and warns on violation). Second, asymptotic size ceilings ($L_{\infty,\text{male}}$, $L_{\infty,\text{female}}$) coupled with the saturating stage-bound curve prevent unbounded exponential compounding across successive molts where empirical Hiatt slopes slightly exceed unity.

---

# 5. Verification, Audit, and Simulation Experiments

## 5.1 Automated Verification and Codebase Audit

Model correctness is enforced by a modular test suite (`test/runtests.jl`) partitioned into seven segments: `biology` (allometric growth, maturity ogives, fecundity, competing-risks mortality), `habitat` (HSI cubes, environmental assimilation), `macro` (stock-recruitment, Schaefer, delay-difference, Generalized Leslie matrices, Mohn's $\rho$), `config` (bidirectional TOML-struct parity across all 282 parameters), `simulation` (agent stepping, bioenergetics, cohort individuation, seed reproducibility), `html` (web dashboard and MPA state), and `vis` (CairoMakie figures and GUI state).

A comprehensive logic and consistency audit conducted in October 2026 identified 3 critical, 22 major, and 31 minor integration defects concentrated at the `Agents.jl` boundary, configuration plumbing, and statistical layer (including non-periodic `GridSpace` enforcement, fishery property accessors, step-order harmonization, cohort vector indexing, legacy CLI aliases, and Parquet schema parity). Most findings were resolved in `src/` and `configs/` and locked under regression tests; a December 2026 re-sweep noted that two minor documentation/CLI items remained open (legacy temperature aliases and one unguarded `R_max` label), neither of which affects the equations or simulation outputs reported below.

## 5.2 Replicated 36-Year Multi-Stressor Contrast Experiment

To contrast thermal variability, spatial habitat stochasticity, bottom warming, predation mortality, and male-only commercial harvest against an unexploited baseline, eight scenarios (Table 4) were executed across $n = 5$ independent RNG seeds (`1234`, `2345`, `3456`, `4567`, `5678`; $40$ runs total) for $36$ years ($13{,}140$ daily steps) via `scripts/run_stressor_experiment.jl`. Each simulation operates on a closed $1\text{ km} \times 1\text{ km}$ physical domain ($80 \times 80$ grid, `unit_meters = 12.5 m`, soft crowding scale $K = 600$ individuals, `no_take_proportion = 0.0`) initialized with $250$ benthic individuals plus a balanced multi-instar pre-individuation cohort pipeline (`initial_aggregate_cohort = [0, 2000, 1200, 800, 600, 450, 350, 280, 220, 180, 150, 120]`, spanning stages 1 to 11; stage 0 represents brooded eggs and stage 1 represents pelagic Zoea I larvae). All replicate time series, aggregated summaries, and the experiment manifest are archived in `../lakehouse/TethysBio/experiments/stressor_contrast_36yr/` (`experiment_timeseries.csv`, `experiment_summary.csv`, `experiment_manifest.toml`).

Four structural design constraints bound the interpretation of this sensitivity experiment. First, because `use_geodata = false` supplies a single vertically uniform temperature field, the baseline regime was centered at $4.5 \pm 1.5^\circ\text{C}$ ($3.0$ to $6.0^\circ\text{C}$), above both the calibrated benthic metabolic optimum ($3.0^\circ\text{C}$) and the Cold Intermediate Layer ($< 4^\circ\text{C}$). An unarchived exploratory check at $2.5 \pm 1.5^\circ\text{C}$ arrested pelagic degree-day accumulation beyond the hardcoded 84-day over-age hazard threshold and collapsed recruitment to $79$ total recruits over 36 years, demonstrating why coupling external vertically stratified ocean models (`TethysFlow` and `TethysDrift`) is required to decouple warm surface larvae from cold benthic adults. Second, $K = 600$ acts as a soft quadratic mortality scale ($1 + (N/K)^2$) rather than a hard equilibrium ceiling: persistent runs stabilize around $1{,}408$ to $1{,}434$ benthic individuals ($\approx 2.4\,K$). Third, because `food_max` ($10.0\text{ g cell}^{-1}$) is parameterized per cell, coarsening $1000 \times 1000$ to $80 \times 80$ reduces total domain forage capacity by $12.5^2 = 156.25\times$ while $K$ scales by $10\times$ (Section 6.3). Fourth, nominal harvest rates ($20\%$, $40\%$, $60\%$) are *fully selected* ($S_{\text{trap}} \to 1$) annual rates (at legal minimum size $95\text{ mm}$, $S_{\text{trap}} = 0.50$), and all scenarios use `no_take_proportion = 0.0`, so spatial MPA performance is not evaluated empirically here.

| Scenario (`id`) | Thermal regime (`offset +/- amp`, $^\circ$C) | Habitat SD / mult | `rate_predation` (yr$^{-1}$) | Annual harvest rate ($S_{\text{trap}}=1$) |
| :--- | :--- | :--- | :--- | :--- |
| **Base** (`base`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.10$ / $1.0$ | $0.05$ | $0.00$ |
| **Thermal variability** (`thermal_var`) | $4.5 \pm 4.5$ ($0.0$ to $9.0$) | $0.10$ / $1.0$ | $0.05$ | $0.00$ |
| **Habitat variability** (`habitat_var`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.25$ / $2.0$ | $0.05$ | $0.00$ |
| **Bottom warming** (`warming`) | $7.0 \pm 1.5$ ($5.5$ to $8.5$) | $0.10$ / $1.0$ | $0.05$ | $0.00$ |
| **High predation** (`predation`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.10$ / $1.0$ | $0.25$ ($5\times$) | $0.00$ |
| **Fishing 20%** (`fishing_20`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.10$ / $1.0$ | $0.05$ | $0.20$ |
| **Fishing 40%** (`fishing_40`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.10$ / $1.0$ | $0.05$ | $0.40$ |
| **Fishing 60%** (`fishing_60`) | $4.5 \pm 1.5$ ($3.0$ to $6.0$) | $0.10$ / $1.0$ | $0.05$ | $0.60$ |

Table 4: Parameter specification of the eight 36-year multi-stressor contrast scenarios ($n = 5$ independent RNG seeds per scenario, `no_take_proportion = 0.0`, soft $K = 600$).

Ensemble abundance metrics averaged over the final decade (years 27 to 36, mean $\pm$ 1 SD across $n = 5$ replicates) and cumulative 36-year totals resolve distinct demographic signatures for each stressor (Table 5):

| Scenario | Benthic mean $\pm$ SD (% vs Base) | Mature F mean $\pm$ SD | Mature M mean $\pm$ SD | Legal M mean $\pm$ SD (% vs Base) | Cum. catch (kg) | Total deaths (mean) | Starv. / Therm. / Pred. / Fish. share (%) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Base** | 1,433.5 $\pm$ 24.1 (0.0%) | 386.9 $\pm$ 5.7 | 235.8 $\pm$ 5.8 | 480.0 $\pm$ 8.6 (0.0%) | 0.0 | 23,295.6 | 2.4 / 0.0 / 0.7 / 0.0 |
| **Thermal var.** | 179.3 $\pm$ 163.9 (-87.5%) | 61.3 $\pm$ 56.7 | 6.2 $\pm$ 5.2 | 34.4 $\pm$ 28.1 (-92.8%) | 0.0 | 28,110.4 | 14.0 / 0.8 / 0.4 / 0.0 |
| **Habitat var.** | 1,421.3 $\pm$ 21.5 (-0.9%) | 392.0 $\pm$ 5.0 | 228.1 $\pm$ 5.8 | 472.4 $\pm$ 3.7 (-1.6%) | 0.0 | 22,765.2 | 3.3 / 0.0 / 0.7 / 0.0 |
| **Warming +2.5 C** | 1.2 $\pm$ 0.7 (-99.9%) | 0.0 $\pm$ 0.0 | 0.0 $\pm$ 0.0 | 0.2 $\pm$ 0.2 (-100.0%) | 0.0 | 6,528.4 | 21.4 / 0.4 / 0.6 / 0.0 |
| **Predation 5x** | 1,408.4 $\pm$ 10.9 (-1.8%) | 373.4 $\pm$ 5.4 | 237.3 $\pm$ 6.4 | 480.4 $\pm$ 3.8 (+0.1%) | 0.0 | 21,878.6 | 2.5 / 0.0 / 3.4 / 0.0 |
| **Fishing 20%** | 1,430.0 $\pm$ 18.9 (-0.2%) | 408.4 $\pm$ 4.1 | 195.7 $\pm$ 3.8 | 432.0 $\pm$ 7.9 (-10.0%) | 863.1 | 24,270.2 | 1.7 / 0.0 / 0.7 / 7.0 |
| **Fishing 40%** | 1,427.3 $\pm$ 28.8 (-0.4%) | 433.3 $\pm$ 7.6 | 153.1 $\pm$ 6.8 | 380.4 $\pm$ 8.5 (-20.8%) | 1,458.1 | 25,479.0 | 1.3 / 0.0 / 0.6 / 11.8 |
| **Fishing 60%** | 1,411.6 $\pm$ 18.6 (-1.5%) | 452.3 $\pm$ 2.7 | 125.1 $\pm$ 5.1 | 340.1 $\pm$ 9.0 (-29.2%) | 1,917.3 | 26,126.0 | 0.9 / 0.0 / 0.6 / 15.8 |

Table 5: Years 27 to 36 mean abundance ($\pm$ 1 SD, $n = 5$ seeds), cumulative 36-year catch biomass, mean total deaths, and cause-specific mortality shares across all eight scenarios (`experiment_summary.csv`). The remaining $77.6\%$ to $96.9\%$ of deaths in each scenario comprise baseline crowding mortality, soft-shell vulnerability, and adult senescence (shown in full in Figure 2B).

![36-year ensemble trajectories across the eight multi-stressor contrast scenarios ($n = 5$ seeds, mean $\pm$ 1 SD shaded ribbons, `no_take_proportion = 0.0`, soft $K = 600$): (A) total benthic organisms, (B) legal-sized males ($CW \ge 95\text{ mm}$), (C) mature females, and (D) cumulative commercial catch biomass (kg).](media/fig_stressor_trajectories.png){width=100%}

![End-state abundance contrast (years 27 to 36 mean $\pm$ 1 SD, % change relative to Base with `% SD = 100 * SD / mean(Base)`) and cumulative mortality attribution (years 1 to 36 mean share of total deaths across all seven natural and fishery causes) across all eight scenarios.](media/fig_stressor_summary.png){width=100%}

Five findings emerge from the replicated ensemble (Figures 1 and 2):

- **Thermal variance, not spatial habitat noise, drives the variability collapse**: Separating the two variability factors reveals a sharp contrast. Elevating spatial habitat stochasticity alone (`habitat_var`) reduces mean benthic abundance by only $-0.9\% \pm 1.5\%$ and legal males by $-1.6\% \pm 0.8\%$ relative to Base (overlapping Base within 1 to 2 SD across the $n = 5$ replicates). By contrast, tripling seasonal thermal amplitude (`thermal_var`, $0.0$ to $9.0^\circ\text{C}$) at the exact same annual mean temperature ($4.5^\circ\text{C}$) collapses benthic abundance by $-87.5\% \pm 11.4\%$ ($179.3 \pm 163.9$), legal males by $-92.8\% \pm 5.8\%$ ($34.4 \pm 28.1$), and mature males by $-97.4\%$ ($6.2 \pm 5.2$), while driving starvation mortality to $14.0\%$ of total deaths ($3{,}932.8$ mean deaths vs. $562.6$ in Base) plus $211.4$ thermal-stress deaths ($0.8\%$).
- **Sustained bottom warming ($+2.5^\circ\text{C}$) induces consistent metabolic extinction**: Raising mean temperature from $4.5$ to $7.0^\circ\text{C}$ ($5.5$ to $8.5^\circ\text{C}$ seasonal range) generates an early transient peak at year 7 as the initial multi-instar pipeline accelerates synchronously through degree-day gates, followed by monotonic decline to $1.2 \pm 0.7$ individuals across years 27 to 36 ($-99.9\%$ in all five replicates; $0$ individuals by year 36). Starvation accounts for $21.4\%$ of total deaths ($1{,}394.8 / 6{,}528.4$) alongside $28.2$ thermal deaths ($0.4\%$). Because the baseline sits above the $3.0^\circ\text{C}$ benthic optimum, this trajectory specifically demonstrates metabolic failure under warm-temperate-to-lethal conditions rather than a direct quantitative analog of Cold Intermediate Layer warming.
- **High predation ($5\times$) is strongly buffered by size refugia**: Quintupling `rate_predation` ($0.05$ to $0.25\text{ yr}^{-1}$) increases mean predation deaths by $4.8\times$ ($747.8$ vs. $156.2$, $3.4\%$ vs. $0.7\%$ of total deaths), yet changes final-decade benthic abundance by only $-1.8\% \pm 0.8\%$ and legal males by $+0.1\% \pm 0.8\%$ relative to Base. Size-dependent decay (`predation_size_decay = 0.03 mm^-1`) shields larger juveniles and adults once they clear the small-body bottleneck.
- **Male-only harvesting produces strong reproductive skew despite stable total abundance**: Cumulative 36-year catch scales tightly across replicates from $863.1\text{ kg}$ ($20\%$) to $1{,}458.1\text{ kg}$ ($40\%$) and $1{,}917.3\text{ kg}$ ($60\%$), while fishery share of total deaths rises from $7.0\%$ ($1{,}701.6 / 24{,}270.2$) to $11.8\%$ ($3{,}015.4 / 25{,}479.0$) and $15.8\%$ ($4{,}135.8 / 26{,}126.0$). Total benthic abundance stays within $-0.2\%$ to $-1.5\%$ of Base across all three harvest rates, yet legal males fall by $-10.0\%$, $-20.8\%$, and $-29.2\%$, mature males drop by $-17.0\%$, $-35.1\%$, and $-46.9\%$ ($125.1 \pm 5.1$ at $60\%$), and mature females increase by $+16.9\%$ ($452.3 \pm 2.7$ vs. $386.9 \pm 5.7$) via reduced crowding and starvation ($247.8$ vs. $562.6$ deaths).
- **Optimistic upper bound on high-harvest resilience**: In `fishing_60`, the sex ratio among mature adults reaches $3.6{:}1$ (females to males), and in `thermal_var` it reaches $9.9{:}1$. Because `TethysBio` does not enforce per-male sperm exhaustion limits and does not deduct female ovarian investment from somatic reserves, the apparent stability of egg production ($1.12 \times 10^9$ in `fishing_60` vs. $9.89 \times 10^8$ in Base, even with multiparous shell-age senescence active) should be interpreted as an optimistic upper bound rather than evidence that $60\%$ fully selected annual male-only exploitation carries low reproductive risk.

---

# 6. Discussion: Implications, Assumptions, and Weaknesses

## 6.1 Ecological, Stock Assessment, and Management Implications

Coupling individual-level eco-physiology directly to macro-ecological estimators yields four practical implications for crustacean ecology and fisheries science:

- **Asymmetric resilience under climate and harvest forcing**: The snow crab life history exhibits two contrasting dynamical regimes. Multi-annual spermathecal sperm storage provides short-term reproductive inertia against episodic male-only fishing pressure, decoupling annual egg production from temporary dips in mature male abundance [@SainteMarie2002]. Conversely, the intersection of a unimodal foraging thermal envelope ($T_{\text{opt,met}} = 3.0^\circ\text{C}$) with monotonically rising Boltzmann-Arrhenius maintenance costs ($E_a = 0.55\text{ eV}$) creates a sharp energetic cliff under bottom-water warming [@Foyle1989; @Szuwalski2021; @Szuwalski2023]. Because ecdysis requires both degree-days and positive somatic reserves, warm anomalies can simultaneously accelerate starvation mortality and shrink post-molt growth increments, amplifying population declines when habitat compression raises local density.
- **Structural origins of retrospective bias in stock assessments**: Lumped-biomass surplus production models assume continuous growth, stationary carrying capacity, and negligible maturation lags. When fitted to survey snapshots generated by a discontinuous, terminal-molting population with six-to-eight-year recruitment lags, non-stationary changes in bottom temperature, skip-molting incidence, or $L_{50}(T)$ violate those assumptions and generate systematic directional Mohn's $\rho$ patterns [@Mohn1999; @HurtadoFerro2015]. Stage-structured (Generalized Leslie) and delay-difference estimators reduce structural bias under stationary conditions, yet they remain model-dependent macroscopic proxies whose estimated survival and recruitment parameters drift whenever underlying thermal forcing shifts.
- **Monitoring and harvest-control implications**: Because spermathecal reserves can mask incipient recruitment overfishing over two to three consecutive seasons, catch-rate or legal-male biomass indices alone provide a delayed signal of reproductive stress. Operational surveys and harvest control rules therefore benefit from pairing legal biomass with shell-condition composition, adolescent skip-molting fractions, and female clutch-fullness indicators [@DFO2020; @DFO2022]. Spatial no-take partitions (`no_take_proportion`) preserve local large-male refugia capable of depositing full three-clutch spermathecal stores, though net fishery yield depends on individual movement rates relative to reserve width.
- **Reproducible operating-model architecture**: Separating generic simulation mechanics from `SpeciesBehavior` dispatch, enforcing `Agents.Schedulers.Randomly()` seed reproducibility, and validating bidirectional TOML-struct parameter parity reduce silent implementation errors. This structure allows `TethysBio` to function as an auditable operating model for Management Strategy Evaluation (MSE) across contrasting crustacean life histories [@Punt2016].

## 6.2 Core Structural Assumptions

Every mechanistic model rests on explicit simplifying assumptions that separate model representations from physical states. Table 6 summarizes the primary biological and numerical assumptions embedded in `TethysBio` alongside their operational rationale.

| Domain | Structural Assumption | Operational Rationale |
| :--- | :--- | :--- |
| Spatial boundaries | Closed, non-periodic lattice (`periodic = false`); no external immigration or emigration | Prevents artificial wrap-around across MPA boundaries and enforces mass balance within a survey stratum |
| Pelagic transport | Larvae develop in local `AggregateGroup` cohorts near maternal hatch sites without 3D current advection | Keeps the package self-contained and tractable without external hydrodynamic velocity grids |
| Benthic forage | Local food renews via exact exponential relaxation ($r_F = 0.1\text{ d}^{-1}$, per-cell units $\text{g cell}^{-1}$) without explicit prey species dynamics | Captures local grazing depletion and recovery without parameterizing a full benthic food web |
| Thermal scaling | A single Boltzmann-Arrhenius activation energy ($E_a = 0.55\text{ eV}$) governs basal metabolism, degree-days, and embryogenesis | Provides a dimensionally consistent, smooth physiological clock across sub-zero CIL waters |
| Bioenergetic currency | Somatic energy reserves ($E$) are tracked in lumped wet-mass-equivalent grams rather than full DEB compartments | Allows direct wet-mass conservation ($\Delta W \le E_{\text{pre}}$) at ecdysis with minimal unidentifiable parameters |
| Cohort individuation | Stages 1 to 11 are undifferentiated aggregate cohorts merged in $25^\circ\text{C}\cdot\text{d}$ quanta; individuation occurs at stage 12 with a 1:1 sex split | Reduces runtime and memory by orders of magnitude while resolving individual dynamics before maturity and fishery recruitment |
| Density dependence | Crowding feedback $1 + (D/K)^2$ acts on empirically measured stages ($\iota \ge 11$ or mature) via coarse $B \times B$ tiles | Anchors carrying capacity to survey-observable benthic fractions in $O(N)$ per-step time |
| Reproduction | Mating occurs instantaneously within a fixed cell radius; spermathecal storage is tracked as discrete clutch counts ($S \in \{0, 1, 2, 3\}$) | Captures size-assortative male competition and multi-year sperm buffering without modeling individual sperm kinetics |
| Predation and genetics | Predation is a static size-attenuated background hazard (plus optional cannibalism); phenotypic trait quantiles $\mathbf{q}_i$ are fixed at individuation without heritability | Avoids speculative predator-abundance and genetic-variance parameterizations in single-species reference runs |

Table 6: Summary of core structural assumptions in `TethysBio` and their operational rationale.

## 6.3 Structural Weaknesses and Methodological Limitations

Evaluating the model critically reveals six structural weaknesses that bound its domain of validity and must be weighed when interpreting outputs:

- **Parameter identifiability and equifinality**: `IBMParameters` exposes 282 declared parameters across eleven sections. Although most species parameters are anchored to empirical Gulf of St. Lawrence and Scotian Shelf studies [@SainteMarie1993; @SainteMarie1995; @Hebert2002; @Ouellet2018], aggregate biomass trajectories can exhibit equifinality: multiple combinations of baseline mortality, predation decay, food renewal, and carrying capacity $K$ can yield comparable equilibrium biomass. Calibration against total biomass alone is therefore insufficient; parameter inference requires joint constraints from size-frequency distributions, maturity ogives, shell-condition ratios, and spatial density patterns.
- **Spatial scale mismatch and per-cell forage scaling**: The reference `configs/snowcrab.toml` domain ($1000 \times 1000$ cells at $\Delta x = 1\text{ m}$, i.e., $1\text{ km}^2$) resolves local crowding, mating search radii, and habitat taxis cleanly, yet cannot represent shelf-wide ontogenetic migrations (tens to hundreds of kilometres across bathymetric gradients) without coarsening cell resolution $\Delta x$. Coarsening $\Delta x$ alters both cell-based neighborhoods (`mating_search_radius`, `settlement_dispersal_radius`, `local_crowding_box_size`) and total domain forage capacity because `food_max` ($10.0\text{ g cell}^{-1}$) is parameterized per cell rather than per square metre (for instance, coarsening $1000 \times 1000$ to $80 \times 80$ in Section 5.2 reduces domain-wide forage capacity by $12.5^2 = 156.25\times$ while $K$ is scaled by $10\times$), requiring explicit spatial rescaling across resolutions.
- **Local self-recruitment bias from omitted larval advection**: Because pelagic larvae (stages 1 to 3) are not advected by ocean currents, simulated stock-recruitment curves reflect closed local self-recruitment. In open continental-shelf systems where pelagic drift links upstream spawning basins to downstream nurseries [@Ernst2005; @Ouellet2018], local retention can overstate the recruitment benefit of small MPAs and understate regional recruitment synchrony driven by circulation anomalies.
- **Unbilled female reproductive energetics**: While somatic tissue accretion at ecdysis ($\Delta W$) is strictly conserved against pre-molt energy reserves and male copulation incurs `mating_energy_cost = 8.0 g`, female ovarian maturation and egg extrusion are not currently deducted from female somatic reserves $E_i$. Under chronic food scarcity or prolonged warming, omitting maternal energetic investment may overestimate multiparous clutch sizes and female survival compared with full Dynamic Energy Budget formulations [@Kooijman2010].
- **Climatological rather than transient hydrographic forcing**: Both the synthetic sinusoidal temperature field and the default WOA23 monthly climatology omit multi-year ocean-climate transients, episodic marine heatwaves, and benthic-pelagic coupling unless external time-series reanalyses are explicitly supplied. Consequently, hindcast skill against historical trawl survey series remains untested until transient reanalysis fields are ingested.
- **Static top-down predation and absent evolutionary feedback**: Treating groundfish predation as a stationary size-attenuated rate ignores temperature-driven spatial overlap shifts with Atlantic cod and Atlantic halibut [@Drinkwater2005; @Boudreau2011]. Likewise, drawing non-heritable phenotypic quantiles at individuation omits potential fisheries-induced evolutionary shifts in maturation size ($L_{50}$) under multi-decadal size-selective male harvesting.

## 6.4 Research Priorities and Planned Extensions

Addressing these weaknesses defines four targeted extensions:

- **Three-dimensional hydrodynamic larval coupling**: Integrating Lagrangian particle transport forced by 3D circulation models (e.g., NEMO or FVCOM) during pelagic stages 1 to 3 to resolve shelf-scale larval connectivity between spawning grounds and juvenile nurseries [@Ernst2005; @Ouellet2018].
- **Transient reanalysis ingestion and survey hindcasting**: Extending `src/assimilation.jl` from climatological WOA23 extracts to transient ocean reanalyses (e.g., GLORYS12v1) and downscaled CMIP6 bottom-temperature projections, enabling quantitative hindcast validation against DFO Scotian Shelf and Gulf of St. Lawrence trawl surveys [@Choi2012; @DFO2020; @DFO2022].
- **Closed energetic budgets and dynamic predation**: Adding explicit female reproductive reserve allocation at brood extrusion and coupling spatially explicit, temperature-dependent predator biomass fields for Atlantic cod and Atlantic halibut [@Boudreau2011].
- **Closed-loop MSE and cross-species generalization**: Conditioning `TethysBio` as an operational MSE simulator for harvest control rules, soft-shell closures, and dynamic spatial closures [@Punt2016], and implementing additional `SpeciesBehavior` subtypes (e.g., *Chionoecetes bairdi*, *Homarus americanus*) to verify architectural generality.

---

# 7. Conclusions

`TethysBio` provides a modular, audited, and computationally tractable Julia framework for individual- and cohort-based modeling of crustacean population dynamics, demonstrated through a complete empirical parameterization for snow crab (*Chionoecetes opilio*). By decoupling species-specific biological rules from a reproducible spatial simulation engine, enforcing mass-conserving bioenergetics and competing-risks mortality attribution, and linking individual trajectories directly to operational stock assessment estimators and retrospective diagnostics, the framework bridges mechanistic eco-physiology and quantitative fisheries management. As ocean warming reshapes cold-water shelf ecosystems, such transparent, toggleable operating models provide a basis for diagnosing assessment bias and evaluating harvest strategies under non-stationary environmental regimes.

---

# Appendix A: Parameter Hierarchy and Public API Summary

## A.1 Hierarchical Parameter Inventory

All 282 declared parameters reside in `IBMParameters`, organized into eleven nested configuration containers synchronized bidirectionally with `configs/default.toml` and `configs/snowcrab.toml`. The table gives the snow crab operating values where they differ from the struct defaults (grid size, geodata use); the struct defaults themselves are declared in `src/types.jl`:

| Configuration Section | Core Parameters and Defaults | Biological / Operational Role |
| :--- | :--- | :--- |
| `[toggles]` | `use_energetics`, `use_thermal_stress`, `use_senescence`, `use_spermatheca`, `use_movement`, `use_directed_movement`, `use_degree_days`, `use_molting`, `use_reproduction` (`true`); `use_cannibalism` (`false`) | Independent ablation switches for eco-physiological mechanisms. |
| `[simulation]` | `dt = 1.0`, `seed = 1234`, `days = 730`, `grid_nx = 1000`, `grid_ny = 1000`, `unit_meters = 1.0`, `days_per_year = 365.0`, `initial_aggregate_cohort` (2,000 at stage 1) | Time-stepping, seed reproducibility, lattice scale, and initial cohort seeding. |
| `[environment]` | `temp_offset = 0.0`, `temp_multiplier = 1.0`, `temp_base_degreedays = -1.5`, `food_max = 10.0`, `food_replenishment_rate = 0.1`, `benthic_carrying_capacity_density = 6000.0`, `local_crowding_box_size = 0`, `half_saturation_food = 2.0`, `assimilation_efficiency = 0.75`, `habitat_temperature_optimum = 2.5`, `max_move_m_per_year = 7300.0`, `use_geodata = true` | Thermal forcing, exponential forage renewal, global/local $B \times B$ crowding, softmax habitat taxis, and local ETOPO/WOA23 assimilation. |
| `[organism]` | `max_stage_male = 19`, `max_stage_female = 16`, `juvenile_max_stage = 12`, `adult_size_threshold = 68.0`, `metabolic_rate_base = 0.01`, `intake_rate_base = 0.05`, `metabolic_mass_exponent = 0.75`, `metabolic_optimal_temperature = 3.0`, `specific_dynamic_action = 0.15`, `shell_condition_days = [30, 365, 730, 1277.5]` | Stage ceilings, Kleiber bioenergetics, molt energy floors/retention, shell condition checkpoints, and phenotypic trait quantile bounds $(0.01, 0.99)$. |
| `[species]` | $L_{50,\text{m}} = 91.8$, $L_{50,\text{f}} = 51.6$, `maturity_size_gate = 35.0`, `maturity_l50_temp_slope = -2.0`, Hiatt coefficients, `max_size_male = 160.0`, `max_size_female = 95.0`, `selectivity_s50 = 95.0`, Hébert mass allometries, larval/benthic intermolt and DD schedules | Species-specific snow crab allometry, saturating stage bounds, maturation ogives, Sainte-Marie fecundity, and ecdysis schedules. |
| `[phenology]` | `molt_season_start/end = 15/140`, `mating_season_start/end = 30/120`, `mating_search_radius = 5`, `sperm_stores_legal/sublegal = 3/2`, `hatch_window_start/end = 1/120`, `hatch_arrhenius_ea_ev = 0.55`, `hatch_temp_ref = 3.0`, `molt_thermal_onset = 10.0` | Seasonal molt/mating/hatch windows, spermathecal capacity, Arrhenius embryogenesis, and thermal molt inhibition. |
| `[mortality]` | `baseline_rate_by_stage` ($0.35$ to $0.06\text{ yr}^{-1}$), `rate_predation = 0.05`, `rate_soft_shell = 0.12`, `rate_starvation = 0.20`, `rate_thermal = 0.05`, `rate_senescence = 0.05`, `temp_thermal_stress = 8.0`, `senescence_age_threshold = 3.0`, `larval_temp_opt = 11.0`, `hazard_cap = 1.0` | Competing-risks natural mortality hazards for individuated agents and aggregate cohorts. |
| `[fishery]` | `legal_size_male = 95.0`, `fishing_probability_daily = 0.0`, `fishing_harvest_rate_annual = 0.0`, `fishing_season_start/end = 90/150`, `no_take_proportion = 0.0`, `min_harvest_shell_condition = 1`, `require_mature_harvest = false` | Commercial harvest controls, legal size threshold, MPA partition, and optional soft-shell / maturity harvest gates. |
| `[output]` | `save = true`, `save_path = "simulation_results"`, `snapshot_day = 274.0`, `frequency_days = 365.0`, `plot = false`, `animate = false` | Project-local Zstd Parquet persistence, survey snapshot timing, and diagnostic figure/animation export. |
| `[leslie]` | Stage survival/transition priors, `male_split_fraction = 0.50`, `trajectory_error_weight = 0.5`, `first_sex_specific_stage = 9` | Generalized Leslie/Lefkovitch projection matrix parameterization and fitting weights. |
| `[criteria]` | `min_population = 1`, `max_population_multiple = 3.0`, `max_size_drift = 0.20`, `max_maturity_rmse = 0.35`, `max_growth_rmse = 15.0` | Five-criterion biological fidelity thresholds and composite calibration loss weights. |

Table A1: Hierarchical inventory of the eleven `IBMParameters` configuration sections and snow crab operating values.

## A.2 Core Public API Entry Points

`TethysBio` exports canonical, unaliased functions across five operational domains:

- **Simulation lifecycle**: `default_ibm_configuration`, `load_ibm_configuration`, `save_ibm_configuration`, `initialize_model`, `agent_step!`, `model_step!`, `run_simulation`, `default_agent_observations`, `summarize_population`.
- **Species dispatch and physiology**: `SpeciesBehavior`, `SpeciesBehaviorImpl`, `default_species_behavior`, `stage_size_lower_bound`, `get_stage_size`, `growth_increment`, `predict_postgrowth_size`, `maturity`, `fecundity`, `selectivity`, `calculate_mass`, `build_stages`, `arrhenius_rate`, `arrhenius_degree_day_increment`, `calculate_energy_change`, `molt_probability`, `perform_molt!`, `calculate_mortality_probability`, `shell_condition`, `step_aggregate_groups!`, `organism_disperse!`.
- **Environmental assimilation**: `environmental_input_status`, `assimilate_environmental_inputs`, `read_assimilated_environment`.
- **Empirical and macro-ecological analysis**: `fit_empirical_biology_model`, `sample_organism_traits`, `extract_stock_recruitment`, `fit_stock_recruitment`, `extract_annual_production`, `save_simulation_results`, `load_simulation_results`, `fit_schaefer`, `fit_delay_difference`, `fit_population_dynamics`, `mohn_rho`, `retrospective_analysis`, `extract_annual_stage_matrix`, `fit_generalized_leslie_model`, `compare_macro_models`, `evaluate_population_criteria`.
- **Visualization and interactive interfaces**: `plot_simulation_dashboard`, `plot_population_timeseries`, `plot_maturity_ogives`, `plot_stock_recruitment`, `plot_population_dynamics_fits`, `plot_macro_model_comparison`, `plot_retrospective_analysis`, `plot_stage_specific_dynamics`, `export_all_plots`, `animate_organism_simulation`, `WebDashboard.launch_web_dashboard`.

---

# References

::: {#refs}
:::

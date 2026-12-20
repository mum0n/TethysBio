import { describe, it, expect } from 'vitest';
import {
  createAgent,
  fecundity,
  growthIncrement,
  mortalityHazards,
} from './Agent.js';
import {
  createCohort,
  mergeCohorts,
  poissonCdf,
  sampleBinomial,
  stepAggregateCohorts,
} from './Cohorts.js';
import { Model } from './Model.js';

const baseParams = () => ({
  simulation: {
    grid_nx: 50,
    grid_ny: 50,
    unit_meters: 1.0,
    days_per_year: 365.0,
    seed: 1,
  },
  environment: {
    benthic_carrying_capacity_density: 6000.0,
    benthic_carrying_capacity: 6000.0,
  },
  organism: {},
  phenology: {},
  maturity: {},
  mortality: {},
  reproduction: {},
  growth: {},
  fishery: {},
  ibm: { toggles: {} },
});

describe('Agent - growth', () => {
  it('never shrinks a crab and respects the sex-specific ceiling', () => {
    const rnd = () => 0.5;
    for (const cw of [10.0, 50.0, 90.0, 95.0]) {
      const agent = { cw, sex: 'female', mature: false, stage: 12, rnd };
      const next = growthIncrement(agent, 4.0);
      expect(next).toBeGreaterThanOrEqual(cw);
      expect(next).toBeLessThanOrEqual(95.0);
    }
  });

  it('caps seeded size at the asymptotic size', () => {
    for (let i = 0; i < 30; i++) {
      expect(createAgent(i, 0, 0, 10 + i, 13, 'female').cw).toBeLessThanOrEqual(95.0);
      expect(createAgent(i, 0, 0, 10 + i, 18, 'male').cw).toBeLessThanOrEqual(160.0);
    }
  });
});

describe('Agent - mortality', () => {
  const zeroOtherHazards = () => ({
    baseline_rate_by_stage: new Array(21).fill(0.0),
    rate_predation: 0.0,
    rate_soft_shell: 0.0,
    rate_starvation: 0.0,
    rate_thermal: 0.0,
    rate_cannibalism: 0.0,
    rate_senescence: 0.05,
    senescence_age_threshold: 3.0,
    senescence_exp_rate: 0.8,
    temp_thermal_stress: 100.0,
  });

  it('applies senescence to a mature crab below the stage ceiling', () => {
    const mo = zeroOtherHazards();
    const young = createAgent(1, 0, 0, 7, 12, 'female');
    young.mature = true;
    young.stage = 12; // below the female terminal stage 16
    young.shell_age = 365.0 * 5.0;

    const immature = { ...young, mature: false };
    const matureHazard = mortalityHazards(young, 0, 0, 3.0, mo, {}, 1.0, 500.0, 0.0);
    const immatureHazard = mortalityHazards(immature, 0, 0, 3.0, mo, {}, 1.0, 500.0, 0.0);
    expect(matureHazard).toBeGreaterThan(0.0);
    expect(immatureHazard).toBe(0.0);
  });

  it('caps the mortality probability at hazard_cap', () => {
    const agent = createAgent(1, 0, 0, 5, 12, 'female');
    agent.mature = true;
    agent.shell_age = 365.0 * 30.0;
    const mo = {
      hazard_cap: 0.1,
      baseline_rate_by_stage: [50],
      rate_predation: 50,
      rate_soft_shell: 50,
      rate_senescence: 50,
      senescence_age_threshold: 0.0,
      temp_thermal_stress: 100.0,
    };
    expect(mortalityHazards(agent, 1000, 1, 3.0, mo, {}, 1.0, 1000.0, 0.0))
      .toBeLessThanOrEqual(0.1);
  });

  it('floors fecundity at the configured minimum', () => {
    const agent = createAgent(1, 0, 0, 5, 12, 'female');
    agent.cw = 2.0;
    expect(fecundity(agent, { minimum_clutch_size: 1234 })).toBeGreaterThanOrEqual(1234);
  });

  it('cannibalism scales with local density', () => {
    const agent = createAgent(1, 0, 0, 3, 12, 'female');
    agent.cw = 20;
    const mo = {
      baseline_rate_by_stage: [0],
      rate_predation: 0,
      rate_soft_shell: 0,
      rate_thermal: 0,
      rate_senescence: 0,
      rate_cannibalism: 0.05,
      cannibalism_size_threshold: 35,
      cannibalism_density_reference: 10,
      cannibalism_density_cap: 2,
      hazard_cap: 1,
    };
    const toggles = { use_cannibalism: true };
    const low = mortalityHazards(agent, 0, 0, 3, mo, toggles, 1, 0, 0, 1);
    const high = mortalityHazards(agent, 0, 0, 3, mo, toggles, 1, 0, 0, 10);
    expect(high).toBeGreaterThan(low);
  });
});

describe('Cohorts - developmental quanta', () => {
  it('poissonCdf is a proper CDF', () => {
    expect(poissonCdf(-1, 5)).toBe(0);
    expect(poissonCdf(0, 5)).toBeGreaterThan(0);
    expect(poissonCdf(5, 5)).toBeGreaterThan(0.5);
    expect(poissonCdf(100, 5)).toBeCloseTo(1.0, 6);
  });

  it('merges cohorts sharing stage, cell and degree-day bin', () => {
    const merged = mergeCohorts([
      createCohort({ stage: 3, abundance: 100, x: 2, y: 4, degreeDays: 10, lastGrowthTime: 1 }),
      createCohort({ stage: 3, abundance: 300, x: 2, y: 4, degreeDays: 12, lastGrowthTime: 3 }),
      createCohort({ stage: 3, abundance: 50, x: 2, y: 4, degreeDays: 30 }),
    ]);
    expect(merged.length).toBe(2);
    const mergedLow = merged.find((c) => c.degreeDays < 25);
    expect(mergedLow.abundance).toBe(400);
    expect(mergedLow.lastGrowthTime).toBeCloseTo((100 * 1 + 300 * 3) / 400);
  });

  it('conserves abundance when no hazard applies', () => {
    const groups = [createCohort({ stage: 2, abundance: 100, x: 0, y: 0, degreeDays: 5 })];
    const params = {
      mortality: { aggregate_baseline_hazards: [0], aggregate_transition_hazard: 0 },
      organism: { juvenile_max_stage: 12 },
    };
    const out = stepAggregateCohorts(groups, {
      tempAt: () => 3.0, dt: 1.0, day: 1, params,
    });
    const total = out.groups.reduce((s, g) => s + g.abundance, 0) +
      out.settled.reduce((s, g) => s + g.abundance, 0);
    expect(total).toBe(100);
  });

  it('binomial draws have the requested mean', () => {
    const n = 1000;
    const p = 0.02;
    const draws = 400;
    let total = 0;
    for (let i = 0; i < draws; i++) total += sampleBinomial(n, p);
    expect(total / draws).toBeGreaterThan(15);
    expect(total / draws).toBeLessThan(25);
  });
});

describe('Model - aggregate cohorts', () => {
  it('individuates cohorts that cross the stage boundary', () => {
    const params = baseParams();
    params.organism = {
      juvenile_max_stage: 12,
      max_stage_female: 16,
      max_stage_male: 19,
      intermolt_days_larval: [0, 36, 36, 42],
      degree_days_larval: [0, 270, 270, 270],
    };
    params.mortality = {
      aggregate_baseline_hazards: [0],
      aggregate_transition_hazard: 100,
      larval_temp_opt: 11,
      larval_temp_sigma: 3.5,
    };
    const model = new Model(params);
    model.agents = [];
    model.cohorts = [
      createCohort({ stage: 11, abundance: 50, x: 1, y: 1, degreeDays: 1825, lastGrowthTime: 0 }),
    ];
    model.day = 1;
    model.step();
    expect(model.agents.length).toBeGreaterThan(0);
    expect(model.cohorts.every((g) => g.stage < 12)).toBe(true);
  });

  it('runs a seeded population for a hundred days without NaN', () => {
    const model = new Model(baseParams());
    model.initialize(60);
    model.run(100);
    expect(model.history.length).toBeGreaterThan(100);
    expect(model.stageCounts.every(Number.isFinite)).toBe(true);
    expect(model.stageCounts.some((v) => v > 0)).toBe(true);
  });
});

describe('Model - configuration invariants', () => {
  it('uses the scalar carrying capacity on a micro grid', () => {
    const model = new Model(baseParams());
    expect(model.getCarryingCapacity()).toBe(6000);
  });

  it('derives carrying capacity from density on a 1 km^2 domain', () => {
    const params = baseParams();
    params.simulation.grid_nx = 1000;
    params.simulation.grid_ny = 1000;
    const model = new Model(params);
    expect(model.getCarryingCapacity()).toBe(6000);
  });

  it('honours an explicit scalar override', () => {
    const params = baseParams();
    params.environment.benthic_carrying_capacity = 250.0;
    const model = new Model(params);
    expect(model.getCarryingCapacity()).toBe(250);
  });

  it('accumulates exclusion boxes and clears them on request', () => {
    const model = new Model(baseParams());
    model.setExclusionBox({ xmin: 1, xmax: 2, ymin: 1, ymax: 2, active: true });
    model.setExclusionBox({ xmin: 3, xmax: 4, ymin: 3, ymax: 4, active: true });
    expect(model.exclusionBoxes.length).toBe(2);
    model.setExclusionBox({ clear: true });
    expect(model.exclusionBoxes.length).toBe(0);
  });

  it('counts legal males by size, not maturity', () => {
    const model = new Model(baseParams());
    const male = createAgent(0, 0, 0, 3, 12, 'male');
    male.cw = 100.0;
    male.mature = false;
    male.alive = true;
    model.agents = [male];
    model.record();
    const last = model.history[model.history.length - 1];
    expect(last.legal).toBe(1);
  });
});

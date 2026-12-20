import { describe, it, expect } from 'vitest';
import {
  createAgent,
  growthIncrement,
  mortalityHazards,
} from './Agent.js';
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

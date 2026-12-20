/**
 * src/model/Cohorts.js
 *
 * Developmentally quantized aggregate cohorts for pre-individuation stages,
 * following TethysBio's `AggregateGroup`. Each cohort carries a stage, an
 * abundance, accumulated Arrhenius degree-days and the time of its last stage
 * transition. Cohorts sharing a stage, cell and 25 °C·d degree-day bin are
 * merged, so a cohort that both survives and transitions does not fragment the
 * population geometrically.
 */

import { arrheniusDegreeDayIncrement } from './Agent.js';

export const COHORT_DD_BIN = 25.0;
// Pelagic larvae past this many days in one stage carry an escalating extra
// hazard, scaled per additional 10 days.
export const LARVAL_MAX_DURATION_DAYS = 84.0;
export const LARVAL_OVERAGE_SCALE_DAYS = 10.0;

/**
 * Create an aggregate cohort record.
 */
export function createCohort({
  stage,
  abundance,
  x = 0,
  y = 0,
  ageDays = 0,
  degreeDays = 0,
  lastGrowthTime = 0,
}) {
  return { stage, abundance, x, y, ageDays, degreeDays, lastGrowthTime };
}

/**
 * Number of leading developmental stages that follow the pelagic schedule.
 */
export function larvalStageCount(params = {}) {
  const n = (params.organism?.intermolt_days_larval ?? []).length;
  return n > 0 ? n : 4;
}

/**
 * Index a stage schedule, holding the last entry for higher stages.
 */
export function scheduleLookup(schedule, stage) {
  if (!schedule || schedule.length === 0) return 0.0;
  const idx = Math.min(Math.max(0, Math.round(stage)), schedule.length - 1);
  return Number(schedule[idx]);
}

/**
 * Minimum intermolt duration (days) at a stage.
 */
export function minIntermoltDays(stage, params = {}) {
  const org = params.organism || {};
  if (stage < larvalStageCount(params)) {
    return scheduleLookup(org.intermolt_days_larval ?? [0, 36, 36, 42], stage);
  }
  return scheduleLookup(org.intermolt_days_schedule ?? [], stage);
}

/**
 * Pre-ecdysial thermal requirement (°C·d) at a stage.
 */
export function requiredDegreeDays(stage, params = {}) {
  const org = params.organism || {};
  if (stage < larvalStageCount(params)) {
    return scheduleLookup(org.degree_days_larval ?? [0, 270, 270, 270], stage);
  }
  return scheduleLookup(org.degree_days_schedule ?? [], stage);
}

/**
 * Standard normal CDF (Abramowitz-Stegun 26.2.17 rational approximation).
 */
export function normalCdf(z) {
  const x = Math.abs(z);
  const t = 1.0 / (1.0 + 0.2316419 * x);
  const d = 0.3989422804014327 * Math.exp(-0.5 * x * x);
  const p = d * t *
    (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
  return z >= 0 ? 1.0 - p : p;
}

/**
 * Poisson CDF P(X <= k) for mean `lambda`.
 *
 * Summed directly for small means; for large means the normal approximation
 * with continuity correction is used, since the argument here is a degree-day
 * requirement that can reach thousands.
 */
export function poissonCdf(k, lambda) {
  if (!(lambda > 0)) return 1.0;
  if (k < 0) return 0.0;
  if (lambda > 200) {
    return normalCdf((k + 0.5 - lambda) / Math.sqrt(lambda));
  }
  let term = Math.exp(-lambda);
  let sum = term;
  for (let i = 1; i <= k; i++) {
    term *= lambda / i;
    sum += term;
    if (term < 1e-16 * sum) break;
  }
  return Math.min(1.0, sum);
}

/**
 * Draw from a Binomial(n, p).
 *
 * Exact for small n by direct Bernoulli trials, and for larger n by inverse
 * CDF accumulation outward from the mode (the probability of each outcome is
 * its pmf, so the accumulation order does not affect the distribution). The
 * mode's pmf is evaluated in log space so it does not underflow.
 */
export function sampleBinomial(n, p) {
  const trials = Math.max(0, Math.round(Number(n) || 0));
  const prob = Math.max(0.0, Math.min(1.0, Number(p) || 0.0));
  if (trials === 0 || prob <= 0.0) return 0;
  if (prob >= 1.0) return trials;
  if (trials <= 40) {
    let k = 0;
    for (let i = 0; i < trials; i++) {
      if (Math.random() < prob) k += 1;
    }
    return k;
  }

  const logFactorial = (v) => {
    if (v < 2) return 0.0;
    const x = v + 1;
    return (x - 0.5) * Math.log(x) - x + 0.5 * Math.log(2 * Math.PI) +
      1 / (12 * x) - 1 / (360 * x ** 3) + 1 / (1260 * x ** 5);
  };
  const mode = Math.min(trials, Math.floor((trials + 1) * prob));
  const logModePmf =
    logFactorial(trials) - logFactorial(mode) - logFactorial(trials - mode) +
    mode * Math.log(prob) + (trials - mode) * Math.log1p(-prob);
  const modePmf = Math.exp(logModePmf);

  const u = Math.random();
  let cumulative = modePmf;
  if (u <= cumulative) return mode;
  let pmf = modePmf;
  for (let k = mode + 1; k <= trials; k++) {
    pmf *= ((trials - k + 1) / k) * (prob / (1 - prob));
    cumulative += pmf;
    if (u <= cumulative) return k;
  }
  pmf = modePmf;
  for (let k = mode; k >= 1; k--) {
    pmf *= (k / (trials - k + 1)) * ((1 - prob) / prob);
    cumulative += pmf;
    if (u <= cumulative) return k - 1;
  }
  return mode;
}

/**
 * Merge cohorts that share a stage, cell and degree-day bin.
 *
 * Abundances sum; age, degree-days and last-growth time become
 * abundance-weighted means. Merging within a bin is a second-order
 * approximation for the nonlinear survival and transition hazards, which the
 * 25 °C·d bin width keeps small.
 */
export function mergeCohorts(groups, ddBin = COHORT_DD_BIN) {
  const index = new Map();
  const merged = [];
  for (const g of groups) {
    if (!(g.abundance > 0.0)) continue;
    const bin = Math.floor(g.degreeDays / ddBin);
    const key = `${g.stage}|${Math.round(g.x)}|${Math.round(g.y)}|${bin}`;
    const existing = index.get(key);
    if (!existing) {
      const copy = { ...g };
      index.set(key, copy);
      merged.push(copy);
      continue;
    }
    const total = existing.abundance + g.abundance;
    existing.ageDays =
      (existing.abundance * existing.ageDays + g.abundance * g.ageDays) / total;
    existing.degreeDays =
      (existing.abundance * existing.degreeDays + g.abundance * g.degreeDays) / total;
    existing.lastGrowthTime =
      (existing.abundance * existing.lastGrowthTime + g.abundance * g.lastGrowthTime) /
      total;
    existing.abundance = total;
  }
  return merged;
}

/**
 * Advance aggregate cohorts by one time step.
 *
 * Each cohort accrues degree-days, suffers stage-indexed baseline mortality
 * (with a pelagic thermal multiplier and an over-age penalty), and transitions
 * with hazard `h0 * P(Poisson(DD_req) <= DD_acc)`. Survivors and transitioned
 * individuals are re-emitted as separate cohorts and merged. Individuals that
 * complete the last aggregate stage are returned as `settled` records for the
 * caller to individuate.
 *
 * @returns {{groups: Array, settled: Array<{x: number, y: number, abundance: number}>}}
 */
export function stepAggregateCohorts(groups, {
  tempAt = null,
  dt = 1.0,
  day = 0,
  params = {},
} = {}) {
  if (!groups || groups.length === 0) return { groups: [], settled: [] };

  const mortality = params.mortality || {};
  const phen = params.phenology || {};
  const env = params.environment || {};
  const org = params.organism || {};
  const juvMax = org.juvenile_max_stage ?? 12;
  const larvalCount = larvalStageCount(params);
  const transitionHazard = mortality.aggregate_transition_hazard ?? 0.35;
  const baselineHazards = mortality.aggregate_baseline_hazards ??
    [0.002, 0.020, 0.020, 0.015, 0.0015];
  const tempOpt = mortality.larval_temp_opt ?? 11.0;
  const tempSigma = Math.max(0.5, mortality.larval_temp_sigma ?? 3.5);
  const overageHazard = mortality.larval_overage_hazard ?? 0.05;
  const tempBase = env.temp_base_degreedays ?? -1.5;
  const eaEv = phen.hatch_arrhenius_ea_ev ?? 0.55;
  const tRef = phen.hatch_temp_ref ?? 3.0;

  const surviving = [];
  const settled = [];

  for (const g of groups) {
    g.ageDays += dt;
    const temp = tempAt ? Number(tempAt(g.x, g.y, g.stage)) : tRef;
    g.degreeDays += arrheniusDegreeDayIncrement(temp, dt, tempBase, eaEv, tRef);

    const baseHazard = scheduleLookup(baselineHazards, g.stage);
    const isPelagic = g.stage < larvalCount;
    const thermalMultiplier = isPelagic
      ? 1.0 + 0.5 * (((temp - tempOpt) / tempSigma) ** 2)
      : 1.0;
    const daysInStage = Math.max(0.0, day - g.lastGrowthTime);
    const overage = isPelagic && daysInStage > LARVAL_MAX_DURATION_DAYS
      ? overageHazard * (daysInStage - LARVAL_MAX_DURATION_DAYS) / LARVAL_OVERAGE_SCALE_DAYS
      : 0.0;

    const cumulativeHazard = (baseHazard * thermalMultiplier + overage) * dt;
    const nSurv = sampleBinomial(g.abundance, Math.exp(-cumulativeHazard));
    if (nSurv <= 0) continue;

    const requirement = requiredDegreeDays(g.stage, params);
    const ready = requirement > 0.0
      ? poissonCdf(Math.floor(g.degreeDays), requirement)
      : 1.0;
    const pTransition = ready > 0.0
      ? 1.0 - Math.exp(-transitionHazard * ready * dt)
      : 0.0;
    const nTransition = sampleBinomial(nSurv, pTransition);
    const nRemain = nSurv - nTransition;

    if (nRemain > 0) {
      surviving.push({ ...g, abundance: nRemain });
    }
    if (nTransition > 0) {
      const nextStage = g.stage + 1;
      if (nextStage < juvMax) {
        surviving.push(createCohort({
          stage: nextStage,
          abundance: nTransition,
          x: g.x,
          y: g.y,
          ageDays: g.ageDays,
          degreeDays: 0.0,
          lastGrowthTime: day,
        }));
      } else {
        settled.push({ x: g.x, y: g.y, abundance: nTransition });
      }
    }
  }

  return { groups: mergeCohorts(surviving), settled };
}
